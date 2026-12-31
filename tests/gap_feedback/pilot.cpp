// Short Schwarzschild wind experiment. No claim of a steady pulsar solution.
#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <vector>

#include "gap_feedback_volume.hpp"

namespace {

using namespace ffe;
using namespace ffe::gr;
using namespace ffe::gr::gap;

constexpr double omega = .05;
constexpr Units units{1., 1.e4};    // artificial cm-scale kinetic control

Magnetosphere wind(int nr, int nt) {
    auto metric = [](double r, double) {
        double const u = .5 / r;
        double const h = (1 + u) * (1 + u);
        return Metric{(1 - u) / (1 + u), 0, h, h};
    };
    return {Mesh({nr, nt, 8, 12}, [](double) { return 4.; }, metric), omega, MichelWind{1.}};
}

void require(bool ok, char const *why) {
    if (!ok) {
        throw std::runtime_error(why);
    }
}

void disabled() {
    auto m = wind(9, 12);
    auto ideal = m;
    Patches<> off(m);
    double const dt = m.mesh().maxStep();
    auto const a = m.stepVolume<true>(dt, off);
    auto const b = ideal.step<true>(dt);
    require(a.injected == b.injected && a.escaped == b.escaped && a.killingLoss == b.killingLoss,
        "Disabled budget differs");
    auto const grid = m.mesh().grid();
    for (int i = 0; i < grid.radial; ++i) {
        for (int j = 0; j < grid.polar; ++j) {
            for (int k = 0; k < grid.azimuth; ++k) {
                auto const f = m.fields(i, j, k), ref = ideal.fields(i, j, k);
                auto const eq = [](Vector x, Vector y) { return x.x == y.x && x.y == y.y && x.z == y.z; };
                require(eq(f.e, ref.e) && eq(f.b, ref.b), "Disabled field differs");
            }
        }
    }
}

struct Result {
    double voltage{}, current{}, required{}, torque{}, yield{}, exchangeError{};
    double work{}, fieldError{}, densityMismatch{}, heat{};
};

Result run(int nr, int nt, int rings, int steps, int links, double fraction,
    bool inward = false) {
    auto m = wind(nr, nt);
    Patches<> patches(m);
    // Michel stream velocity projected along +s. A matched beam with
    // one link gives the analytic force-free current until the first exit.
    for (int j = 0; j < rings; ++j) {
        for (int k = 0; k < 8; ++k) {
            Site const site(m, {1, j, k}, units, omega, 1.e7);
            auto const &d = site.initial;
            auto const b = m.fields(1, j, k).b;
            double const u = std::abs(b.x / b.z);
            double const count = -fraction * d.corotation * d.length * d.area / kinetic::e;
            std::vector<kinetic::Particle> beam;
            if (count > 0) {
                for (int n = 0; n < links; ++n) {
                    double const x = inward ? .05 : (n + .5) / links;
                    beam.push_back({x * d.length, {inward ? -u : u}, count / links,
                        kinetic::Sign::electron});
                }
            }
            patches.add(site, Tube(site, links, 2, std::move(beam)));
        }
    }
    double const torque0 = m.flux(0).torque;
    double const dt = .24 / steps;
    Result res{};
    std::vector<double> charge;
    for (std::size_t t = 0; t < patches.size(); ++t) {
        charge.push_back(patches[t].backend.state().inventory().charge());
    }
    for (int n = 0; n < steps; ++n) {
        double const before = m.diagnostics().killingEnergy;
        auto const budget = m.stepVolume<true>(dt, patches);
        double work = 0;
        res.current = res.voltage = res.required = 0;
        for (std::size_t t = 0; t < patches.size(); ++t) {
            auto const &p = patches[t];
            auto const &r = p.result;
            auto const &d = p.drive;
            auto const [i, j, k] = p.site.cell;
            auto const f = m.fields(i, j, k);
            auto const axis = Axis::from(m.mesh().point(i, j), f.b);
            double const field = dot(f.e, axis.s) * units.fieldGauss;
            double const ampere = fourPi * d.seconds * (d.requiredCurrent - r.current) / d.area;
            require(std::abs(field - d.parallel - ampere) < 2.e-12 * std::abs(d.magnetic),
                "Parallel voltage was lost or current applied twice");
            double const balance = r.storage + r.fieldChange + r.returned + r.escaped +
                r.photonsIn + r.photonsOut - r.supplied - r.driver;
            require(std::abs(balance) < 1.e-11 * p.site.resolved(d.magnetic), "Local energy budget");
            double const dq = r.suppliedCharge - r.returnedCharge - r.escapedCharge;
            require(std::abs(r.charge - charge[t] - dq) < 1.e-11 * std::abs(d.corotation) *
                    d.length * d.area,
                "Tube charge balance");
            charge[t] = r.charge;
            res.densityMismatch =
                std::max(res.densityMismatch, std::abs(p.chargeMismatch / d.corotation));
            if (inward && n == 0) {
                require(r.current > 0 && d.requiredCurrent < 0, "Return current sign");
            }
            res.heat += r.heat;
            res.work += r.work;
            res.voltage += r.voltage;
            res.current += r.current;
            res.required += d.requiredCurrent;
            res.yield += r.pairs;
            work += r.exteriorWork;
            res.exchangeError += r.exteriorWork * units.energyErg() - (r.driver - r.fieldChange);
        }
        double const fieldError = m.diagnostics().killingEnergy - before - budget.injected +
            budget.escaped + budget.killingLoss + work;
        res.fieldError += fieldError * units.energyErg();
        require(std::abs(fieldError) < 1.e-4 * before, "Exterior energy residual");
    }
    auto const grid = m.mesh().grid();
    for (int i = 0; i < nr; ++i) {
        for (int j = 0; j < nt; ++j) {
            if (i == 1 && j < rings) {
                continue;
            }
            for (int k = 0; k < grid.azimuth; ++k) {
                auto const f = m.fields(i, j, k);
                require(std::abs(dot(f.e, f.b)) < 1.e-13 * dot(f.b, f.b), "Ideal exterior changed");
            }
        }
    }
    res.voltage /= patches.size();
    res.torque = m.flux(0).torque - torque0;
    std::cout << nr << ',' << nt << ',' << rings << ',' << steps << ',' << links << ',' << fraction
              << ',' << res.current << ',' << res.required << ',' << res.voltage << ',' << res.torque
              << ',' << res.yield << ',' << res.exchangeError << ',' << res.work << ','
              << res.fieldError << ',' << res.densityMismatch << ',' << inward << ',' << res.heat
              << '\n';
    return res;
}

}    // namespace

int main() {
    disabled();
    std::cout << std::setprecision(12) << std::unitbuf
              << "nr,nt,rings,steps,links,filled,I_statC_s,Irequired_statC_s,V_statV,"
                 "delta_torque_code,pairs,exchange_error_erg,work_erg,field_error_erg,"
                 "max_density_mismatch_over_corotation,inward,heat_erg\n";
    auto const match = run(9, 12, 1, 16, 1, 1.);
    auto const vacuum = run(9, 12, 1, 16, 1, 0.);
    require(std::abs(match.current / match.required - 1) < 1.e-9, "Beam current");
    require(std::abs(match.voltage) < 1.e-9 && std::abs(vacuum.voltage) > .1 &&
            vacuum.current == 0 && std::abs(vacuum.torque - match.torque) > 1.e-15,
        "Starvation or torque response missing");
    auto const returning = run(9, 12, 1, 16, 1, .25, true);
    require(returning.heat > 0 && returning.current == 0, "Inward beam was not absorbed");
    auto const a = run(9, 12, 2, 16, 4, .25);
    auto const b = run(9, 12, 2, 32, 4, .25);
    auto const c = run(9, 12, 2, 64, 4, .25);
    auto converging = [](double x, double y, double z) {
        return std::abs(z - y) < std::abs(y - x);
    };
    require(converging(a.voltage, b.voltage, c.voltage) &&
            converging(a.current, b.current, c.current) &&
            converging(a.torque, b.torque, c.torque),
        "Wind cadence refinement");
    run(9, 12, 2, 64, 8, .25);
    run(9, 24, 4, 64, 4, .25);
    run(17, 24, 4, 64, 4, .25);
}
