// One open column in a slowly rotating wind. Coordinate and proper clocks differ.
#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <vector>

#include "physical_constants.hpp"
#include "gap_feedback_cascade.hpp"

namespace {

using namespace ffe;
using namespace ffe::gr;
using namespace ffe::gr::gap;
using radiation::cascade::Options;
using kinetic::Sign;

constexpr double alpha = .8;

void require(bool ok, char const *message) {
    if (!ok) {
        throw std::runtime_error(message);
    }
}

void close(double a, double b, double scale, char const *message) {
    if (!(std::abs(a - b) <= 2.e-10 * scale)) {
        std::cerr << message << " got " << a << " expected " << b << " scale " << scale << '\n';
        throw std::runtime_error(message);
    }
}

Magnetosphere wind(double omega, int azimuth = 8) {
    return {Mesh({9, 12, azimuth, 108}, [](double) { return 100.; },
                [](double, double) { return Metric{alpha}; }),
        omega, MichelWind{1.}};
}

// The bare tube deposits transported charge link by link. Compare against
// the cascade moment over four source ticks, including both open ends.
void reference() {
    auto m = wind(0);
    Site const site(m, {1, 0, 0}, {1., 1.e4}, 0, 1.e6);
    std::vector<kinetic::Particle> initial{{.02, {-2}, 5., Sign::positron},
        {.99, {3}, 2., Sign::electron}};
    constexpr double dt = .125;
    bool blocked = false;
    try {
        Cascade unapproved(site, 8, dt, 4, Options{0}, initial);
    } catch (std::domain_error const &) {
        blocked = true;
    }
    require(blocked, "Longitudinal field without opt-in");
    Cascade a(site, 8, dt, 4, Options{0, false}, initial);
    Tube b(site, 8, 4, initial);
    a.supply(Sign::electron, 1, {2});
    b.supply(Sign::electron, 1, {2});
    Drive d = site.initial;
    d.seconds = dt * site.units.seconds();
    d.properSeconds = alpha * d.seconds;
    for (int i = 0; i < 2; ++i) {
        auto const x = a.advance(d), y = b.advance(d);
        close(x.current, y.current, kinetic::e / d.seconds, "Current integral");
        close(x.charge, y.charge, kinetic::e, "Stored charge");
        close(x.voltage, y.voltage, fourPi * kinetic::e * d.length / d.area, "Voltage");
        close(x.storage, y.storage, kinetic::rest, "Energy inventory");
        close(x.returned, y.returned, kinetic::rest, "Returned energy");
        close(x.escaped, y.escaped, kinetic::rest, "Escaped energy");
        close(x.heat, y.heat, kinetic::rest, "Returning heat");
        close(x.supplied, y.supplied, kinetic::rest, "Supplied energy");
        if (i == 0) {
            require(x.heat > 0 && x.escaped > 0 && x.supplied > 0, "Missing boundary event");
        } else {
            require(x.returned == 0 && x.escaped == 0 && x.supplied == 0, "Repeated event");
        }
    }
    bool rejected = false;
    try {
        auto const f = m.fields(1, 0, 0);
        a.checkFrame({{0, 1.e-8, 0}, f.b}, Axis::from(m.mesh().point(1, 0), f.b));
    } catch (std::domain_error const &) {
        rejected = true;
    }
    require(rejected, "Transverse field without opt-in");
}

struct Result {
    double voltage{}, current{}, pairs{}, torque{}, residual{}, photons{}, heat{}, work{};
};

Result run(bool convert, int ticks, int links, double filled, int count = 1,
    int azimuth = 8, int radial = 1) {
    constexpr double length = 4000;
    constexpr double field = .5 * PhysicalConstants::criticalMagneticField<double>();
    constexpr double ref = 5.e6 * kinetic::rest / (length * kinetic::e);
    double const radius = 100 + radial;
    Units const units{length, field * radius * radius};
    double const omega = .5 * alpha * ref / (field * std::cos(std::numbers::pi / 24));
    auto m = wind(omega, azimuth);
    auto const torque = m.flux(0).torque;
    Site const site(m, {radial, 0, 0}, units, omega, 1.e6);
    auto const &d0 = site.initial;
    double const dt = ticks * d0.length / (64 * alpha * units.lengthCm);
    double const q = -d0.corotation * d0.area * d0.length;
    double const energy = alpha * q * ref * d0.length;
    require(q > 0 && dt <= m.mesh().maxStep(), "Initial conditions");
    Patches<Cascade> patches(m);
    for (int k = 0; k < count; ++k) {
        Site const column(m, {radial, 0, k}, units, omega, d0.curvatureRadius);
        patches.add(column, Cascade(column, links, dt, ticks, Options{0, convert, 1.e-5}, {}, 1.e-5));
        if (filled > 0) {
            patches[k].backend.supply(Sign::electron, filled * q / kinetic::e, {1.6e6});
        }
    }
    Result out;
    std::vector<double> charge(count);
    double peakDrift = 0;
    for (int i = 0; i < 72; i += ticks) {
        m.stepVolume<true>(dt, patches);
        for (int k = 0; k < count; ++k) {
            auto const &p = patches[k];
            auto const &r = p.result;
            auto const &d = p.drive;
            close(p.backend.discharge().time(), (i + ticks) * d.properSeconds / ticks,
                units.seconds(), "Source clock");
            close(r.charge - charge[k], r.suppliedCharge - r.returnedCharge - r.escapedCharge,
                q, "Charge balance");
            charge[k] = r.charge;
            close(r.storage + r.fieldChange + r.escaped + r.returned + r.photonsIn + r.photonsOut,
                r.supplied + r.driver, energy, "Energy balance");
            auto const f = m.fields(radial, 0, k);
            auto const s = Axis::from(m.mesh().point(radial, 0), f.b).s;
            double const parallel = dot(f.e, s) * units.fieldGauss;
            close(parallel * alpha * d.length, r.voltage, alpha * ref * d.length, "Field return");
            close(parallel - d.parallel, fourPi * d.seconds * (d.requiredCurrent - r.current) / d.area,
                ref, "Parallel Ampere balance");
            auto const perp = f.e - dot(f.e, s) * s;
            peakDrift = std::max(peakDrift, std::sqrt(dot(perp, perp) / dot(f.b, f.b)));
            out.residual += (r.exteriorWork * units.energyErg() - r.driver + r.fieldChange) / energy;
            out.current += ticks * r.current / 72;
            out.pairs += r.pairs;
            out.photons += (r.photonsIn + r.photonsOut) / energy;
            out.heat += r.heat / energy;
            out.work += r.work / energy;
        }
    }
    double accepted = 0, ratio = 0, delta = 0;
    for (int k = 0; k < count; ++k) {
        auto const &record = patches[k].backend.discharge().record();
        accepted += record.absorbed.number;
        ratio = std::max(ratio, record.maxRatio);
        delta = std::max(delta, record.maxDelta);
        out.voltage += patches[k].result.voltage / (alpha * ref * d0.length * count);
    }
    close(out.pairs, accepted, count * q / kinetic::e, "Conversion count");
    out.torque = (m.flux(0).torque - torque) / torque;
    out.current /= -alpha * kinetic::c * q * count / d0.length;
    if (filled > 0) {
        out.pairs *= kinetic::e / (filled * q * count);
    } else {
        require(out.pairs == 0, "Pairs without a seed");
    }
    std::cout << convert << ',' << ticks << ',' << links << ',' << filled << ',' << count << ','
              << azimuth << ',' << radial << ',' << out.current << ',' << out.voltage << ',' << out.pairs
              << ',' << out.torque << ',' << out.residual / count << ',' << out.work / count << ','
              << out.heat / count << ',' << out.photons / count << ',' << peakDrift << ','
              << ratio << ',' << delta << '\n';
    return out;
}

}    // namespace

int main() {
    reference();
    std::cout << std::setprecision(12) << std::unitbuf
              << "convert,ticks,links,filled,patches,nphi,radial,mean_I_over_I0,V_over_V0,"
                 "pairs_per_primary,"
                 "relative_torque,exchange_error,work,heat,photons,drift,E_over_B,delta\n";
    auto const empty = run(true, 2, 32, 0);
    auto const off = run(false, 2, 32, .2);
    auto const live = run(true, 2, 32, .2);
    require(empty.current == 0 && empty.pairs == 0 && empty.voltage < 0, "Starved control");
    require(off.pairs == 0 && off.photons > 0 && live.pairs > 0, "Conversion controls");
    require(std::abs(live.current - off.current) > 1.e-6 &&
            std::abs(live.voltage - off.voltage) > 1.e-6,
        "Cascade did not feed back");
    auto const coarse = run(true, 4, 32, .2);
    auto const fine = run(true, 1, 32, .2);
    require(live.heat > 0 && std::abs(fine.residual) < std::abs(live.residual) &&
            std::abs(live.residual) < std::abs(coarse.residual) &&
            std::abs(fine.pairs - live.pairs) < std::abs(live.pairs - coarse.pairs),
        "Heat or coupling cadence refinement");
    run(true, 2, 16, .2);
    // Double the coverage at fixed resolution. Move the gap one cell
    // farther out for a separate fixed-area angular refinement test.
    run(true, 2, 32, .2, 2);
    auto const a = run(true, 2, 32, .2, 1, 8, 2);
    auto const b = run(true, 2, 32, .2, 2, 16, 2);
    auto const c = run(true, 2, 32, .2, 4, 32, 2);
    // Seeded discharge can switch branches. Test stability of the
    // integrated current and yield without inferring an order of accuracy.
    for (auto const &x : {a, b}) {
        require(std::abs(x.current - c.current) < .05 * std::abs(c.current) &&
                std::abs(x.pairs - c.pairs) < .05 * c.pairs,
            "Angular sensitivity above five percent");
    }
}
