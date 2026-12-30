#include <algorithm>
#include <cmath>
#include <cstddef>
#include <iostream>
#include <stdexcept>
#include <utility>
#include <vector>

#include "gap_feedback_volume.hpp"

namespace {

using namespace ffe;
using namespace ffe::gr;
using namespace ffe::gr::gap;

void check(bool ok, char const *why) {
    if (!ok) {
        throw std::runtime_error(why);
    }
}

void close(double x, double y, double scale, char const *why) {
    if (!(std::abs(x - y) <= 5.e-11 * scale)) {
        std::cerr << why << " got " << x << " expected " << y << " scale " << scale << '\n';
        throw std::runtime_error(why);
    }
}

template <class F>
void reject(F f) {
    try {
        f();
    } catch (std::invalid_argument const &) {
        return;
    }
    throw std::runtime_error("Expected invalid input rejection");
}

constexpr double spin = .05;
constexpr Units scale{1, 1.e4};

Magnetosphere shell(double flux) {
    return {Mesh({9, 12, 8, 12}, [](double) { return 4.; },
                [](double, double) { return Metric{.8, 0, 1, 1}; }),
        spin, MichelWind{flux}};
}

void geometry() {
    auto const m = shell(1);
    auto const &mesh = m.mesh();
    // The longitudinal field can be nonzero. A curl parallel to B
    // changes the magnitude of B but cannot rotate its unit tangent.
    Fields const tilted{{.3, .4, 0}, {1, 0, 0}};
    auto const axis = Axis::from(mesh.point(1, 0), tilted.b);
    close(axis.demand(tilted, {2, 3, 0}, {2, 0, 0}), .8, 1., "rotating field basis");
    auto shifted = mesh.point(1, 0);
    shifted.beta = .01;
    bool shiftRejected = false;
    try {
        (void)Axis::from(shifted, {1, 0, .1});
    } catch (std::domain_error const &) {
        shiftRejected = true;
    }
    check(shiftRejected, "unsupported parallel shift");
    for (int j : {0, 1, 10, 11}) {
        auto const &g = mesh.point(1, j);
        Site site(m, {1, j, 0}, scale, spin, 1.e6);
        auto const &d = site.initial;
        double const rho = -2 * spin * std::cos(mesh.theta(j)) / (g.alpha * g.r * g.r);
        close(d.corotation, scale.density() * rho, std::abs(d.corotation), "corotation");
        close(d.area * d.length, mesh.solidAngleStep() * g.volume(), d.area * d.length, "volume");
        double const count = std::abs(d.corotation) * d.area * d.length / kinetic::e;
        Tube tube(site, 8, 2, {{.37 * d.length, {1}, count, kinetic::Sign::electron}});
        close(tube.state().voltage(), d.parallel * g.alpha * d.length, std::abs(d.magnetic),
            "initial Gauss mean");
    }
    reject([&] { Site(m, {0, 0, 0}, scale, spin, 1.); });
    reject([&] { Site(m, {8, 0, 0}, scale, spin, 1.); });
    reject([&] { Site(m, {1, 12, 0}, scale, spin, 1.); });
    reject([&] { Site(m, {1, 0, 0}, {0, 1}, spin, 1.); });
    Site site(m, {1, 0, 0}, scale, spin, 1.);
    Patches<> patches(m);
    patches.add(site, Tube(site, 1, 1));
    reject([&] { patches.add(site, Tube(site, 1, 1)); });
    auto const other = shell(-1);
    reject([&] { patches.beginStage(other); });
    Site foreign(other, {1, 2, 0}, scale, spin, 1.);
    reject([&] { patches.add(foreign, Tube(foreign, 1, 1)); });
    check(patches.maxStep() <= mesh.maxStep(), "Coupled time step");
}

// A fixed stencil with a specified curl along the outward tangent. The
// unprojected parallel field after each SSP stage has a known solution.
void stage(double flux, bool abundant) {
    auto const m = shell(flux);
    auto const &g = m.mesh().point(1, 0);
    auto const f = m.fields(1, 0, 0);
    auto const axis = Axis::from(g, f.b);
    Site site(m, {1, 0, 0}, scale, spin, 1.e6);
    auto const &d = site.initial;
    double const volume = d.length * d.area;
    double const q = d.corotation * volume;
    double const dt = .02;
    double const speed = .6;
    double const demand = site.lapse * speed * d.corotation / scale.density();
    Vector const ch = demand * axis.s;
    std::vector<kinetic::Particle> particles;
    if (abundant) {
        particles.push_back({.5 * d.length, {.75}, std::abs(q) / kinetic::e,
            q < 0 ? kinetic::Sign::electron : kinetic::Sign::positron});
    }
    Patches<> patches(m);
    patches.add(site, Tube(site, 1, 2, std::move(particles)));
    auto const run = [&]<int Stage>(Fields input) {
        patches.beginStage(m);
        check(!patches.active(0) && patches.active(site.index), "sparse mask");
        auto const x = patches.update<Stage, true>(g, f, input, {}, ch, 0, dt);
        check(!patches.active(site.index), "repeated sparse visit");
        double const expected = abundant ? 0 : dt * demand * (Stage == 2 ? .5 : 1.);
        close(dot(x.e, axis.s), expected, dt * std::abs(demand), "parallel field");
        return x;
    };
    auto const first = run.template operator()<1>(f);
    auto const second = run.template operator()<2>(first);
    auto const last = run.template operator()<3>(second);
    auto const &r = patches[0].result;
    auto const &drive = patches[0].drive;
    close(drive.properSeconds, site.lapse * dt * scale.seconds(), drive.seconds, "proper time");
    close(r.current, abundant ? drive.requiredCurrent : 0, std::abs(drive.requiredCurrent), "current");
    close(r.charge, abundant ? q : 0, std::abs(q), "charge");
    close(r.voltage, site.lapse * d.length * dot(last.e, axis.s) * scale.fieldGauss,
        d.length * std::abs(d.magnetic), "retained voltage");
    close(r.fieldChange + r.storage, r.driver, site.resolved(d.magnetic), "field budget");
    close(r.exteriorWork * scale.energyErg(), r.driver - r.fieldChange,
        site.resolved(d.magnetic), "exchange work");
    if (abundant) {
        double const end = patches[0].backend.state().particles().front().s;
        close(end, .5 * d.length + speed * drive.properSeconds * kinetic::c, d.length, "single advance");
    } else {
        // A second exchange with zero demand and no particles must retain
        // the accumulated gap voltage, also on the untracked path.
        auto const v = r.voltage;
        auto const keep = [&]<int Stage>(Fields u) {
            patches.beginStage(m);
            return patches.update<Stage, false>(g, last, u, {}, {}, 0, dt);
        };
        auto const a = keep.template operator()<1>(last);
        auto const b = keep.template operator()<2>(a);
        auto const end = keep.template operator()<3>(b);
        close(dot(end.e, axis.s), dot(last.e, axis.s), dt * std::abs(demand), "stored field");
        close(r.voltage, v, std::abs(v), "stored voltage");
    }
}

void returns() {
    auto const m = shell(1);
    Site site(m, {1, 0, 0}, {1, 1.e-5}, spin, 1.e6);
    Drive d = site.initial;
    d.seconds = .01 / kinetic::c;
    d.properSeconds = site.lapse * d.seconds;
    Tube tube(site, 4, 3,
        {{.001, {-1.}, 2, kinetic::Sign::electron},
            {d.length - .001, {2.}, 3, kinetic::Sign::positron}});
    tube.supply(kinetic::Sign::electron, 1, {1.});
    auto const r = tube.advance(d);
    check(r.heat > 0 && r.escaped > 0 && r.supplied > 0, "nonzero energy flows");
    close(r.returned - r.heat, 2 * site.lapse * kinetic::rest, r.returned, "return rest");
    close(r.charge - kinetic::e, r.suppliedCharge - r.escapedCharge - r.returnedCharge,
        kinetic::e, "signed charge balance");
    close(r.storage + r.returned + r.escaped, r.driver + r.supplied, r.escaped, "open energy");
    check(tube.advance(d).supplied == 0, "repeated supply");
}

// Independent uniform cold pair equations integrated by RK4. No contact
// with either boundary, unit lapse absorbed in proper time and length.
void coldReference() {
    auto const m = shell(1);
    Site site(m, {1, 0, 0}, scale, spin, 1.e6);
    Drive d = site.initial;
    d.seconds = .25 / kinetic::c;
    d.properSeconds = d.seconds * site.lapse;
    double const density = 1.e11;
    double const weight = density * d.area * d.length;
    d.requiredCurrent = .8 * kinetic::c * site.lapse * d.area * density * kinetic::e;
    struct State {
        double p, field;
        State plus(State b, double h) const {
            return {p + h * b.p, field + h * b.field};
        }
    };
    auto const rhs = [&](State x) {
        double const current = 2 * density * kinetic::e * kinetic::c * x.p / std::hypot(1., x.p);
        return State{kinetic::e * kinetic::c * x.field / kinetic::rest,
            fourPi * (d.requiredCurrent / (site.lapse * d.area) - current)};
    };
    State x{};
    double const h = d.properSeconds / 4096;
    for (int i = 0; i < 4096; ++i) {
        auto const a = rhs(x), b = rhs(x.plus(a, h / 2));
        auto const c = rhs(x.plus(b, h / 2)), e = rhs(x.plus(c, h));
        x = x.plus(a, h / 6).plus(b, h / 3).plus(c, h / 3).plus(e, h / 6);
    }
    double previous = 1.;
    for (unsigned steps : {4, 8, 16, 32}) {
        Tube t(site, 1, steps,
            {{.5 * d.length, {0}, weight, kinetic::Sign::electron},
                {.5 * d.length, {0}, weight, kinetic::Sign::positron}});
        auto const r = t.advance(d);
        double const error = std::abs(r.voltage / (site.lapse * d.length * x.field) - 1);
        check(error < .3 * previous, "cold reference refinement");
        previous = error;
        std::cout << "cold,steps=" << steps << ",relative_field_error=" << error << '\n';
    }
}

}    // namespace

int main() {
    geometry();
    for (double flux : {-1., 1.}) {
        stage(flux, true);
        stage(flux, false);
    }
    returns();
    coldReference();
    std::cout << "gap feedback component checks passed\n";
}
