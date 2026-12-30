#include <algorithm>
#include <cmath>
#include <iostream>
#include <numbers>
#include <stdexcept>
#include <vector>

#include "polar_cap_gap.hpp"

namespace {

using namespace radiation::gap;
constexpr double field = rest / e;    // Unit voltage across one cm
constexpr double unit = field / (4 * std::numbers::pi);
constexpr double number = unit / e;
constexpr double energy = unit * field;

void check(bool ok, char const *what) {
    if (!ok) {
        throw std::runtime_error(what);
    }
}

void near(double actual, double expected, double tolerance, char const *what) {
    if (!(std::abs(actual - expected) <= tolerance)) {
        std::cerr.precision(17);
        std::cerr << what << " got " << actual << " expected " << expected << '\n';
        throw std::runtime_error(what);
    }
}

template <class F>
void rejected(F test) {
    try {
        test();
    } catch (std::invalid_argument const &) {
        return;
    }
    throw std::runtime_error("Invalid data accepted");
}

// Compare with a fresh charge deposition independent of the orbit currents.
void gauss(Tube const &tube, Geometry const &mesh) {
    auto const charge = tube.nodalCharge();
    auto const flux = tube.electricFlux();
    for (std::size_t i = 0; i < charge.size(); ++i) {
        double const left = i ? mesh.area[i - 1] : 0;
        double const right = i < mesh.area.size() ? mesh.area[i] : 0;
        double const background = mesh.corotation[i] * .5 * (left + right) * mesh.ds;
        near(flux[i + 1] - flux[i], charge[i] - background, 3e-13 * unit, "Gauss");
    }
}

void vacuum() {
    auto const mesh = Geometry::uniform(8, .25, 2., -.3 * unit);
    Tube tube(mesh, -.2 * field);
    double const before = tube.fieldEnergy();
    auto const step = tube.advance(.125 / c, .4 * unit * c);
    for (int i = 0; i < 10; ++i) {
        double const s = std::clamp((i - .5) * .25, 0., 2.);
        near(tube.electric(i) / field, -.2 + .3 * s + .025, 2e-15, "vacuum");
        near(tube.transported()[i], 0, 0, "vacuum charge");
    }
    near(tube.voltage() / field, .25, 2e-15, "vacuum integral");
    near((tube.fieldEnergy() - before - step.driver) / energy, 0, 1e-15, "vacuum work");
    gauss(tube, mesh);
}

void acceleration() {
    auto const mesh = Geometry::uniform(4, 1, 1, 0);
    Tube tube(mesh, field);
    struct Pair {
        Momentum electron, positron;
        double weight;
    };
    Pair const pair{{-.2, .4}, {.2, .4}, .1};
    double const added = tube.inject(1.03, pair, false);
    near(added / rest, .2 * std::sqrt(1.2), 1e-15, "pair energy");
    auto const result = tube.advance(.7 / c, 0);
    check(tube.particles().size() == 2, "pair survived");
    for (auto const &particle : tube.particles()) {
        int const sign = static_cast<int>(particle.sign);
        near(particle.p.parallel, sign * .5, 1e-12, "signed impulse");
        near(particle.s, 1.03 + sign * (std::sqrt(1.41) - std::sqrt(1.2)), 1e-12, "flight");
        near(particle.p.perpendicular, .4, 0, "pitch");
    }
    check(tube.transported()[1] > 0 && tube.transported()[2] > 0, "counterstreaming current");
    near((tube.inventory().energy - added - result.work) / rest, 0, 1e-14, "pair work");
    gauss(tube, mesh);
    double const emitted = tube.cool(0, .05);
    near(emitted / rest, .005, 1e-15, "radiation");
    near((tube.inventory().energy - added - result.work + emitted) / rest, 0, 1e-14, "recoil");
    rejected([&] { tube.cool(0, 10); });
    Tube cold(mesh, field);
    cold.supply(Sign::electron, 1, {.75});
    cold.cool(0, .25);
    auto const first = cold.advance(.5 / c, 0);
    near(first.returned.electrons, 1, 0, "immediate return");
    gauss(cold, mesh);
}

void boundaries() {
    auto mesh = Geometry::uniform(4, 1, 1, .01 * unit);
    mesh.lapse = {.8, .85, .9, .95, 1.};
    mesh.area = {1, 1.1, 1.2, 1.3};
    Tube tube(mesh, field, {{3.99, {.3}, .01 * number, Sign::electron}});
    auto const old = tube.inventory();
    double const initial = tube.fieldEnergy();
    auto const faces = tube.electricFlux();
    std::vector<double> previous(faces.begin(), faces.end());
    double const supplied = tube.supply(Sign::electron, .02 * number, {.2});
    double const injected = tube.inject(1.9, .03 * number, {.6}, {-.3});
    double const photons = tube.cool(2, .01);
    gauss(tube, mesh);
    double driver = 0, work = 0, losses = 0, removed = 0;
    for (int k = 0; k < 5; ++k) {
        auto const step = tube.advance(.9 / c, .01 * unit * c);
        if (!k) {
            // The outer electron hits the open end before its turning point.
            near(step.escaped.electrons / number, .01, 1e-15, "escape before turn");
            near(step.returned.electrons / number, .02, 1e-15, "surface return");
        }
        for (std::size_t i = 0; i < previous.size(); ++i) {
            near((faces[i] - previous[i] + tube.transported()[i]) / unit, .009, 2e-15, "Ampere");
            previous[i] = faces[i];
        }
        driver += step.driver;
        work += step.work;
        losses += step.returned.energy + step.escaped.energy;
        removed += step.returned.charge() + step.escaped.charge();
        gauss(tube, mesh);
    }
    auto const now = tube.inventory();
    near((now.charge() + removed - old.charge()) / unit, -.02, 2e-15, "net charge");
    near((tube.fieldEnergy() - initial - driver + work) / energy, 0, 3e-14, "field budget");
    near((now.energy + losses + photons - old.energy - injected - supplied - work) / energy,
        0, 3e-14, "particle budget");
    check(work > 0 && driver > 0, "active driver");
    rejected([&] { tube.inject(1, 2, {.4, .1}, {.5}); });
    rejected([&] { tube.supply(Sign::positron, 2, {-.2}); });
    rejected([&] { (void)tube.advance(1.1 / c, 0); });
}

void retry() {
    auto const mesh = Geometry::uniform(2, 1, 1, 0);
    Tube tube(mesh, .1 * field);
    tube.inject(.5, 40 * number, {0}, {0});
    bool failed = false;
    try {
        (void)tube.advance(.5 / c, 0);
    } catch (std::runtime_error const &) {
        failed = true;
    }
    check(failed, "underresolved plasma should require a shorter step");
    near(tube.particles().front().s, .5, 0, "failed attempt moved particles");
    near(tube.electric(1) / field, .1, 1e-15, "failed attempt moved field");
    (void)tube.advance(.01 / c, 0);
    gauss(tube, mesh);
}

struct State {
    double p, x;
    State add(double h, State b) const {
        return {p + h * b.p, x + h * b.x};
    }
};

template <class F>
State reference(State y, double until, F rhs) {
    double const h = until / 8192;
    for (int i = 0; i < 8192; ++i) {
        auto const a = rhs(y);
        auto const b = rhs(y.add(.5 * h, a));
        auto const d = rhs(y.add(.5 * h, b));
        auto const f = rhs(y.add(h, d));
        y = y.add(h / 6, a).add(h / 3, b).add(h / 3, d).add(h / 6, f);
    }
    return y;
}

double screen(int steps, State ref) {
    auto const mesh = Geometry::uniform(8, 1, 1, 0);
    Tube tube(mesh, .2 * field);
    for (int i = 0; i < 8; ++i) {
        tube.inject(i + .5, .5 * number, {0}, {0});
    }
    double const before = tube.inventory().energy + tube.fieldEnergy();
    for (int k = 0; k < steps; ++k) {
        (void)tube.advance(2. / (steps * c), 0);
        gauss(tube, mesh);
    }
    double const E = tube.electric(4) / field;
    check(E < 0 && std::abs(E) < .1, "first screening");
    near((tube.inventory().energy + tube.fieldEnergy() - before) / energy, 0, 5e-14, "cold energy");
    return std::hypot(E - ref.x, tube.particles()[7].p.parallel - ref.p);
}

// A dilute positron in the linear field of a stationary uniform background.
// Cross several links, resolving the same smooth reference characteristic.
double ramp(int n, State ref) {
    auto const mesh = Geometry::uniform(n, 1. / n, 1, -.5 * unit);
    Tube tube(mesh, .2 * field, {{.125, {.5}, .01, Sign::positron}});
    for (int i = 0; i < 2 * n; ++i) {
        (void)tube.advance(.5 / (n * c), 0);
    }
    check(tube.particles().size() == 1, "ramp survival");
    gauss(tube, mesh);
    auto const &p = tube.particles().front();
    near(p.p.parallel, ref.p, .25 / (n * n), "ramp momentum");
    return std::abs(p.s - ref.x);
}

double freeFall(int steps) {
    auto mesh = Geometry::uniform(4, 1, 1, 0);
    mesh.lapse = {.6, .7, .8, .9, 1};
    Tube tube(mesh, 0);
    tube.inject(1.99, number, {.15}, {.15});
    for (int k = 0; k < steps; ++k) {
        (void)tube.advance(3. / (steps * c), 0);
    }
    double const u = std::sinh(std::asinh(.15) - .3);
    double const s = 1.99 + 7.99 * (std::hypot(1., .15) / std::hypot(1., u) - 1);
    auto const &p = tube.particles().front();
    near((.6 + .1 * p.s) * p.p.gamma(), .799 * std::hypot(1., .15), 4e-15, "Killing energy");
    return std::hypot(p.p.parallel - u, p.s - s);
}

double orbit(int steps) {
    double error = 0;
    for (auto const sign : {Sign::electron, Sign::positron}) {
        Orbit gyro{{}, {.75, 0, 0}};
        Orbit drift{{}, {0, -.75, 0}};
        for (int i = 0; i < steps; ++i) {
            gyro.advance(sign, {}, {0, 0, field}, 1.25 / (steps * c));
            drift.advance(sign, {.6 * field, 0, 0}, {0, 0, field}, 1. / (steps * c));
        }
        near(std::hypot(gyro.momentum[0], gyro.momentum[1]), .75, 3e-14, "gyro energy");
        near(drift.position[1], -.6, 3e-14, "crossed drift");
        near(drift.momentum[0], 0, 3e-14, "crossed force");
        error += std::abs(gyro.momentum[1] + static_cast<int>(sign) * .75 * std::sin(1.));
    }
    return error;
}

}    // namespace

int main() {
    vacuum();
    acceleration();
    boundaries();
    retry();
    auto const ref = reference({0, .2}, 2., [](State y) -> State {
        return {y.x, -y.p / std::hypot(1., y.p)};
    });
    auto const linear = reference({.5, .125}, 1., [](State y) -> State {
        return {.2 + .5 * y.x, y.p / std::hypot(1., y.p)};
    });
    std::cout << "n screening free_fall gyration ramp\n";
    double a = 1, b = 1, d = 1, prev = 1;
    for (int n : {8, 16, 32, 64}) {
        double const x = screen(n, ref), y = freeFall(n), z = orbit(n);
        double const position = ramp(n, linear);
        std::cout << n << ' ' << x << ' ' << y << ' ' << z << ' ' << position << '\n';
        check(x < .28 * a && y < .35 * b && z < .28 * d, "second-order refinement");
        check(position < .35 * prev, "spatial refinement");
        prev = position;
        a = x;
        b = y;
        d = z;
    }
    check(a < 4e-5 && b < 1e-5 && d < 2e-5, "finest reference errors");
}
