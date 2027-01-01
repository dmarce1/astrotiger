// Independent physical checks for the static-chart gray M1 reference.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstring>
#include <iomanip>
#include <iostream>
#include <limits>
#include <numbers>
#include <stdexcept>
#include <string_view>
#include <vector>

#include "coord/radiation_reference.hpp"
#include "coord_modal_common.hpp"
#include "radiation_exchange.hpp"
#include "radiation_state.hpp"

namespace {

using check_modal::eps;
using check_modal::near;
using check_modal::require;
using check_modal::totals;
using check_modal::wedges;
using coord::Point;
using coord::Root;
using coord::radiation::Budget;
using coord::radiation::GrayM1;
namespace cf = coord::forest;
namespace cm = coord::modal;

using Law = GrayM1<2>;
using State = Law::State;
using Op = cm::Operator<2, 2, Law>;
using Amount = Budget::Amount;

// Dimensionless test units, c = 6, c/chat = 3. Keep nonzero transverse H_z.
Law const law(6, 3);
State beam(double energy) {
    return {energy, (2. / 3) * energy, (2. / 3) * energy, energy / 3};
}

void checkFlux() {
    for (auto [c, r] : {std::array{0., 1.}, std::array{1., 0.5},
             std::array{1., std::numeric_limits<double>::infinity()}}) {
        bool rejected = false;
        try {
            Law const invalid(c, r);
        } catch (std::invalid_argument const &) {
            rejected = true;
        }
        require(rejected, "invalid radiation speed");
    }
    GrayM1<3> const full(2);
    auto const n = Point<3>{-2. / 3, 1. / 3, 2. / 3};
    State const isotropic{3., 0., 0., 0.};
    auto const pressure = full.normalFlux(isotropic, n);
    near(pressure[0], 0, 0, "isotropic energy flux");
    for (int a = 0; a < 3; ++a) near(pressure[a + 1], 2 * n[a], 4 * eps, "isotropic pressure");
    require(full.normalFlux({}, n) == State{}, "vacuum flux");
    require(!Law::realizable({0., 0., 0., 0.125}) && !Law::realizable({1., 0.8, 0.6, 0.1}),
        "vacuum and transverse realizability");
    auto const left = beam(3.);
    auto const right = State{1., -0.25, 0.375, 0.125};
    // Check an interior point of the cone using the Eddington factor directly.
    double const f2 = 14. / 64;
    double const chi = (3 + 4 * f2) / (5 + 2 * std::sqrt(4 - 3 * f2));
    double const hn = 0.375;
    auto const interior = full.normalFlux(right, n);
    near(interior[0], 2 * hn, 4 * eps, "intermediate energy flux");
    for (int a = 0; a < 3; ++a)
        near(interior[a + 1], (1 - chi) * n[a] + (3 * chi - 1) * hn * right[a + 1] / f2,
            12 * eps, "M1 intermediate traction");
    // Independent parity with OctoII's flux-first Cartesian convention, at
    // amplitudes for which squaring the raw moments over/underflows.
    for (auto u : {left, right, isotropic, State{1., 1.e-10, 0., -2.e-11}}) {
        for (double scale : {0x1p-600, 1., 0x1p600}) {
            State scaled = u;
            for (auto &v : scaled) v *= scale;
            RadiationState<double, 3> const native({scaled[1], scaled[2], scaled[3], scaled[0]});
            State contracted{};
            for (int a = 0; a < 3; ++a) {
                auto const axis = native.flux(a);
                auto const reference = full.flux(scaled, a);
                for (int f = 0; f < 4; ++f) {
                    double const value = 2 * axis[(f + 3) % 4] / scale;
                    near(reference[f] / scale, value, 32 * eps, "Cartesian M1 parity");
                    contracted[f] += n[a] * value;
                }
            }
            auto const normal = full.normalFlux(scaled, n);
            for (int f = 0; f < 4; ++f)
                near(normal[f] / scale, contracted[f], 48 * eps, "normal contraction");
        }
    }
    auto const flux = full.riemann(left, right, n);
    auto const reverse = full.riemann(right, left, {-n[0], -n[1], -n[2]});
    auto const streaming = law.riemann(left, left, {0.6, 0.8});
    for (int f = 0; f < 4; ++f) {
        near(flux[f], -reverse[f], 8 * eps, "normal reversal");
        near(streaming[f], (28. / 15) * left[f], 16 * eps, "oblique exact streaming");
    }
    auto const g = coord::evaluate(Root<2>::affine(0, {-1., 0.}, {1., 4.}), {}, {});
    near(law.rate(left, g), 1.5, 4 * eps, "physical CFL");
    auto const warped = coord::evaluate(Root<2>::warp(0), {}, {0.5, 0.});
    near(law.rate(left, warped), 2 + 2 * std::hypot(1., 0.1 * std::numbers::pi),
        8 * eps, "off-axis speed bound");
    require(full.physical({3, 2, -4, 6}) == full.invariant({3, 2, -4, 6}), "full speed units");
}

void checkSeam(int refined) {
    Op const op(cf::coreWedges<2>(), wedges<2>(), cf::uniform<2>(std::array{0, 0, 0, refined, 0}), law);
    int count = 0;
    for (auto const &m : op.faces()) {
        if (op.leaf(m.owner).root != 0 || m.ownerFace != 3) continue;
        require(m.peerFace == 0 && m.orientation.axis[0] == -1, "reversed +y join");
        // Core x=t/2. The +y wedge uses the opposite tangent, x=xc-h*t_peer.
        // Set traces E_L=2+x and E_R=1-x/2 independently from the two leaf IDs.
        double const h = refined ? 0.25 : 0.5;
        double const xc = refined ? (m.tile == 0 ? -0.25 : 0.25) : 0;
        double const xp = refined ? 0.25 - 0.5 * op.leaf(m.peer).lower[1] : 0;
        Op::Field u(op.size()), weak(op.size());
        u[m.owner][0] = beam(2.);
        u[m.owner][2] = beam(0.5);
        u[m.peer][0] = beam(1. - 0.5 * xp);
        u[m.peer][1] = beam(0.5 * h);
        op.mortar(m, u, weak, cm::NoAudit{});
        // For d_y=2/3, GLF = (5 E_L - E_R)/3 = 3 + 11 x/6.
        auto const integral = beam(2 * h * (3 + 11 * xc / 6));
        auto const first = beam(-11 * h * h / 9);
        for (int f = 0; f < 4; ++f) {
            near(weak[m.peer][0][f], integral[f], 48 * eps, "tile integral");
            near(weak[m.peer][1][f], first[f], 48 * eps, "reversed tangent lift");
            near(weak[m.owner][0][f], -weak[m.peer][0][f], 0., "paired amount");
        }
        require(std::abs(weak[m.peer][1][0] - h * h) > 0.1,
            "unreversed trace must fail");
        if (refined) require(std::abs(weak[m.peer][0][0] - 2 * integral[0]) > 1.,
            "missing tile area factor must fail");
        ++count;
    }
    require(count == 1 + refined, "rotated tile count");
}

void checkArc() {
    auto leaves = cf::uniform<2>(std::array{1});
    auto const parent = leaves[1];
    leaves.erase(leaves.begin() + 1);
    for (int k = 3; k >= 0; --k) leaves.insert(leaves.begin() + 1, parent.child(k));
    Op const op(cf::polar<2>(), {Root<2>::annulus(0, 0.5, 2.)}, leaves, law);
    int count = 0;
    for (auto const &m : op.faces()) {
        if (m.ownerFace != 1 || op.leaf(m.owner).level != 1 || m.tile < 0) continue;
        Op::Field u(op.size()), weak(op.size());
        u[m.owner][0] = {6., 0., 0., 0.};
        u[m.peer][0] = {3., 0., 0., 0.};
        op.mortar(m, u, weak, cm::NoAudit{});
        // Quarter arc radius 5/4. Jump uses arc length. Pressure uses integral n dA.
        auto const &v = weak[m.peer][0];
        near(v[0], 3 * 1.25 * std::numbers::pi / 2, 64 * eps, "arc length");
        near(v[1], (m.tile == 0 ? 1 : -1) * 3 * 1.25, 64 * eps, "arc x traction");
        near(v[2], 3 * 1.25, 64 * eps, "arc y traction");
        near(v[3], 0., 0., "arc z traction");
        ++count;
    }
    require(count == 2, "two quarter arcs");
}

void checkLimiter() {
    using Cell = cm::Element<2, 3>;
    auto const root = Root<2>::warp(0);
    cf::Leaf<2> const leaf{0, 2, {0, 1}};
    Cell const cell(root, leaf);
    Cell::Modes<State> u{};
    u[0] = {2., 0.1, 0.2, -0.1};
    u[2] = {0.6, 1.8, 0., 1.};
    u[4] = {0., 0.8, -0.4, 0.8};
    u[5] = {0.25, 0., 1., -0.25};
    auto const before = cell.integral(u);
    require(std::abs(cell.mean(u)[0] - u[0][0]) > 1.e-3, "wrong modal anchor control");
    double const theta = law.limit(cell, u);
    require(theta > 0 && theta < 1, "troubled polynomial");
    // Independent order, analytic Jacobian and endpoint checks on the warped child.
    Amount actual{};
    coord::quadrature<2, dg_detail::Rule<17, Quadrature::gaussLobatto>>(
        [&](Point<2> const &s, double w) {
            auto const [x, y] = cf::bounds(leaf).logical(s);
            double const pi = std::numbers::pi;
            double const j = (1 + 0.1 * pi * std::cos(pi * x) * std::sin(pi * y)) / 64;
            auto const v = Cell::value(u, s);
            require(v[0] >= std::hypot(v[1], v[2], v[3]) - 16 * eps, "limited cone");
            for (int f = 0; f < 4; ++f) actual[f] += j * w * v[f];
        });
    for (int f = 0; f < 4; ++f)
        near(actual[f], before[f], 64 * eps * cell.volume(), "weighted limiter integral");
    u[0][3] = 9;
    auto const invalid = u;
    require(law.limit(cell, u) < 0 && u == invalid, "reject invalid mean without edits");
    Cell const flat(Root<2>::affine(0, {0., 0.}, {1., 1.}), leaf);
    u = {};
    u[2] = beam(1.);
    require(law.limit(flat, u) == 0 && u == Cell::Modes<State>{}, "vacuum mean");

    // Invalid input cannot be repaired by contraction, even if a previous
    // control already reduced theta to zero. Compare NaN payloads as bytes.
    Op::Cell const linear(Root<2>::affine(0, {0., 0.}, {1., 1.}), leaf);
    for (double bad : {std::numeric_limits<double>::infinity(),
             -std::numeric_limits<double>::infinity(), std::numeric_limits<double>::quiet_NaN()}) {
        for (int f = 0; f < 4; ++f) {
            State state{1., 0., 0., 0.};
            state[f] = bad;
            require(!Law::realizable(state), "nonfinite state accepted");
            for (double energy : {0., 1.}) {
                for (int k = 0; k < Op::Cell::count; ++k) {
                    Op::Modes damaged{};
                    damaged[0][0] = energy;
                    damaged[k][f] = bad;
                    auto const copy = damaged;
                    require(law.limit(linear, damaged) < 0, "nonfinite mean or control accepted");
                    for (int j = 0; j < Op::Cell::count; ++j)
                        require(std::memcmp(copy[j].data(), damaged[j].data(), 4 * sizeof(double)) == 0,
                            "nonfinite rejection changed modes");
                }
            }
        }
    }
}

void checkUniformBall() {
    using Ball = cm::Operator<3, 2, GrayM1<3>>;
    Ball const op(cf::coreWedges<3>(), wedges<3>(),
        cf::uniform<3>(std::array{0, 0, 0, 1, 0, 0, 0}), GrayM1<3>(1, 4));
    for (auto const &state : {State{2., 0., 0., 0.}, beam(3.)}) {
        Ball::Field u(op.size()), weak;
        for (auto &modes : u) modes[0] = state;
        auto const exterior = [&](auto, auto const &, double, auto const &) { return state; };
        auto const balance = op.residual(u, weak, 0., exterior);
        for (cf::Index i = 0; i < op.size(); ++i) {
            double const scale = op.cell(i).volume() * balance.rate * state[0];
            for (auto const &mode : weak[i])
                for (auto value : mode)
                    near(value, 0., (24 * 24 * 24 + 256) * eps * scale, "constant weak moment");
        }
        Ball::Scratch scratch;
        auto const step = op.advance(u, scratch, 0., 1., 0.4, exterior);
        require(!step.retries && step.minTheta == 1., "uniform ball stages");
        for (auto const &modes : u)
            for (int k = 0; k < Ball::Cell::count; ++k)
                for (int f = 0; f < 4; ++f)
                    near(modes[k][f], k ? 0. : state[f], 128 * eps * state[0], "constant step");
    }
}

void checkExchange() {
    // Existing point source only, c=1. Gas at rest, rho=1 and e=2 give E_eq=2.
    // Integrate a manufactured departure at the same warped physical points.
    auto const root = Root<2>::warp(0);
    for (double departure : {0., 1.}) {
        Amount gas{}, radiation{};
        coord::quadrature<2, dg_detail::Rule<18, Quadrature::gaussLegendre>>(
            [&](auto const &t, double w) {
                auto const g = coord::evaluate(root, {}, t);
                auto const [x, y] = g.x;
                std::array<double, 9> const u{0, 0, 0, 1, 2, departure * x, -departure * y,
                    0.25 * departure, 2 + departure * (x + y)};
                auto const s = radiationExchange<double>(u, 2, 3, 0.125, nullptr, nullptr, 5. / 3, 4);
                if (departure == 0) require(s == std::array<double, 9>{}, "thermal equilibrium");
                require(s[3] == 0, "exchange gas mass");
                for (int f = 0; f < 4; ++f) {
                    gas[f] += w * g.J * s[f ? f - 1 : 4];
                    radiation[f] += w * g.J * s[f ? f + 4 : 8];
                }
            });
        Law const reduced(1, 4);
        auto const transfer = reduced.invariant(radiation);
        State const exact{2, 1.5, -1.5, 0.75};
        for (int f = 0; f < 4; ++f) {
            near(gas[f], departure * exact[f], 32 * eps, "analytic material rate");
            near(gas[f] + transfer[f], 0., 32 * eps, "paired source rates");
        }
        if (departure) require(gas[0] + reduced.physical(radiation)[0] > 1.,
            "unweighted RSLA exchange must fail");
    }
}

void checkBudget(Law const &transport, Budget const &budget, int steps) {
    auto const residual = transport.invariant(budget.residual());
    auto const initial = transport.invariant(budget.initial);
    auto const out = transport.invariant(budget.boundary);
    auto const in = transport.invariant(budget.source);
    for (int f = 0; f < 4; ++f) {
        auto const scale = std::abs(initial[f]) + std::abs(out[f]) + std::abs(in[f]);
        require(std::isfinite(scale) && std::abs(residual[f]) <= (256 + 24 * steps) * eps * scale,
            "accepted radiation budget");
    }
}

void checkForced(double ratio) {
    // E=2+x/2+y/4+(1-3/ratio)t+t^2 on a 2 by 1 box. The outward energy
    // rate in stored units is 6/ratio and the volume source is 2+4t.
    Law const transport(6, ratio);
    Op const op(cf::Connectivity<2>{}, {Root<2>::affine(0, {0., 0.}, {2., 1.})},
        cf::uniform<2>(std::array{1}), transport);
    auto u = op.project([](auto const &x) { return beam(2 + x[0] / 2 + x[1] / 4); });
    Op::Scratch work;
    Budget b;
    b.initial = totals(op, u);
    // Copy the stage trace so that the time offset cancels over the boundary.
    // The intermediate RK states do not reproduce the exact t^2 term.
    constexpr double dt = 0.01;
    auto const step = op.advance(u, work, 0., dt, 0.6,
        [](auto, auto const &, double, auto const &inner) { return inner; },
        [](auto const &, double t, auto const &) { return beam(1 + 2 * t); });
    require(step.dt == dt && !step.retries, "prescribed RK step");
    b.accept(step.boundary, step.source);
    b.final = totals(op, u);
    checkBudget(transport, b, 1);
    auto const power = transport.invariant(b.boundary);
    auto const input = transport.invariant(b.source);
    auto const stored = transport.physical(b.final);
    double const amount = 5.25 + 2 * dt * (1 - 3 / ratio + dt);
    State const factors{1., 1. / 9, 1. / 9, 1. / 18};
    for (int f = 0; f < 4; ++f) {
        near(power[f], 6 * dt * factors[f], 64 * eps, "outward integrated energy and traction");
        near(input[f], 2 * ratio * dt * (1 + dt) * factors[f], 64 * eps, "weighted volume source");
        near(stored[f], amount * factors[f], 64 * eps, "physical stored amount");
    }
    if (ratio > 1) require(std::abs(transport.physical(b.boundary)[0] - power[0]) > 0.03,
        "missing reduction factor must fail");
    b.remap[1] = 0.25;
    b.floor[0] = 0.5;
    near(b.residual()[0], -0.5, 64 * eps, "floor correction sign");
    near(b.residual()[1], -0.25, 64 * eps, "remap correction sign");
}

void checkRetry() {
    Op const op(cf::Connectivity<2>{}, {Root<2>::affine(0, {0., 0.}, {1., 1.})},
        cf::uniform<2>(std::array{0}), law);
    Op::Field u(1);
    u[0][0] = beam(1);
    Op::Scratch work;
    Budget b;
    b.initial = totals(op, u);
    auto const step = op.advance(u, work, 0., 0.04, 0.6,
        [](auto, auto const &, double, auto const &inner) { return inner; },
        [](auto const &, double, auto const &) { return beam(-40); });
    require(step.retries == 1 && step.dt == 0.02, "negative trial mean requires rollback");
    b.accept(step.boundary, step.source);
    b.final = totals(op, u);
    checkBudget(law, b, 1);
    for (int f = 0; f < 4; ++f) {
        near(b.source[f], beam(-0.8)[f], 32 * eps, "accepted source only");
        near(b.final[f], beam(0.2)[f], 32 * eps, "retry from original state");
    }
}

struct Norm {
    long double measure{}, absolute{}, square{};
    void add(double dv, double e) {
        measure += dv;
        absolute += dv * std::abs(e);
        square += dv * e * e;
    }
    double l1() const { return absolute / measure; }
    double rms() const { return std::sqrt(square / measure); }
};

std::array<double, 4> pulse(int level, int refined) {
    auto const levels = std::array{level, level, level, level + refined, level};
    Op const op(cf::coreWedges<2>(), wedges<2>(), cf::uniform<2>(levels), law);
    std::vector<bool> band(op.size());
    int crossed = 0;
    for (auto const &m : op.faces()) {
        if (!m.rootSeam || op.leaf(m.owner).root != 0 || m.ownerFace != 3) continue;
        require(m.orientation.axis[0] == -1 && (m.tile >= 0) == bool(refined), "pulse seam");
        band[m.owner] = band[m.peer] = true;
        ++crossed;
    }
    require(crossed == 1 << (level + refined), "pulse tile count");

    // Exact optical vacuum solution with a single streaming direction.
    // The center moves from (-0.15,0.36) to (0.13,0.64), through y=0.5.
    auto const exact = [](Point<2> const &x, double t) {
        double const dx = x[0] + 0.15 - 4 * t / 3, dy = x[1] - 0.36 - 4 * t / 3;
        return beam(1 + 0.45 * std::exp(-6.25 * (dx * dx + dy * dy)));
    };
    auto u = op.project([&](auto const &x) { return exact(x, 0.); });
    Op::Scratch work;
    Budget budget;
    budget.initial = totals(op, u);
    double t = 0, theta = 1;
    int steps = 0, retries = 0;
    constexpr double end = 0.21;
    while (t < end) {
        auto const step = op.advance(u, work, t, end - t, 0.6,
            [&](auto, auto const &p, double time, auto const &) { return exact(p.x, time); });
        budget.accept(step.boundary, step.source);
        theta = std::min(theta, step.minTheta);
        retries += step.retries;
        t += step.dt;
        require(++steps < 1000, "pulse step bound");
    }
    budget.final = totals(op, u);
    checkBudget(law, budget, steps);
    Norm global, seam;
    double maximum = 0, minMargin = 1;
    for (cf::Index i = 0; i < op.size(); ++i) {
        auto const box = cf::bounds(op.leaf(i));
        coord::quadrature<2, dg_detail::Rule<8, Quadrature::gaussLegendre>>(
            [&](auto const &s, double w) {
                auto const g = coord::evaluate(op.root(i), box, s);
                auto const v = Op::Cell::value(u[i], s);
                auto const ref = exact(g.x, t);
                double const margin = v[0] - std::hypot(v[1], v[2], v[3]);
                require(v[0] > 0 && margin >= -96 * eps * v[0], "pulse outside the cone");
                minMargin = std::min(minMargin, margin);
                double error = 0;
                for (int f = 0; f < 4; ++f)
                    error = std::max(error, std::abs(v[f] - ref[f]));
                global.add(w * g.J, error);
                maximum = std::max(maximum, error);
                if (band[i]) seam.add(w * g.J, error);
            });
    }
    auto const residual = law.invariant(budget.residual());
    long double worst = 0;
    for (auto v : residual) worst = std::max(worst, std::abs(v));
    std::cout << "pulse n=" << (1 << level) << " ratio=" << (1 + refined)
              << " steps=" << steps << " retries=" << retries << " theta=" << theta
              << " budget=" << worst << " minMargin=" << minMargin << " max=" << maximum
              << " global=" << global.l1() << ',' << global.rms()
              << " seam=" << seam.l1() << ',' << seam.rms() << std::endl;
    require(maximum < 0.25, "resolved pulse");
    return {global.l1(), global.rms(), seam.l1(), seam.rms()};
}

void convergence() {
    for (int refined : {0, 1}) {
        std::array<double, 4> previous{};
        for (int level : {2, 3, 4}) {
            auto const errors = pulse(level, refined);
            if (level > 2) {
                for (int i = 0; i < 4; ++i)
                    require(std::log2(previous[i] / errors[i]) > 1.2, "second-order pulse convergence");
            }
            previous = errors;
        }
    }
}

}    // namespace

int main(int argc, char **argv) try {
    std::cout << std::setprecision(9);
    require(argc == 2, "expected reference or pulse");
    std::string_view const test(argv[1]);
    if (test == "reference") {
        checkFlux();
        checkSeam(0);
        checkSeam(1);
        checkArc();
        checkLimiter();
        checkUniformBall();
        checkExchange();
        checkForced(1);
        checkForced(3);
        checkRetry();
    } else if (test == "pulse") {
        convergence();
    } else {
        throw std::invalid_argument("Unknown M1 reference check");
    }
    return 0;
} catch (std::exception const &e) {
    std::cerr << e.what() << '\n';
    return 1;
}
