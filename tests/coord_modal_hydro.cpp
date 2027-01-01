// Analytic controls for physical means, curved fluxes and all modal stages.
#include <algorithm>
#include <array>
#include <cmath>
#include <iostream>
#include <numbers>
#include <vector>

#include "coord_modal_common.hpp"

namespace check_modal {

void weighted() {
    using E = cm::Element<2, 3>;
    using S = std::array<double, 1>;
    auto const root = Root<2>::warp(0);
    double volume = 0;
    for (int y = 0; y < 2; ++y) {
        cf::Leaf<2> const leaf{0, 2, {0, y}};
        volume += E(root, leaf).volume();
    }
    near(volume, 0.125 + 0.05 / std::numbers::pi, 24 * eps, "warped volume");
    cf::Leaf<2> const leaf{0, 2, {0, 1}};
    E const e(root, leaf);
    E::Modes<S> u{{{1.}, {-0.2}, {0.4}, {0.3}, {-0.1}, {0.2}}};
    auto const box = cf::bounds(leaf);
    // Independent rule, analytic Jacobian and explicit graded polynomials.
    std::array<long double, E::count> moments{};
    quadrature<2, dg_detail::Rule<18, Quadrature::gaussLegendre>>(
        [&](Point<2> const &s, double w) {
            auto const [x, y] = s;
            auto const [a, b] = box.logical(s);
            double const pi = std::numbers::pi;
            double const j = (1 + 0.1 * pi * std::cos(pi * a) * std::sin(pi * b)) / 64.;
            std::array const p{1., y, x, 1.5 * y * y - 0.5, x * y, 1.5 * x * x - 0.5};
            double f = 0;
            for (int i = 0; i < E::count; ++i) f += p[i] * u[i][0];
            near(E::value(u, s)[0], f, 8 * eps, "mode ordering");
            for (int i = 0; i < E::count; ++i) moments[i] += w * j * p[i] * f;
        });
    near(e.integral(u)[0], moments[0], 32 * eps * e.volume(), "physical integral");
    require(std::abs(e.mean(u)[0] - u[0][0]) > 0.005, "mean differs from constant coefficient");
    E::Modes<S> rhs{};
    for (int i = 0; i < E::count; ++i) rhs[i][0] = moments[i];
    e.solve(rhs);
    auto const projected = e.project(root, leaf, [&](Point<2> const &x) {
        return E::value(u, inverse(root, box, x).value());
    });
    for (int i = 0; i < E::count; ++i) {
        near(rhs[i][0], u[i][0], 64 * eps, "weighted solve");
        near(projected[i][0], u[i][0], 128 * eps, "weighted projection");
    }
    E::Modes<Gas<2>> troubled{};
    troubled[0] = gas<2>(1, {0.25, -0.125});
    troubled[2].setDensity(1.4);
    auto const before = e.mean(troubled);
    double const theta = cm::Euler<2>{}.limit(e, troubled);
    require(theta > 0 && theta < 1, "limiter engaged");
    auto const after = e.mean(troubled);
    for (int f = 0; f < Gas<2>::kFields; ++f)
        near(before[f], after[f], 16 * eps, "conserved limiter anchor");
    for (double x : {-1., 1.}) {
        auto const v = E::value(troubled, {x, 1.});
        require(v.getDensity() > 0 && v.energyResidual(1 / v.getDensity()) > 0, "limited state");
    }
    troubled[0].setDensity(-1);
    require(cm::Euler<2>{}.limit(e, troubled) < 0, "invalid mean must fail");
}

template <int D, int N>
void uniformGas(cm::Operator<D, N> const &op, Gas<D> const &state) {
    using Op = cm::Operator<D, N>;
    using Field = typename Op::Field;
    Field u(op.size()), rhs;
    for (auto &cell : u) cell[0] = state;
    auto const bc = [&](auto, auto const &, double, auto const &) { return state; };
    auto const balance = op.residual(u, rhs, 0., bc);
    require(balance.rate > 0 && std::isfinite(balance.rate), "finite CFL");
    std::vector<double> tolerance(op.size());
    double const depth = D == 3 ? 24 * 24 * 24 : 24 * 24;
    double peak = 0;
    for (cf::Index i = 0; i < op.size(); ++i) {
        auto const &cell = op.cell(i);
        double const weakTol = (depth + 256) * eps * cell.volume() * balance.rate;
        for (auto const &mode : rhs[i])
            for (double f : mode) near(f, 0., weakTol, "constant weak moment");
        // Maximum absolute row sum of M^-1 via a simultaneous unit solve.
        constexpr int n = Op::Cell::count;
        std::array<std::array<double, n>, n> inv{};
        for (int j = 0; j < n; ++j) inv[j][j] = 1;
        cell.solve(inv);
        for (auto const &row : inv) {
            double sum = 0;
            for (double v : row) sum += std::abs(v);
            tolerance[i] = std::max(tolerance[i], sum * weakTol);
        }
    }
    op.solve(rhs);
    auto const check = [&](Field const &du) {
        for (cf::Index i = 0; i < op.size(); ++i)
            for (auto const &mode : du[i])
                for (double f : mode) {
                    near(f, 0, tolerance[i], "constant derivative");
                    peak = std::max(peak, std::abs(f));
                }
    };
    check(rhs);
    typename Op::Scratch scratch;
    int stages = 0;
    auto const step = op.advance(u, scratch, 0., 1., 0.4, bc, cm::NoSource{},
        [&](int s, auto const &step, auto const &b, Field const &stage, Field const &rate) {
            require(s == stages++ && b.rate * step.dt <= 0.4, "stage CFL");
            check(rate);
            for (cf::Index i = 0; i < op.size(); ++i)
                for (int k = 0; k < Op::Cell::count; ++k)
                    for (int f = 0; f < Op::fields; ++f)
                        near(stage[i][k][f], k ? 0 : state[f], tolerance[i] * step.dt + 8 * eps,
                            "constant stage");
        });
    require(stages == 3 && step.minTheta == 1 && !step.retries, "three unlimited stages");
    std::cout << "uniform D=" << D << " N=" << N << " leaves=" << op.size()
              << " maxRhs=" << peak << " dt=" << step.dt << '\n';
}

void annulus(int split) {
    using Op = cm::Operator<2, 3>;
    auto leaves = cf::uniform<2>(std::array{1});
    if (split >= 0) {
        auto const parent = leaves[split];
        leaves.erase(leaves.begin() + split);
        for (int k = 3; k >= 0; --k) leaves.insert(leaves.begin() + split, parent.child(k));
    }
    Op const op(cf::polar<2>(), {Root<2>::annulus(0, 0.5, 2.)}, leaves);
    auto const state = gas<2>(1., {0.25, -0.125});
    uniformGas(op, state);
    Op::Field u(op.size());
    for (auto &cell : u) cell[0] = state;
    int found = 0;
    for (auto const &m : op.faces()) {
        auto const &owner = op.leaf(m.owner);
        if (m.ownerFace / 2 != 0 || owner.level != 1 || owner.lower[1] != 0) continue;
        Op::Field r(op.size());
        long double flux = 0;
        int count = 0;
        op.mortar(m, u, r, [&](auto const &, auto const &, auto const &f) {
            ++count;
            flux += f.getDensity();
        });
        double const expected = m.tile < 0 ? -10. / 32 : m.tile == 0 ? 5. / 32 : -15. / 32;
        double const sign = m.ownerFace == 1 ? 1. : -1.;
        near(flux, sign * expected, 256 * eps, "analytic annulus flux");
        near(r[m.owner][0].getDensity(), -flux, 32 * eps, "coarse lift");
        for (int f = 0; f < Op::fields; ++f)
            near(r[m.owner][0][f], -r[m.peer][0][f], 0., "bitwise opposite lifts");
        require(count == 15, "one solve per canonical quadrature point");
        ++found;
    }
    require(found == (split < 0 ? 1 : 2), "annular tile coverage");
}

// Two unit-width cells advect a constant at speed one. Each physical
// boundary sees one signed flux per stage, with one shared interior solve.
struct FluxAudit {
    using Op = cm::Operator<1, 1, cm::Advection<1>>;
    mutable int stages = 0, interior = 0;
    mutable std::array<int, 2> exterior{};

    void operator()(Op::Mortar const &m, auto const &, Op::State const &f) const {
        ++interior;
        near(f[0], m.owner == 0 ? 2. : -2., 8 * eps, "interior flux");
    }

    void boundary(cf::Index i, auto const &p, Op::State const &f) const {
        require(i < 2 && p.x[0] == 2. * i, "exterior flux owner");
        ++exterior[i];
        near(f[0], i ? 2. : -2., 8 * eps, "signed exterior flux");
    }

    auto residual(Op const &op, Op::Field const &u, Op::Field &weak, double t,
        auto const &bc) const {
        constexpr std::array time{0., 0.125, 0.0625};
        require(stages < 3 && time[stages] == t, "flux stage time");
        ++stages;
        return op.residual(u, weak, t, bc, cm::NoSource{}, *this);
    }
};

void fluxStages() {
    using Op = FluxAudit::Op;
    Op const op(cf::Connectivity<1>{}, {Root<1>::affine(0, {0.}, {2.})},
        cf::uniform<1>(std::array{1}), {{1.}});
    auto u = op.project([](auto const &) { return Op::State{2.}; });
    auto const before = u;
    Op::Scratch scratch;
    FluxAudit audit;
    auto const step = op.advance(u, scratch, 0., 0.125, 0.75,
        [](auto, auto const &, double, auto const &v) { return v; }, audit);
    require(audit.stages == 3 && audit.interior == 3 && audit.exterior == std::array{3, 3},
        "one canonical flux per face per stage");
    require(!step.retries && step.dt == 0.125 && u == before, "flux observer changed solution");
}

void forcing() {
    using Op = cm::Operator<2, 3, cm::Advection<2>>;
    Op const op(cf::Connectivity<2>{}, {Root<2>::warp(0)}, cf::uniform<2>(std::array{1}),
        {{0., 0.}});
    auto const profile = [](Point<2> const &x) { return Op::State{1 + x[0] * x[1]}; };
    auto const ref = op.project(profile);
    Op::Field u(op.size());
    Op::Scratch work;
    auto const step = op.advance(u, work, 0.2, 0.3, 0.25,
        [](auto, auto const &, double, auto const &v) { return v; },
        [&](auto const &x, double t, auto const &) { return Op::State{3 * t * t * profile(x)[0]}; });
    double const factor = 0.125 - 0.008;
    near(step.source[0], factor * 1.25, 64 * eps, "time-integrated physical source");
    near(totals(op, u)[0], step.source[0], 64 * eps, "source budget");
    for (cf::Index i = 0; i < op.size(); ++i)
        for (int k = 0; k < Op::Cell::count; ++k)
            near(u[i][k][0], factor * ref[i][k][0], 64 * eps, "weighted source moment");
}

void obliqueFlux() {
    auto const l = gas<3>(0.8, {-0.2, 0.1, 0.4}, 1.25);
    auto const r = gas<3>(1.6, {0.3, -0.2, 0.15}, 0.7);
    for (Point<3> const n : {Point<3>{-2. / 3, 1. / 3, -2. / 3}, Point<3>{0., 0.6, 0.8},
             Point<3>{1., 0., 0.}}) {
        auto const speed = [&](auto const &u) {
            double vn = 0;
            for (int d = 0; d < 3; ++d) vn += n[d] * u[d] / u.getDensity();
            return std::abs(vn) + std::sqrt(Gas<3>::kGamma * u.getPressure() / u.getDensity());
        };
        double const lambda = std::max(speed(l), speed(r));
        auto const flux = cm::Euler<3>{}.riemann(l, r, n);
        for (int f = 0; f < Gas<3>::kFields; ++f) {
            double expected = -lambda * (r[f] - l[f]);
            for (int d = 0; d < 3; ++d) expected += n[d] * (l.flux(d)[f] + r.flux(d)[f]);
            near(flux[f], 0.5 * expected, 32 * eps, "oblique LLF in physical components");
        }
    }
}

void recovery() {
    using Op = cm::Operator<1, 1>;
    Op const op(cf::Connectivity<1>{}, {Root<1>::affine(0, {0.}, {1.})},
        cf::uniform<1>(std::array{0}));
    auto u = op.project([](auto const &) { return gas<1>(1., {0.}); });
    Op::Scratch work;
    auto const bc = [](auto, auto const &, double, auto const &v) { return v; };
    double sink = -20.;
    auto const source = [&](auto const &, double, auto const &) {
        Op::State s;
        s.setDensity(sink);
        return s;
    };
    auto const step = op.advance(u, work, 0., 0.06, 0.5, bc, source);
    require(step.retries == 1 && step.dt == 0.03, "negative mean must reject full trial");
    near(step.source.getDensity(), -0.6, 16 * eps, "only accepted sources counted");
    near(u[0][0].getDensity(), 0.4, 16 * eps, "rejected state discarded");
    auto const before = u;
    sink = -1.e10;
    bool rejected = false;
    try {
        op.advance(u, work, step.dt, 0.06, 0.5, bc, source);
    } catch (std::domain_error const &) {
        rejected = true;
    }
    require(rejected && before == u, "exhausted retries preserve caller state");
}

void checks() {
    weighted();
    forcing();
    fluxStages();
    obliqueFlux();
    recovery();
    for (int split : {-1, 0, 1}) annulus(split);
    auto const gas2 = gas<2>(1., {0.25, -0.125});
    uniformGas(cm::Operator<2, 3>(cf::coreWedges<2>(), wedges<2>(),
        cf::uniform<2>(std::array{0, 0, 1, 1, 0})), gas2);
    uniformGas(cm::Operator<2, 3>(cf::Connectivity<2>{}, {Root<2>::warp(0)},
        cf::uniform<2>(std::array{1})), gas2);
    for (int level : {0, 1}) {
        auto const leaves = cf::uniform<3>(std::array{level, 0, 1, 1, 0, 1, 0});
        uniformGas(cm::Operator<3, 3>(cf::coreWedges<3>(), wedges<3>(), leaves),
            gas<3>(1., {0.25, -0.125, 0.1875}));
    }
    bool rejected = false;
    try {
        auto roots = wedges<2>();
        roots[2] = Root<2>::disk(2, 0.45, 2.);
        cm::Operator<2, 2> bad(cf::coreWedges<2>(), roots,
            cf::uniform<2>(std::array{0, 0, 0, 0, 0}));
    } catch (std::invalid_argument const &) {
        rejected = true;
    }
    require(rejected, "incompatible seam");
}

}    // namespace check_modal

int main() {
    check_modal::checks();
}
