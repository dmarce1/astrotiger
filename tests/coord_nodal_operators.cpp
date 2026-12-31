// Independent physical and modal controls for the mapped Gauss operator.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <iostream>
#include <numbers>
#include <stdexcept>
#include <vector>

#if __has_include("coord/amr.hpp")
#include "coord/amr.hpp"
#endif
#include "coord/nodal_hydro.hpp"
#include "coord/nodal_transfer.hpp"
#include "coord_modal_common.hpp"

namespace {

using namespace check_modal;
namespace cn = coord::nodal;

void moments() {
    using Cell = cn::Element<2, 3>;
    using Scalar = std::array<double, 1>;
    using Modal = cm::Element<2, 3>;
    auto const root = Root<2>::warp(0);
    cf::Leaf<2> const leaf{0, 2, {0, 1}};
    Cell const e(root, leaf);
    Modal const modal(root, leaf);
    Modal::Modes<Scalar> const v{{{1.}, {-0.2}, {0.4}, {0.3}, {-0.1}, {0.2}}};
    Cell::Modes<Scalar> u;
    for (int k = 0; k < Cell::count; ++k) u[k] = Modal::value(v, Cell::node(k));
    auto const box = cf::bounds(leaf);
    long double integral = 0;
    quadrature<2, dg_detail::Rule<18, Quadrature::gaussLegendre>>(
        [&](Point<2> const &t, double w) {
            auto const [x, y] = t;
            auto const [a, b] = box.logical(t);
            double const pi = std::numbers::pi;
            double const j = (1 + 0.1 * pi * std::cos(pi * a) * std::sin(pi * b)) / 64.;
            double const f = 1 - 0.2 * y + 0.4 * x + 0.15 * (3 * y * y - 1) - 0.1 * x * y +
                0.1 * (3 * x * x - 1);
            integral += j * w * f;
            near(Cell::value(u, t)[0], f, 24 * eps, "pointwise reference");
        });
    for (int face = 0; face < 4; ++face)
        for (double x : {-1., -0.4, 0., 0.75, 1.}) {
            auto const t = cn::Operator<2, 3>::trace(face, {x});
            near(Cell::value(u, t)[0], Modal::value(v, t)[0], 32 * eps, "modal trace");
        }
    near(e.integral(u)[0], integral, 32 * eps * e.volume(), "physical integral");
    near(e.mean(u)[0], modal.mean(v)[0], 32 * eps, "modal weighted mean");
    require(std::abs(e.mean(u)[0] - 1) > 0.005, "flat-weight negative control");
    auto z = u;
    for (int k = 0; k < Cell::count; ++k) z[k][0] *= e.mass(k);
    e.solve(z);
    for (int k = 0; k < Cell::count; ++k) near(z[k][0], u[k][0], 4 * eps, "mass solve");
}

// Reconstruct the divergence from volume moments and independent whole-face
// quadrature. Repeat with raw collocation to expose aliasing in the same norm.
template <int N>
void metric(cn::Operator<3, N> const &op, cf::Index i) {
    using Op = cn::Operator<3, N>;
    using Cell = typename Op::Cell;
    using Rows = typename Cell::template Modes<Point<3>>;
    Rows m{}, raw{};
    auto const box = cf::bounds(op.leaf(i));
    auto const &cell = op.cell(i);
    for (int k = 0; k < Cell::count; ++k) {
        double w = 1;
        for (int d = 0; d < 3; ++d) w *= Cell::Grid::weights[Cell::digit(k, d)];
        auto const g = evaluate(op.root(i), box, Cell::node(k));
        for (int d = 0; d < 3; ++d) {
            Cell::weakDerivative(m, d, k, cell.area(k)[d]);
            auto row = g.G[d];
            for (double &x : row) x *= w;
            Cell::weakDerivative(raw, d, k, row);
        }
    }
    for (int face = 0; face < 6; ++face) {
        quadrature<2, dg_detail::Rule<26, Quadrature::gaussLegendre>>(
            [&](Point<2> const &s, double w) {
                auto const p = facePoint(op.root(i), box, face, s);
                auto const b = Cell::basis(Op::trace(face, s));
                for (int k = 0; k < Cell::count; ++k)
                    for (int a = 0; a < 3; ++a) {
                        m[k][a] -= w * p.area[a] * b[k];
                        raw[k][a] -= w * p.area[a] * b[k];
                    }
            });
    }
    double peak = 0, bad = 0;
    for (int k = 0; k < Cell::count; ++k)
        for (int a = 0; a < 3; ++a) {
            near(m[k][a], 0, 1024 * eps * std::pow(cell.volume(), 2. / 3), "metric identity");
            peak = std::max(peak, std::abs(m[k][a]));
            bad = std::max(bad, std::abs(raw[k][a]));
        }
    require(bad > 1.e-6, "raw samples must fail");
    std::cout << "P" << N - 1 << " metric " << peak << " raw " << bad << '\n';
}

template <int D, int N>
void freeStream(cn::Operator<D, N> const &op, Gas<D> const &state, bool mixed) {
    using Op = cn::Operator<D, N>;
    auto const u = op.project([&](auto const &) { return state; });
    auto const bc = [&](auto, auto const &, double, auto const &) { return state; };
    typename Op::Field r;
    std::vector<std::uint8_t> flags(op.size());
    if (mixed)
        for (cf::Index i = 0; i < op.size(); ++i) flags[i] = (i % 3) != 1;
    int hanging = 0, conforming = 0;
    auto const balance = op.residual(u, r, 0., bc, {}, [&](auto const &m, auto const &, auto const &) {
        if (m.rootSeam) ++(m.tile < 0 ? conforming : hanging);
    }, flags);
    if (op.root(0).kind() != Chart::warp)
        require(hanging && conforming, "missing seam coverage");
    op.solve(r);
    double peak = 0;
    for (cf::Index i = 0; i < op.size(); ++i) {
        typename Op::Modes local;
        op.localRate(i, u[i], local, 0., cm::NoSource{});
        for (int k = 0; k < Op::Cell::count; ++k) {
            for (int f = 0; f < Op::fields; ++f) {
                near(local[k][f], 0, 32 * eps * balance.rate, "predictor free stream");
                near(r[i][k][f], 0, 1024 * eps * balance.rate, "uniform moving gas");
                peak = std::max(peak, std::abs(r[i][k][f]));
            }
        }
    }
    std::cout << D << "D P" << N - 1 << " cells " << op.size() << " mixed " << mixed
              << " max RHS " << peak << " rate " << balance.rate << '\n';
}

template <int N>
void seams() {
    using Op = cn::Operator<3, N>;
    auto const state = gas<3>(1., {0.25, -0.125, 0.375});
    Op const ball(cf::coreWedges<3>(), wedges<3>(), cf::uniform<3>(std::array{0, 0, 1, 1, 0, 1, 0}));
    metric(ball, 1);
    freeStream(ball, state, false);
    if constexpr (N == 3) freeStream(ball, state, true);
    Op const cylinder(cf::coreWedges<3>(2), wedges<3>(2), cf::uniform<3>(std::array{0, 0, 1, 1, 0}));
    freeStream(cylinder, state, false);
    freeStream(cn::Operator<2, N>(cf::Connectivity<2>{}, {Root<2>::warp(0)},
        cf::uniform<2>(std::array{1})), gas<2>(1., {0.25, -0.125}), false);
}

void annulus(int split) {
    using Op = cn::Operator<2, 3>;
    auto leaves = cf::uniform<2>(std::array{1});
    auto const parent = leaves[split];
    leaves.erase(leaves.begin() + split);
    for (int k = 3; k >= 0; --k) leaves.insert(leaves.begin() + split, parent.child(k));
    Op const op(cf::polar<2>(), {Root<2>::annulus(0, 0.5, 2.)}, leaves);
    auto const u = op.project([](auto const &) { return gas<2>(1., {0.25, -0.125}); });
    int found = 0;
    for (auto const &m : op.faces()) {
        auto const &owner = op.leaf(m.owner);
        if (m.ownerFace / 2 || m.tile < 0 || owner.lower[1] != 0) continue;
        for (int mask = 0; mask < 4; ++mask) {
            std::vector<std::uint8_t> flags(op.size());
            flags[m.owner] = mask & 1;
            flags[m.peer] = mask & 2;
            Op::Field weak(op.size());
            long double flux = 0;
            op.mortar(m, u, weak, [&](auto const &, auto const &, auto const &f) {
                flux += f.getDensity();
            }, flags);
            double const expected = (m.ownerFace == 1 ? 1. : -1.) * (m.tile ? -15. : 5.) / 32;
            near(flux, expected, 96 * eps, "signed analytic quarter arc");
            op.solve(weak);
            auto const a = op.cell(m.owner).integral(weak[m.owner]);
            auto const b = op.cell(m.peer).integral(weak[m.peer]);
            near(a.getDensity(), -expected, 128 * eps, "coarse physical lift");
            for (int f = 0; f < Op::fields; ++f) near(a[f], -b[f], 128 * eps, "opposite lifts");
        }
        ++found;
    }
    require(found == 2, "missing hanging quarter arcs");
}

template <int N>
void transfer() {
    using Op = cn::Operator<2, N, cm::Advection<2>>;
    using Cell = typename Op::Cell;
    auto const build = [](int level) {
        return Op(cf::Connectivity<2>{}, {Root<2>::warp(0)}, cf::uniform<2>(std::array{level}));
    };
    auto const a = build(1), b = build(2);
    cn::Transfer<2, N> const policy;
    typename Op::Field u(a.size()), v(b.size());
    auto const poly = [](Point<2> const &t) {
        return 0.4 + 0.3 * t[0] - 0.1 * std::pow(t[1], N - 1) * t[0];
    };
    for (cf::Index i = 0; i < a.size(); ++i) {
        for (int k = 0; k < Cell::count; ++k) u[i][k][0] = poly(Cell::node(k));
        for (int bits = 0; bits < 4; ++bits) {
            auto const j = 4 * i + bits;
            v[j] = policy.prolong(a, i, u[i], b, j, bits);
            for (int k = 0; k < Cell::count; ++k) {
                auto const [x, y] = Cell::node(k);
                near(v[j][k][0], poly({(x + 2 * (bits & 1) - 1) / 2, (y + (bits & 2) - 1) / 2}),
                    48 * eps, "child ordering");
            }
            long double integral = 0;
            quadrature<2, dg_detail::Rule<18, Quadrature::gaussLegendre>>(
                [&](Point<2> const &t, double w) {
                    auto const [x, y] = t;
                    double const r = (x + 2 * b.leaf(j).lower[0] - 3) / 4;
                    double const z = (y + 2 * b.leaf(j).lower[1] - 3) / 4;
                    double const pi = std::numbers::pi;
                    double const jac = 1 + 0.1 * pi * std::cos(pi * r) * std::sin(pi * z);
                    auto const &p = a.leaf(i).lower;
                    integral += w * jac * poly({2 * r + 1 - 2 * p[0], 2 * z + 1 - 2 * p[1]}) / 64;
                });
            near(b.cell(j).integral(v[j])[0], integral, 64 * eps * b.cell(j).volume(),
                "analytic J-weighted child integral");
        }
        auto const r = policy.restrict(b, 4 * i, v, a, i);
        for (int k = 0; k < Cell::count; ++k)
            near(r[k][0], u[i][k][0], 128 * eps, "transfer roundtrip");
    }
    near(totals(a, u)[0], totals(b, v)[0], 48 * eps, "child budget");
#if __has_include("coord/amr.hpp")
    auto const split = coord::adaptivity::remap<2>(a, u, b, policy);
    require(split.field == v && split.budget.splits == a.size(), "06 prolong");
    v[0][0][0] += 0.7;
    auto const merged = coord::adaptivity::remap<2>(b, v, a, policy);
    near(totals(a, merged.field)[0], totals(b, v)[0], 48 * eps, "06 physical restriction");
    std::cout << "06 weighted transfer P" << N - 1 << " checked\n";
#endif
}

// Three +X shell wedges. At radius R the outward area vector is
// R^2 (1,a,b)/(1+a^2+b^2)^2 da db. On each quadrant the x moment follows
// from div((a,b)/(1+a^2+b^2)); the a and b moments integrate directly.
void shells(bool innerFine) {
    using Op = cn::Operator<3, 3>;
    using Modal = cm::Operator<3, 3>;
    cf::Connectivity<3> mesh(3);
    mesh.connect({0, 1}, {1, 0});
    mesh.connect({1, 1}, {2, 0});
    std::vector<Root<3>> const roots{Root<3>::shell(0, 1, 2, 1),
        Root<3>::shell(1, 2, 3, 1), Root<3>::shell(2, 3, 4, 1)};
    auto const leaves = cf::uniform<3>(std::array{int(innerFine), int(!innerFine), int(!innerFine)});
    Op const op(mesh, roots, leaves);
    Modal const other(mesh, roots, leaves);
    auto const initial = [](Point<3> const &x) {
        return gas<3>(1 + (0.2 * x[1] - 0.125 * x[2]) / x[0], {0.25, 0., 0.});
    };
    auto const u = op.project(initial);
    auto const modal = other.project(initial);
    auto const mass = totals(op, u)[3];
    near(mass, 14 * std::numbers::pi, 256 * eps * mass, "exact shell sector mass");
    near(mass, totals(other, modal)[3], 256 * eps * mass, "modal shell sector mass");
    freeStream(op, gas<3>(1., {0.25, -0.125, 0.375}), false);
    if (innerFine) freeStream(op, gas<3>(1., {0.25, -0.125, 0.375}), true);
    double const root2 = std::sqrt(2.);
    double const a0 = std::atan(1 / root2) / root2;
    double const a1 = 0.5 * (std::numbers::pi / 4 - a0);
    int found = 0;
    for (auto const &m : op.faces()) {
        if (!m.rootSeam || m.tile < 0) continue;
        double const su = m.tile & 1 ? 1. : -1., sv = m.tile & 2 ? 1. : -1.;
        double const exact = (innerFine ? -1. : 1.) * (a0 + (0.2 * su - 0.125 * sv) * a1);
        Op::Field weak(op.size());
        Modal::Field moments(other.size());
        long double flux = 0, reference = 0;
        op.mortar(m, u, weak, [&](auto const &, auto const &, auto const &f) {
            flux += f.getDensity();
        });
        other.mortar(m, modal, moments, [&](auto const &, auto const &, auto const &f) {
            reference += f.getDensity();
        });
        near(flux, exact, 256 * eps, "signed spherical quadrant flux");
        near(flux, reference, 256 * eps, "modal spherical quadrant flux");
        for (auto side : {m.owner, m.peer}) {
            // Check more than the totals. Pair both nodal lifts
            // against every total-degree mode on each side of this tile.
            for (int l = 0; l < Modal::Cell::count; ++l) {
                long double moment = 0;
                for (int k = 0; k < Op::Cell::count; ++k)
                    moment += weak[side][k].getDensity() * Modal::Cell::basis(Op::Cell::node(k))[l];
                near(moment, moments[side][l].getDensity(), 256 * eps, "modal adjoint lift");
            }
        }
        ++found;
    }
    require(found == 4, "spherical tile coverage");
}

}    // namespace

int main() {
    moments();
    annulus(0);
    annulus(1);
    transfer<2>();
    transfer<3>();
    transfer<4>();
    seams<2>();
    seams<3>();
    seams<4>();
    shells(false);
    shells(true);
}
