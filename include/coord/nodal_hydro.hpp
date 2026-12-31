// Static mapped Gauss DG. One physical flux per mortar quadrature point.
#pragma once

#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <span>
#include <stdexcept>
#include <type_traits>
#include <utility>
#include <vector>

#include "coord/modal_hydro.hpp"
#include "coord/nodal_subcell.hpp"

namespace coord::nodal {

template <int D, int N, class Law = modal::Euler<D>>
class Operator {
    using FV = detail::Subcells<D, N>;
    using Rule = modal::detail::Rule;
    using Tangent = Point<D - 1>;

public:
    using Cell = Element<D, N>;
    using State = typename Law::State;
    using Modes = typename Cell::template Modes<State>;
    using Field = std::vector<Modes>;
    using Index = forest::Index;
    using Leaf = forest::Leaf<D>;
    using Mortar = forest::Mortar<D>;
    using Flags = std::span<std::uint8_t const>;
    static constexpr int fields = Law::fields;

    struct Balance {
        State boundary{}, source{};
        double rate = 0;
    };

    Operator(forest::Connectivity<D> const &mesh, std::vector<Root<D>> roots,
        std::vector<Leaf> leaves, Law law = {})
      : roots_(std::move(roots))
      , leaves_(std::move(leaves))
      , law_(law) {
        if (roots_.size() != mesh.roots()) throw std::invalid_argument("Missing nodal roots");
        for (Index i = 0; i < roots_.size(); ++i)
            if (roots_[i].id() != i) throw std::invalid_argument("Misordered nodal roots");
        forest::plan(mesh, leaves_, [&](Mortar const &m) {
            if (m.rootSeam) validate(mesh, m);
            faces_.push_back(m);
        }, [&](Index i, forest::RootFace f) { exterior_.push_back({i, f.face}); });
        cells_.reserve(leaves_.size());
        for (auto const &leaf : leaves_) cells_.emplace_back(roots_[leaf.root], leaf);
    }

    std::size_t size() const { return cells_.size(); }
    auto const &cell(Index i) const { return cells_[i]; }
    auto const &root(Index i) const { return roots_[leaves_[i].root]; }
    auto const &leaf(Index i) const { return leaves_[i]; }
    auto const &faces() const { return faces_; }

    double rate(Index i, int k, State const &v, bool fv) const {
        // The degree estimate and the narrowest quadrature control volume
        // both use a reference interval of length two. Weights cancel.
        double const factor = fv ? std::max(2. * N - 1, 2 / Cell::Grid::weights.front()) :
                                   2. * N - 1;
        return factor * law_.rate(v, Metric<D>{{}, {}, cell(i).mass(k), cell(i).area(k)});
    }

    // Each value of the tensor polynomial is a convex combination of its
    // Bernstein coefficients. A single contraction covers every rotated or
    // hanging trace, including those introduced by a neighboring FV element.
    double limit(Index i, Modes &u) const {
        if constexpr (requires(State s) { s.getDensity(); s.getTau(); s.getEnergy(); }) {
            auto const m = cell(i).mean(u);
            if (!positive(m)) return -1;
            Modes control;
            for (int f = 0; f < fields; ++f) {
                typename Cell::Basis v;
                for (int k = 0; k < Cell::count; ++k) v[k] = u[k][f];
                Cell::Grid::template toBernstein<Placement::inPlace>(v);
                for (int k = 0; k < Cell::count; ++k) control[k][f] = v[k];
            }
            double theta = 1;
            for (auto const &v : control) {
                if (positive(v)) continue;
                double lo = 0, hi = 1;
                for (int step = 0; step < 36; ++step) {
                    double const mid = 0.5 * (lo + hi);
                    State trial;
                    for (int f = 0; f < fields; ++f) trial[f] = m[f] + mid * (v[f] - m[f]);
                    (positive(trial) ? lo : hi) = mid;
                }
                theta = std::min(theta, lo * (1 - 0x1p-24));
            }
            if (theta == 0) u.fill(m);
            else if (theta < 1) Cell::scale(u, m, theta);
            return theta;
        } else {
            return law_.limit(cell(i), u);
        }
    }

    Field project(auto const &sample) const {
        Field u(size());
        for (Index i = 0; i < size(); ++i) {
            u[i] = Cell::project(root(i), leaf(i), sample);
            if (limit(i, u[i]) < 0) throw std::domain_error("Inadmissible initial nodal mean");
        }
        return u;
    }

    static Point<D> trace(int face, Tangent const &s) {
        Point<D> t;
        for (int d = 0, j = 0; d < D; ++d)
            t[d] = d == face / 2 ? (face % 2 ? 1. : -1.) : s[j++];
        return t;
    }

    void mortar(Mortar const &m, Field const &u, Field &weak, auto const &audit,
        Flags flags = {}) const {
        assert(u.size() == size() && weak.size() == size() && &weak != &u);
        assert(flags.empty() || flags.size() == size());
        Index const i = m.owner, j = m.peer;
        auto q = rule(i);
        if (rule(j).nodes.size() > q.nodes.size()) q = rule(j);
        bool const left = flagged(flags, i), right = flagged(flags, j);
        FV::integrate(q, m.tile, left, right, [&](Tangent const &s, double w) {
            auto const p = forest::ownerPoint(m, leaf(i), root(i), s);
            Trace const l(trace(m.ownerFace, m.ownerCoordinates(s)), left);
            Trace const r(trace(m.peerFace, m.orientation.apply(s)), right);
            auto const f = numerical(l.value(u[i]), r.value(u[j]), p, w);
            l.lift(weak[i], f, -1);
            r.lift(weak[j], f, 1);
            audit(m, p, f);
        });
    }

    template <class Boundary, class Source = modal::NoSource, class Audit = modal::NoAudit>
    Balance residual(Field const &u, Field &weak, double time, Boundary const &boundary,
        Source const &source = {}, Audit const &audit = {}, Flags flags = {}) const {
        if (u.size() != size() || &weak == &u || (!flags.empty() && flags.size() != size()))
            throw std::invalid_argument("Invalid mapped nodal field");
        weak.assign(size(), {});
        Balance balance;
        for (Index i = 0; i < size(); ++i) {
            bool const fv = flagged(flags, i);
            auto const box = forest::bounds(leaf(i));
            for (int k = 0; k < Cell::count; ++k) {
                auto const &v = u[i][k];
                auto const &g = cell(i).area(k);
                double const mass = cell(i).mass(k);
                balance.rate = std::max(balance.rate, rate(i, k, v, fv));
                if (!fv) {
                    std::array<State, D> flux;
                    for (int a = 0; a < D; ++a) flux[a] = law_.flux(v, a);
                    for (int d = 0; d < D; ++d) {
                        State row{};
                        for (int a = 0; a < D; ++a) modal::detail::add(row, g[d][a], flux[a]);
                        Cell::weakDerivative(weak[i], d, k, row);
                    }
                }
                if constexpr (!std::is_same_v<Source, modal::NoSource>) {
                    auto const f = source(position(root(i), box, Cell::node(k)), time, v);
                    modal::detail::add(balance.source, mass, f);
                    modal::detail::add(weak[i][k], mass, f);
                }
            }
            if (fv) {
                FV::internal(root(i), leaf(i), rule(i), [&](int l, int r, auto const &p, double w) {
                    auto const f = numerical(u[i][l], u[i][r], p, w);
                    modal::detail::add(weak[i][l], -1., f);
                    modal::detail::add(weak[i][r], 1., f);
                });
            }
        }
        for (auto const &m : faces_) mortar(m, u, weak, audit, flags);
        for (auto const &[i, face] : exterior_) {
            auto const box = forest::bounds(leaf(i));
            bool const fv = flagged(flags, i);
            FV::integrate(rule(i), -1, fv, false, [&](Tangent const &s, double w) {
                auto const p = facePoint(root(i), box, face, s);
                Trace const l(trace(face, s), fv);
                auto const inner = l.value(u[i]);
                auto const other = boundary(forest::RootFace{leaf(i).root, face}, p, time, inner);
                auto const f = numerical(inner, other, p, w);
                l.lift(weak[i], f, -1);
                modal::detail::add(balance.boundary, 1., f);
            });
        }
        return balance;
    }

    void solve(Field &weak) const {
        if (weak.size() != size()) throw std::invalid_argument("Invalid nodal moments");
        for (Index i = 0; i < size(); ++i) cell(i).solve(weak[i]);
    }

    // Local predictor only. Split the physical flux derivative from the
    // geometry, so a uniform state differentiates to zero even on a warp.
    template <class Source>
    void localRate(Index i, Modes const &u, Modes &rhs, double t, Source const &source) const {
        assert(&u != &rhs);
        rhs = {};
        for (int a = 0; a < D; ++a) {
            Modes flux;
            for (int k = 0; k < Cell::count; ++k) flux[k] = law_.flux(u[k], a);
            for (int d = 0; d < D; ++d) {
                for (int k = 0; k < Cell::count; ++k) {
                    int const row = Cell::digit(k, d), stride = Cell::stride(d);
                    int const base = k - row * stride;
                    double const scale = -cell(i).area(k)[d][a] / cell(i).mass(k);
                    for (int j = 1; j < N; ++j) {
                        double const w = scale * Cell::derivative[row][j];
                        for (int f = 0; f < fields; ++f)
                            rhs[k][f] += w * (flux[base + j * stride][f] - flux[base][f]);
                    }
                }
            }
        }
        if constexpr (!std::is_same_v<Source, modal::NoSource>) {
            auto const box = forest::bounds(leaf(i));
            for (int k = 0; k < Cell::count; ++k)
                modal::detail::add(rhs[k], 1., source(position(root(i), box, Cell::node(k)), t, u[k]));
        }
    }

private:
    std::vector<Root<D>> roots_;
    std::vector<Leaf> leaves_;
    Law law_;
    std::vector<Cell> cells_;
    std::vector<Mortar> faces_;
    std::vector<std::pair<Index, int>> exterior_;

    Rule rule(Index i) const { return modal::detail::rule<N>(root(i).kind(), leaf(i).level); }
    static bool flagged(Flags flags, Index i) { return !flags.empty() && flags[i]; }
    static bool positive(State const &v) {
        constexpr double max = std::numeric_limits<double>::max();
        double const rho = v.getDensity(), tau = v.getTau();
        return rho > 0 && rho <= max && tau > 0 && tau <= max && v.getEnergy() <= max &&
            v.energyResidual(1 / rho) > 0;
    }

    struct Trace {
        int k;
        typename Cell::Basis b;
        Trace(Point<D> const &t, bool fv)
          : k(fv ? FV::index(t) : -1) {
            if (!fv) b = Cell::basis(t);
        }
        State value(Modes const &u) const { return k < 0 ? Cell::expand(u, b) : u[k]; }
        void lift(Modes &weak, State const &f, double sign) const {
            if (k >= 0) return modal::detail::add(weak[k], sign, f);
            for (int j = 0; j < Cell::count; ++j) modal::detail::add(weak[j], sign * b[j], f);
        }
    };

    State numerical(State const &l, State const &r, FacePoint<D> const &p, double w) const {
        double const measure = p.measure();
        auto n = p.area;
        for (double &x : n) x /= measure;
        auto flux = law_.riemann(l, r, n);
        for (double &x : flux) x *= measure * w;
        return flux;
    }

    void validate(forest::Connectivity<D> const &mesh, Mortar const &m) const {
        auto const &link = mesh.link({leaf(m.owner).root, m.ownerFace});
        modal::detail::integrate<D - 1>(modal::detail::gauss<3>(), [&](Tangent const &s, double) {
            auto const a = forest::ownerPoint(m, leaf(m.owner), root(m.owner), s);
            auto const b = forest::peerPoint(m, leaf(m.peer), root(m.peer), s);
            constexpr double tol = 256 * std::numeric_limits<double>::epsilon();
            for (int d = 0; d < D; ++d) {
                double const x = a.x[d] + link.shift[d];
                if (std::abs(x - b.x[d]) > tol * std::max({1., std::abs(a.x[d]), std::abs(x)}) ||
                    std::abs(a.area[d] + b.area[d]) > tol * a.measure())
                    throw std::invalid_argument("Incompatible mapped nodal seam");
            }
        });
    }
};

}    // namespace coord::nodal
