// Local disk Euler operations for replay of a validated static mortar plan.
#pragma once

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <span>
#include <type_traits>

#include "coord/modal_hydro.hpp"

namespace coord::modal {

// The caller owns the cells and all field, packet and trial storage. Geometry,
// slot bindings and selected rules are checked at setup. Callbacks must never
// throw. A false result invalidates scratch for this attempt, even if a prefix
// of a row was already emitted. The caller drains and votes before any commit.
template <int D, int N, class Law = Euler<D>>
class LocalStage {
    static_assert(D == 2 && N == 2 && Law::fields == 5);
    using Op = Operator<D, N, Law>;

public:
    using Cell = typename Op::Cell;
    using Modes = typename Op::Modes;
    using State = typename Op::State;
    using Leaf = typename Op::Leaf;
    using Mortar = typename Op::Mortar;
    using Rule = detail::Rule;
    static constexpr int fields = Law::fields;

    explicit LocalStage(Law law = {}) : law_(law) {}

    static Rule mortarRule(Chart owner, int ownerLevel, Chart peer, int peerLevel) noexcept {
        auto const a = detail::rule<N>(owner, ownerLevel);
        auto const b = detail::rule<N>(peer, peerLevel);
        return b.nodes.size() > a.nodes.size() ? b : a;
    }

    // The wire order is always the owner's GL order, including reversed seams.
    [[nodiscard]] bool peerTrace(Mortar const &m, Rule q, Modes const &peer,
        std::span<double> out) const noexcept {
        if (!fits(q, out.size())) return false;
        for (std::size_t j = 0; j < q.nodes.size(); ++j) {
            auto const u = Cell::expand(peer, peerBasis(m, {q.nodes[j]}));
            if (!admissible(u)) return false;
            store(out, j, u);
        }
        return true;
    }

    [[nodiscard]] bool solve(Mortar const &m, Rule q, Root<D> const &root, Leaf const &leaf,
        Modes const &owner, std::span<double const> in, std::span<double> out) const noexcept {
        if (!fits(q, in.size()) || out.size() != in.size()) return false;
        for (std::size_t j = 0; j < q.nodes.size(); ++j) {
            Point<1> const s{q.nodes[j]};
            auto const l = Cell::expand(owner, ownerBasis(m, s));
            auto const p = forest::ownerPoint(m, leaf, root, s);
            State flux;
            if (!numerical(l, load(in, j), p, q.weights[j], flux)) return false;
            store(out, j, flux);
        }
        return true;
    }

    [[nodiscard]] bool lift(Mortar const &m, Rule q, int exchangeSign,
        std::span<double const> in, Modes &weak) const noexcept {
        if ((exchangeSign != 1 && exchangeSign != -1) || !fits(q, in.size())) return false;
        for (std::size_t j = 0; j < q.nodes.size(); ++j) {
            Point<1> const s{q.nodes[j]};
            auto const b = exchangeSign == 1 ? ownerBasis(m, s) : peerBasis(m, s);
            auto const f = load(in, j);
            if (!finite(f)) return false;
            accumulate(weak, b, f, -exchangeSign);
        }
        return true;
    }

    // Stream local faces at their position in the same incident mortar order.
    template <class Emit = NoAudit>
    [[nodiscard]] bool local(Mortar const &m, Rule q, Root<D> const &root, Leaf const &leaf,
        Modes const &owner, Modes const &peer, Modes &ownerWeak, Modes &peerWeak,
        Emit const &emit = {}) const noexcept {
        for (std::size_t j = 0; j < q.nodes.size(); ++j) {
            Point<1> const s{q.nodes[j]};
            auto const p = forest::ownerPoint(m, leaf, root, s);
            auto const l = ownerBasis(m, s);
            auto const r = peerBasis(m, s);
            State flux;
            if (!numerical(Cell::expand(owner, l), Cell::expand(peer, r), p, q.weights[j], flux))
                return false;
            accumulate(ownerWeak, l, flux, -1.);
            accumulate(peerWeak, r, flux, 1.);
            emit(j, p, flux);
        }
        return true;
    }

    // Reset one cell. Rate includes the degree factor exactly once. Reduce
    // source nodes in serial order using the separate scale and state.
    template <class Source = NoSource, class Emit = NoAudit>
    [[nodiscard]] bool volume(Root<D> const &root, Leaf const &leaf, Modes const &modes,
        double t, Modes &weak, double &rate, Source const &source = {},
        Emit const &emit = {}) const noexcept {
        weak = {};
        rate = 0;
        bool ok = true;
        auto const box = forest::bounds(leaf);
        detail::integrate<D>(detail::rule<N>(root.kind(), leaf.level),
            [&](Point<D> const &s, double w) {
                if (!ok) return;
                auto const g = evaluate(root, box, s);
                auto const b = Cell::basis(s);
                auto const v = Cell::expand(modes, b);
                double const sample = law_.rate(v, g);
                if (!(sample >= 0 && std::isfinite(sample))) {
                    ok = false;
                    return;
                }
                rate = std::max(rate, sample);
                auto const db = Cell::derivatives(s);
                for (int a = 0; a < D; ++a) {
                    auto const flux = law_.flux(v, a);
                    for (int k = 1; k < Cell::count; ++k) {
                        double grad = 0;
                        for (int d = 0; d < D; ++d) grad += db[k][d] * g.G[d][a];
                        detail::add(weak[k], w * grad, flux);
                    }
                }
                if constexpr (!std::is_same_v<Source, NoSource>) {
                    auto const f = source(g.x, t, v);
                    emit(w * g.J, f);
                    accumulate(weak, b, f, w * g.J);
                }
            });
        rate *= 2 * N - 1;
        return ok && std::isfinite(rate);
    }

    template <class Boundary, class Emit>
    [[nodiscard]] bool exterior(Root<D> const &root, Leaf const &leaf, int face,
        Modes const &modes, double t, Modes &weak, Boundary const &boundary,
        Emit const &emit) const noexcept {
        auto const box = forest::bounds(leaf);
        auto const q = detail::rule<N>(root.kind(), leaf.level);
        for (std::size_t j = 0; j < q.nodes.size(); ++j) {
            Point<1> const s{q.nodes[j]};
            auto const p = facePoint(root, box, face, s);
            auto const b = traceBasis(face, s);
            auto const inner = Cell::expand(modes, b);
            auto const outer = boundary(forest::RootFace{leaf.root, face}, p, t, inner);
            State flux;
            if (!numerical(inner, outer, p, q.weights[j], flux)) return false;
            emit(j, p, flux);
            accumulate(weak, b, flux, -1.);
        }
        return true;
    }

    // Call cell.solve(weak) after replay. Only the stage input may alias out.
    [[nodiscard]] bool update(Cell const &cell, Modes const &base, Modes const &input,
        Modes const &rhs, int stage, double dt, Modes &out, double &theta) const noexcept {
        using RK = Rk3Stage3<double>;
        if (stage < 0 || stage >= RK::stageCount() || &out == &base || &out == &rhs)
            return false;
        double const b = stage == 0 ? 1. : stage == 1 ? 0.25 : RK::b(2);
        for (int k = 0; k < Cell::count; ++k) {
            for (int f = 0; f < fields; ++f) {
                double const u = base[k][f];
                out[k][f] = u + b * ((input[k][f] - u) + dt * rhs[k][f]);
            }
            if (!finite(out[k])) return false;
        }
        theta = law_.limit(cell, out);
        return theta >= 0 && theta <= 1;
    }

private:
    [[no_unique_address]] Law law_;
    using Basis = typename Cell::Basis;

    static bool fits(Rule q, std::size_t size) noexcept {
        return !q.nodes.empty() && q.nodes.size() == q.weights.size() &&
            size % fields == 0 && size / fields == q.nodes.size();
    }

    static State load(std::span<double const> row, std::size_t j) noexcept {
        State u;
        std::copy_n(row.data() + j * fields, fields, u.begin());
        return u;
    }

    static void store(std::span<double> row, std::size_t j, State const &u) noexcept {
        std::copy_n(u.begin(), fields, row.data() + j * fields);
    }

    static Basis traceBasis(int face, Point<1> const &s) noexcept {
        Point<D> t;
        t[face / 2] = face % 2 ? 1. : -1.;
        t[1 - face / 2] = s[0];
        return Cell::basis(t);
    }

    static Basis ownerBasis(Mortar const &m, Point<1> const &s) noexcept {
        return traceBasis(m.ownerFace, m.ownerCoordinates(s));
    }

    static Basis peerBasis(Mortar const &m, Point<1> const &s) noexcept {
        return traceBasis(m.peerFace, m.orientation.apply(s));
    }

    static void accumulate(Modes &weak, Basis const &b, State const &flux, double scale) noexcept {
        for (int k = 0; k < Cell::count; ++k) detail::add(weak[k], scale * b[k], flux);
    }

    static bool finite(State const &u) noexcept {
        for (double v : u)
            if (!std::isfinite(v)) return false;
        return true;
    }

    static bool admissible(State const &u) noexcept {
        return finite(u) && u.getDensity() > 0 && u.getTau() > 0 &&
            u.energyResidual(1 / u.getDensity()) > 0;
    }

    bool numerical(State const &l, State const &r, FacePoint<D> const &p, double w,
        State &flux) const noexcept {
        if (!admissible(l) || !admissible(r)) return false;
        double const measure = p.measure();
        auto n = p.area;
        for (double &a : n) a /= measure;
        flux = law_.riemann(l, r, n);
        for (double &v : flux) v *= w * measure;
        return finite(flux);
    }
};

}    // namespace coord::modal
