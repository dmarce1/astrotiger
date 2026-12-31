// Physical total-degree Legendre elements on a static forest.
#pragma once

#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstddef>
#include <span>
#include <stdexcept>
#include <type_traits>

#include "coord/forest_geometry.hpp"
#include "dg/dg_tables.hpp"

namespace coord::modal {

namespace detail {

    struct Rule {
        std::span<double const> nodes, weights;
    };

    template <int Q>
    constexpr Rule gauss() {
        using G = dg_detail::Rule<Q, Quadrature::gaussLegendre>;
        static constexpr auto x = dg_detail::narrow<double>(G::nodes);
        static constexpr auto w = dg_detail::narrow<double>(G::weights);
        return {x, w};
    }

    // Integrate the analytic metrics (including non-polynomial wedge factors).
    // Use the same rule for volume and faces, and the larger rule on a seam.
    template <int N>
    Rule rule(Chart chart, int level) {
        if (chart == Chart::affine || chart == Chart::stretch) return gauss<N + 1>();
        static constexpr Rule rules[]{gauss<24>(), gauss<15>(), gauss<11>(), gauss<9>(),
            gauss<7>(), gauss<6>(), gauss<5>()};
        return rules[std::min(level, 6)];
    }

    // A single instantiation for all orders of overintegration.
    template <int D>
    void integrate(Rule rule, auto const &visit) {
        Point<D> t;
        auto const loop = [&]<int I>(auto const &self, double w) -> void {
            if constexpr (I < 0) {
                visit(t, w);
            } else {
                for (std::size_t k = 0; k < rule.nodes.size(); ++k) {
                    t[I] = rule.nodes[k];
                    self.template operator()<I - 1>(self, w * rule.weights[k]);
                }
            }
        };
        loop.template operator()<D - 1>(loop, 1.);
    }

    template <class State>
    void add(State &v, double a, State const &u) {
        for (std::size_t f = 0; f < v.size(); ++f) v[f] += a * u[f];
    }

}    // namespace detail

template <int D, int N>
class Element {
    static_assert(1 <= D && D <= 3 && 1 <= N && N <= 3);

public:
    static constexpr int count = kModeSize<D, N>;
    template <class State>
    using Modes = std::array<State, count>;
    using Basis = Modes<double>;

    static Basis basis(Point<D> const &t) {
        Basis b;
        for (int i = 0; i < count; ++i) {
            b[i] = 1;
            for (int d = 0; d < D; ++d) b[i] *= polynomial(power(i, d), t[d]);
        }
        return b;
    }

    static Modes<Point<D>> derivatives(Point<D> const &t) {
        Modes<Point<D>> db{};
        for (int i = 1; i < count; ++i) {
            for (int d = 0; d < D; ++d) {
                int const p = power(i, d);
                if (!p) continue;
                double a = p == 1 ? 1 : 3 * t[d];
                for (int j = 0; j < D; ++j)
                    if (j != d) a *= polynomial(power(i, j), t[j]);
                db[i][d] = a;
            }
        }
        return db;
    }

    template <class State>
    static State expand(Modes<State> const &u, Basis const &b) {
        State v = u[0];
        for (int i = 1; i < count; ++i) detail::add(v, b[i], u[i]);
        return v;
    }

    template <class State>
    static State value(Modes<State> const &u, Point<D> const &t) {
        return expand(u, basis(t));
    }

    Element(Root<D> const &root, forest::Leaf<D> const &leaf)
      : affine_(root.kind() == Chart::affine) {
        if (leaf.root != root.id() || leaf.level < 0 || leaf.level > forest::maxLevel)
            throw std::invalid_argument("Inconsistent mapped element");
        auto const box = forest::bounds(leaf);
        if (affine_) {
            entry(0, 0) = (1 << D) * evaluate(root, box, {}).J;
            for (int i = 1; i < count; ++i) {
                double norm = volume();
                for (int d = 0; d < D; ++d) norm /= 2 * power(i, d) + 1;
                entry(i, i) = norm;
            }
            return;
        }
        // Assemble once, using extra precision in the long tensor reductions.
        std::array<long double, packedSize> mass{};
        detail::integrate<D>(detail::rule<N>(root.kind(), leaf.level),
            [&](Point<D> const &t, double w) {
                auto const b = basis(t);
                double const dv = w * evaluate(root, box, t).J;
                for (int i = 0; i < count; ++i)
                    for (int j = 0; j <= i; ++j) mass[index(i, j)] += dv * b[i] * b[j];
            });
        // Unpivoted LDL^T for the SPD Gram matrix. L[i,0] is also the
        // normalized first mass row, so no separate mean vector is needed.
        for (int i = 0; i < count; ++i) {
            for (int j = 0; j <= i; ++j) {
                long double v = mass[index(i, j)];
                for (int k = 0; k < j; ++k) v -= entry(i, k) * entry(j, k) * entry(k, k);
                if (j == i && !(v > 0)) throw std::domain_error("Singular modal mass");
                entry(i, j) = static_cast<double>(j == i ? v : v / entry(j, j));
            }
        }
    }

    double volume() const { return entry(0, 0); }

    template <class State>
    State mean(Modes<State> const &u) const {
        State v = u[0];
        if (!affine_)
            for (int i = 1; i < count; ++i) detail::add(v, entry(i, 0), u[i]);
        return v;
    }

    template <class State>
    State integral(Modes<State> const &u) const {
        auto result = mean(u);
        for (double &f : result) f *= volume();
        return result;
    }

    template <class State>
    static void scale(Modes<State> &u, State const &anchor, double theta) {
        assert(theta >= 0 && theta <= 1);
        for (auto &row : u)
            for (double &f : row) f *= theta;
        detail::add(u[0], 1 - theta, anchor);
    }

    // Convert physical moments (including J) to ordinary Legendre coefficients.
    template <class State>
    void solve(Modes<State> &v) const {
        if (!affine_)
            for (int i = 1; i < count; ++i)
                for (int j = 0; j < i; ++j) detail::add(v[i], -entry(i, j), v[j]);
        for (int i = count - 1; i >= 0; --i) {
            double const a = 1 / entry(i, i);
            for (double &f : v[i]) f *= a;
            if (!affine_)
                for (int j = i + 1; j < count; ++j) detail::add(v[i], -entry(j, i), v[j]);
        }
    }

    auto project(Root<D> const &root, forest::Leaf<D> const &leaf, auto const &sample) const {
        using State = std::remove_cvref_t<decltype(sample(Point<D>{}))>;
        Modes<State> v{};
        auto const box = forest::bounds(leaf);
        detail::integrate<D>(detail::rule<N>(root.kind(), leaf.level),
            [&](Point<D> const &t, double w) {
                auto const g = evaluate(root, box, t);
                auto const b = basis(t);
                auto const u = sample(g.x);
                for (int i = 0; i < count; ++i) detail::add(v[i], w * g.J * b[i], u);
            });
        solve(v);
        return v;
    }

private:
    static constexpr int packedSize = count * (count + 1) / 2;
    std::array<double, packedSize> factor_{};
    bool affine_;

    static constexpr int index(int i, int j) { return i * (i + 1) / 2 + j; }
    double &entry(int i, int j) { return factor_[index(i, j)]; }
    double entry(int i, int j) const { return factor_[index(i, j)]; }
    static constexpr int power(int i, int d) { return dg_detail::gradedPowers<D, N>[i][d]; }
    static double polynomial(int p, double x) {
        return p == 0 ? 1 : p == 1 ? x : 0.5 * (3 * x * x - 1);
    }
};

}    // namespace coord::modal
