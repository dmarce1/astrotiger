// Tensor Gauss elements. Physical mass and cofactor moments share the test basis.
#pragma once

#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <stdexcept>
#include <type_traits>

#include "coord/modal.hpp"
#include "dg/dg_nodal.hpp"

namespace coord::nodal {

template <int D, int N>
class Element {
    static_assert(1 <= D && D <= 3 && 2 <= N && N <= 4);

public:
    using Grid = DgNodal<double, D, N>;
    static constexpr int count = kSquareSize<D, N>;
    template <class State>
    using Modes = std::array<State, count>;
    using Basis = Modes<double>;
    using Line = std::array<double, N>;

    static constexpr int stride(int d) { return ipow(N, D - 1 - d); }
    static constexpr int digit(int k, int d) { return k / stride(d) % N; }

    static Point<D> node(int k) {
        Point<D> t;
        for (int d = 0; d < D; ++d) t[d] = Grid::nodes[digit(k, d)];
        return t;
    }

    static Line cardinal(double x) {
        static constexpr auto inverse = [] {
            Line v{};
            for (int i = 0; i < N; ++i) {
                v[i] = 1;
                for (int j = 0; j < N; ++j)
                    if (j != i) v[i] /= Grid::nodes[i] - Grid::nodes[j];
            }
            return v;
        }();
        Line v = inverse;
        for (int i = 0; i < N; ++i)
            for (int j = 0; j < N; ++j)
                if (j != i) v[i] *= x - Grid::nodes[j];
        return v;
    }

    static Basis basis(Point<D> const &t) {
        Basis b;
        b[0] = 1;
        int width = 1;
        for (double x : t) {
            auto const a = cardinal(x);
            for (int i = width - 1; i >= 0; --i)
                for (int j = N - 1; j >= 0; --j) b[N * i + j] = b[i] * a[j];
            width *= N;
        }
        return b;
    }

    template <class State>
    static State expand(Modes<State> const &u, Basis const &b) {
        State result{};
        for (int k = 0; k < count; ++k) modal::detail::add(result, b[k], u[k]);
        return result;
    }

    template <class State>
    static State value(Modes<State> const &u, Point<D> const &t) {
        return expand(u, basis(t));
    }

    static auto project(Root<D> const &root, forest::Leaf<D> const &leaf, auto const &sample) {
        Modes<std::remove_cvref_t<decltype(sample(Point<D>{}))>> u;
        auto const box = forest::bounds(leaf);
        for (int k = 0; k < count; ++k) u[k] = sample(position(root, box, node(k)));
        return u;
    }

    Element(Root<D> const &root, forest::Leaf<D> const &leaf) {
        if (leaf.root != root.id() || leaf.level < 0 || leaf.level > forest::maxLevel)
            throw std::invalid_argument("Inconsistent mapped nodal element");
        auto const box = forest::bounds(leaf);
        if (root.kind() == Chart::affine) {
            auto const g = evaluate(root, box, {});
            for (int k = 0; k < count; ++k) {
                double w = 1;
                for (int d = 0; d < D; ++d) w *= Grid::weights[digit(k, d)];
                mass_[k] = w * g.J;
                for (int d = 0; d < D; ++d)
                    for (int a = 0; a < D; ++a) area_[k][d][a] = w * g.G[d][a];
            }
            volume_ = (1 << D) * g.J;
            return;
        }
        // Sum-factor the projection. Each recursive return contracts one axis,
        // leaving only a lower-dimensional slab live at each level.
        auto const rule = modal::detail::rule<N>(root.kind(), leaf.level);
        Point<D> t;
        using Moment = std::array<double, D * D + 1>;
        auto const integrate = [&]<int I>(auto const &self, Moment *out) -> void {
            if constexpr (I == D) {
                auto const g = evaluate(root, box, t);
                for (int d = 0; d < D; ++d)
                    for (int a = 0; a < D; ++a) (*out)[d * D + a] = g.G[d][a];
                out->back() = g.J;
            } else {
                constexpr int size = stride(I);
                std::fill_n(out, N * size, Moment{});
                for (std::size_t q = 0; q < rule.nodes.size(); ++q) {
                    t[I] = rule.nodes[q];
                    auto const b = cardinal(t[I]);
                    std::array<Moment, size> slab;
                    self.template operator()<I + 1>(self, slab.data());
                    for (int j = 0; j < N; ++j)
                        for (int k = 0; k < size; ++k)
                            modal::detail::add(out[j * size + k], rule.weights[q] * b[j], slab[k]);
                }
            }
        };
        Modes<Moment> m;
        integrate.template operator()<0>(integrate, m.data());
        volume_ = 0;
        for (int k = 0; k < count; ++k) {
            mass_[k] = m[k].back();
            if (!(mass_[k] > 0)) throw std::domain_error("Refine nonpositive nodal mass");
            volume_ += mass_[k];
            for (int d = 0; d < D; ++d)
                for (int a = 0; a < D; ++a) area_[k][d][a] = m[k][d * D + a];
        }
    }

    double volume() const { return volume_; }
    double mass(int k) const { return mass_[k]; }
    Matrix<D> const &area(int k) const { return area_[k]; }

    template <class State>
    State integral(Modes<State> const &u) const {
        return expand(u, mass_);
    }

    template <class State>
    State mean(Modes<State> const &u) const {
        State m = integral(u);
        for (double &x : m) x /= volume_;
        return m;
    }

    template <class State>
    static void scale(Modes<State> &u, State const &anchor, double theta) {
        assert(theta >= 0 && theta <= 1);
        for (auto &v : u)
            for (std::size_t f = 0; f < v.size(); ++f)
                v[f] = anchor[f] + theta * (v[f] - anchor[f]);
    }

    template <class State>
    void solve(Modes<State> &weak) const {
        for (int k = 0; k < count; ++k) {
            double const inv = 1 / mass_[k];
            for (double &x : weak[k]) x *= inv;
        }
    }

    // D^T times integrated contravariant flux. For a constant Cartesian
    // vector each row is exactly the corresponding test-gradient moment
    // (up to the high-rule integration error), since dL belongs to Q_p.
    template <class State>
    static void weakDerivative(Modes<State> &weak, int d, int k, State const &flux) {
        int const row = digit(k, d);
        for (int j = 0; j < N; ++j)
            modal::detail::add(weak[k + (j - row) * stride(d)], derivative[row][j], flux);
    }

    using Matrices = dg_detail::NodalMatrices<N, Quadrature::gaussLegendre>;
    static constexpr auto derivative = dg_detail::coefficients<double, Matrices::strong>;

private:
    Basis mass_;
    Modes<Matrix<D>> area_;
    double volume_;
};

}    // namespace coord::nodal
