// Phase 06 supplies family traversal and transaction semantics.
#pragma once

#include <array>
#include <cmath>
#include <cstddef>

#include "coord/nodal.hpp"

namespace coord::nodal {

template <int D, int N>
struct Transfer {
    using Cell = Element<D, N>;
    using Index = forest::Index;

    static auto integral(auto const &op, Index i, auto const &u) {
        return op.cell(i).integral(u);
    }

    static auto scale(auto const &op, Index i, auto const &u) {
        auto result = u[0];
        result.fill(0.);
        for (int k = 0; k < Cell::count; ++k)
            for (std::size_t f = 0; f < result.size(); ++f)
                result[f] += op.cell(i).mass(k) * std::abs(u[k][f]);
        return result;
    }

    static Point<D> inParent(int bits, int k) {
        auto t = Cell::node(k);
        for (int d = 0; d < D; ++d) t[d] = 0.5 * (t[d] + ((bits >> d & 1) ? 1. : -1.));
        return t;
    }

    template <class Data>
    static Data prolong(auto const &, Index, Data const &u, auto const &, Index, int bits) {
        Data child;
        for (int k = 0; k < Cell::count; ++k) child[k] = Cell::value(u, inParent(bits, k));
        return child;
    }

    // Composite Gauss projection on the reference box is exact on Q_p.
    // Its physical integral is matched with a uniform correction.
    template <class Op>
    static auto restrict(Op const &old, Index i, typename Op::Field const &u,
        Op const &next, Index j) {
        typename Op::State total{};
        typename Op::Modes parent{};
        for (int bits = 0; bits < 1 << D; ++bits) {
            modal::detail::add(total, 1., integral(old, i + bits, u[i + bits]));
            for (int k = 0; k < Cell::count; ++k) {
                auto const b = Cell::basis(inParent(bits, k));
                double w = 1. / (1 << D);
                for (int d = 0; d < D; ++d) w *= Cell::Grid::weights[Cell::digit(k, d)];
                for (int r = 0; r < Cell::count; ++r)
                    modal::detail::add(parent[r], w * b[r], u[i + bits][k]);
            }
        }
        for (int k = 0; k < Cell::count; ++k) {
            double w = 1;
            for (int d = 0; d < D; ++d) w *= Cell::Grid::weights[Cell::digit(k, d)];
            for (double &v : parent[k]) v /= w;
        }
        modal::detail::add(total, -1., integral(next, j, parent));
        for (auto &v : parent) modal::detail::add(v, 1 / next.cell(j).volume(), total);
        return parent;
    }

    static double limit(auto const &op, Index j, auto &u) { return op.limit(j, u); }
};

}    // namespace coord::nodal
