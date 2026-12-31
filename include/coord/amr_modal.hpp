// Adapter for the weighted total-degree elements of coord/modal_hydro.hpp.
#pragma once

#include <array>
#include <cmath>
#include <cstddef>

#include "coord/amr.hpp"
#include "coord/modal_hydro.hpp"

namespace coord::adaptivity {

template <int D, int N, class Law = modal::Euler<D>>
struct ModalTransfer {
    using Op = modal::Operator<D, N, Law>;
    using Cell = typename Op::Cell;
    using State = typename Op::State;
    using Data = typename Op::Modes;

    Law law;

    State integral(Op const &op, Index i, Data const &u) const {
        return op.cell(i).integral(u);
    }

    State scale(Op const &op, Index i, Data const &u) const {
        State bound{};
        for (auto const &mode : u)
            for (std::size_t f = 0; f < bound.size(); ++f) bound[f] += std::abs(mode[f]);
        for (double &x : bound) x *= op.cell(i).volume();
        return bound;
    }

    // On a nested logical box the parent polynomial is in the child space.
    // Its exact J-weighted projection is the substitution t=(s+sign)/2.
    // P1(t)=(P1(s)+sign)/2, P2(t)=(P2(s)+3 sign P1(s))/4.
    Data prolong(Op const &, Index, Data const &u, Op const &, Index, int bits) const {
        Data v = u;
        if constexpr (N > 1) {
            constexpr auto &pairs = DgModeTable<double, D, N, Degree::total>::pairs;
            for (int d = 0; d < D; ++d) {
                double const sign = (bits >> d) & 1 ? 1. : -1.;
                // Increasing total degree consumes each unscaled high mode once.
                for (std::size_t j = 0; j < pairs[d].size(); ++j) {
                    auto &high = v[pairs[d][j].high];
                    bool const quadratic = dg_detail::gradedPowers<D, N>[j][d] == 1;
                    modal::detail::add(v[j], sign * (quadratic ? 0.75 : 0.5), high);
                    for (double &x : high) x *= quadratic ? 0.25 : 0.5;
                }
            }
        }
        return v;
    }

    // Form parent test moments over disjoint children. Integrating a residual
    // about a common constant preserves free streams even on curved charts.
    Data restrict(Op const &oldOp, Index first, typename Op::Field const &u,
        Op const &next, Index j) const {
        auto const &anchor = u[first][0];
        Data rhs{};
        for (Index bits = 0; bits < 1 << D; ++bits) {
            Index const i = first + bits;
            auto const &cell = oldOp.cell(i);
            auto mean = cell.mean(u[i]);
            modal::detail::add(mean, -1., anchor);
            modal::detail::add(rhs[0], cell.volume(), mean);
            if constexpr (N > 1) {
                auto const &root = oldOp.root(i);
                auto const &leaf = oldOp.leaf(i);
                auto const box = forest::bounds(leaf);
                auto const q = modal::detail::rule<N>(root.kind(), leaf.level);
                modal::detail::integrate<D>(q, [&](Point<D> const &s, double w) {
                    Point<D> t;
                    for (int d = 0; d < D; ++d)
                        t[d] = 0.5 * (s[d] + ((bits >> d) & 1 ? 1. : -1.));
                    auto const basis = Cell::basis(t);
                    auto v = Cell::value(u[i], s);
                    modal::detail::add(v, -1., anchor);
                    double const dv = w * evaluate(root, box, s).J;
                    for (int k = 1; k < Cell::count; ++k)
                        modal::detail::add(rhs[k], dv * basis[k], v);
                });
            }
        }
        next.cell(j).solve(rhs);
        modal::detail::add(rhs[0], 1., anchor);
        return rhs;
    }

    double limit(Op const &op, Index i, Data &u) const { return law.limit(op.cell(i), u); }
};

}    // namespace coord::adaptivity
