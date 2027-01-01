// Quadrature control volumes with physical, integrated face vectors.
#pragma once

#include <array>
#include <cstddef>

#include "coord/nodal.hpp"
#include "../nodal_hydro.hpp"

namespace coord::nodal::detail {

template <int D, int N>
struct Subcells {
    using Cell = Element<D, N>;
    using Rule = modal::detail::Rule;
    using Tangent = Point<D - 1>;
    // Reference widths are Gauss weights. Enforce exact reflection symmetry
    // so neighboring signed permutations cut the same control surfaces.
    static constexpr auto cuts = [] {
        std::array<double, N + 1> x{};
        x[0] = -1;
        x[N] = 1;
        for (int i = 1; 2 * i < N; ++i) {
            x[i] = x[i - 1] + Cell::Grid::weights[i - 1];
            x[N - i] = -x[i];
        }
        return x;
    }();

    static int index(Point<D> const &t) {
        int k = 0;
        for (double x : t) {
            int i = 0;
            while (i + 1 < N && x > cuts[i + 1]) ++i;
            k = k * N + i;
        }
        return k;
    }

    // Split in canonical tile coordinates at the union of active FV cuts.
    // The fine participant spans the entire tile, even when axes flip.
    static void integrate(Rule q, int tile, bool owner, bool peer, auto const &visit) {
        if (!owner && !peer) return modal::detail::integrate<D - 1>(q, visit);
        Tangent s;
        auto const loop = [&]<int I>(auto const &self, double w) -> void {
            if constexpr (I == D - 1) {
                visit(s, w);
            } else {
                // Both cut lists are ordered. Merge them as we integrate each interval.
                double left = -1;
                auto const interval = [&](double right) {
                    double const half = 0.5 * (right - left);
                    if (half == 0) return;
                    for (std::size_t k = 0; k < q.nodes.size(); ++k) {
                        s[I] = left + half * (1 + q.nodes[k]);
                        self.template operator()<I + 1>(self, w * half * q.weights[k]);
                    }
                    left = right;
                };
                int fine = peer || tile < 0 ? 1 : N;
                if (owner && tile >= 0) {
                    for (int j = 1; j < N; ++j) {
                        double const x = 2 * cuts[j] - ((tile >> I & 1) ? 1. : -1.);
                        if (x <= -1 || x >= 1) continue;
                        while (fine < N && cuts[fine] < x) interval(cuts[fine++]);
                        interval(x);
                    }
                }
                while (fine <= N) interval(cuts[fine++]);
            }
        };
        loop.template operator()<0>(loop, 1.);
    }

    static void internal(Root<D> const &root, forest::Leaf<D> const &leaf, Rule q,
        auto const &visit) {
        auto const box = forest::bounds(leaf);
        ::nodal::detail::FluxCorrection<D, N>::forEachLine([&](int d, int start, int stride) {
            Tangent lower, half;
            double scale = 1;
            for (int a = 0, j = 0; a < D; ++a) {
                if (a == d) continue;
                int const k = Cell::digit(start, a);
                lower[j] = cuts[k];
                half[j] = 0.5 * Cell::Grid::weights[k];
                scale *= half[j++];
            }
            for (int l = 1; l < N; ++l) {
                int const right = start + l * stride;
                modal::detail::integrate<D - 1>(q, [&](Tangent const &s, double w) {
                    Point<D> t;
                    for (int a = 0, j = 0; a < D; ++a) {
                        if (a == d) t[a] = cuts[l];
                        else {
                            t[a] = lower[j] + half[j] * (1 + s[j]);
                            ++j;
                        }
                    }
                    auto const g = evaluate(root, box, t);
                    visit(right - stride, right, FacePoint<D>{g.x, g.G[d]}, w * scale);
                });
            }
        });
    }
};

}    // namespace coord::nodal::detail
