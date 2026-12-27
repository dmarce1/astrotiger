// Shared CPU geometric multigrid. Each operator owns its level storage,
// relaxation, ghost fill and scaling of restricted defects.
#pragma once

#include <algorithm>
#include <cstddef>
#if __has_include(<experimental/simd>)
#include <experimental/simd>
#endif

#include "gravity_simd.hpp"
#include "stellar_profile.hpp"

namespace multigrid {

enum class Layout { canonical, packedInput, packedOutput };

// Cell-centered trilinear prolongation. The coarse ghosts include edges
// and corners. A null scratch pointer selects scalar interpolation.
template <typename Level>
void addCorrection(Level& fine, Level const& coarse) {
    using gravity::detail::load;
    using gravity::detail::store;
    auto& phi = fine.phi;
    int const n = fine.n;
#if __has_include(<experimental/simd>)
    using Row = std::experimental::native_simd<double>;
    constexpr int nativeWidth = Row::size();
    using HalfRow = std::experimental::resize_simd_t<(nativeWidth + 1) / 2, Row>;
    double * const rowScratch = fine.rowScratch;
#endif
    auto const& v = coarse.phi;
    auto const sx = coarse.stride[0], sy = coarse.stride[1];
    for (int i = 0; i < n; ++i) {
        for (int j = 0; j < n; ++j) {
            auto const p = fine.index(i + 1, j + 1, 1);
            auto const a = coarse.index(i / 2 + 1, j / 2 + 1, 1);
            auto const b = (i & 1) ? a + sx : a - sx;
            auto const c = (j & 1) ? a + sy : a - sy;
            auto const d = (j & 1) ? b + sy : b - sy;
            auto const xy = [&]<typename V = double>(int z) {
                auto const read = [&](std::size_t row) {
                    return load<V>(v.data() + row + z);
                };
                return (9 * read(a) + 3 * (read(b) + read(c)) + read(d)) * (1.0 / 64);
            };
#if __has_include(<experimental/simd>)
            if (rowScratch && n % nativeWidth == 0) {
                // One interpolated coarse row feeds the even/odd fine pairs.
                rowScratch[0] = xy(-1);
                rowScratch[coarse.n + 1] = xy(coarse.n);
                for (int z = 0; z < coarse.n; z += HalfRow::size())
                    store(rowScratch + z + 1, xy.template operator()<HalfRow>(z));
                for (int k = 0; k < n; k += nativeWidth) {
                    auto const * const r = rowScratch + k / 2;
                    Row const middle([&](auto l) { return r[l / 2 + 1]; });
                    Row const side([&](auto l) { return r[l / 2 + 2 * (l % 2)]; });
                    double * const dest = phi.data() + p + k;
                    store(dest, load<Row>(dest) + (3 * middle + side));
                }
                continue;
            }
#endif
            double left = xy(-1), middle = xy(0);
            for (int k = 0; k < n; k += 2) {
                double const right = xy(k / 2 + 1);
                phi[p + k] += 3 * middle + left;
                phi[p + k + 1] += 3 * middle + right;
                left = middle;
                middle = right;
            }
        }
    }
    fine.updateGhosts();
}

template <int order, bool symmetric = false, typename Level>
void cycle(Level* level, bool first = true, bool last = true) {
    if (level->n == 2) {
        if constexpr (symmetric) {
            level->template smooth<order>(8);
            level->template smooth<order, true>(8);
        } else {
            level->template smooth<order>(16);
        }
        return;
    }
    // Consecutive fixed cycles have no intervening residual check.
    // Keep the fine rows packed from post-smoothing to the next pre-sweep.
    // Transfers and the final residual always see canonical k order.
    level->template smooth<order>(2, first ? Layout::canonical : Layout::packedInput);
    auto& coarse = level[1];
    if constexpr (symmetric) {
        STELLAR_REGION(restrict_adjoint, level->n);
        level->template restrictAdjoint<order>(coarse);
    } else {
        level->template residual<order>(&coarse);
    }
    std::fill(coarse.phi.begin(), coarse.phi.end(), 0);
    // A second-order coarse operator only preconditions the fine solve.
    cycle<2, symmetric>(&coarse);
    STELLAR_REGION(prolong, level->n);
    addCorrection(*level, coarse);
    level->template smooth<order, symmetric>(2, last ? Layout::canonical : Layout::packedOutput);
}

}    // namespace multigrid
