#pragma once

#include <array>

#include "amr_potential.hpp"
#include "cuda_mhd.hpp"
#include "dg/dg_transforms.hpp"

namespace astro_cuda::mhd {

// Generate columns from the host transforms so a change of polynomial
// ordering or quadrature does not require another set of device tables.
template <int D, int N>
Basis<D, N> makeBasis(auto const &evaluate) {
    using T = Basis<D, N>;
    using A = amr::PotentialBasis<D, N>;
    constexpr auto rule = Quadrature::gaussLobatto;
    using Mat = dg_detail::QuadratureMatrices<N, N + 1, rule>;
    static_assert(T::modes == kModeSize<D, N> && T::nodes == kNodeSize<D, N, rule>);
    static_assert(T::surface == kModeSize<D - 1, N>);
    static_assert(T::block == A::block && T::lower == kDerivativeSize<D, N>);
    T b{};
    for (int k = 0; k < N; ++k)
        for (int q = 0; q <= N; ++q)
            b.edge[k][q] = double(Mat::analysis[k][q]);
    // Match the normalized Lobatto contractions in dgAnalyze. The inner
    // line carries both 1/2 factors on a two-dimensional face.
    for (int m = 0; m < T::surface; ++m)
        for (int d = 0; d < D - 1; ++d) {
            int const k = dg_detail::gradedPowers<D - 1, N>[m][d];
            double const scale = D == 2 ? 1. : (d ? .5 : 2.);
            for (int q = 0; q <= N; ++q)
                b.project[m][d][q] = scale * b.edge[k][q];
        }
    for (int m = 0; m < T::modes; ++m) {
        std::array<double, T::modes> column{};
        column[m] = 1;
        auto const values = dgSynthesize<double, D, N, rule>(column);
        for (int q = 0; q < T::nodes; ++q)
            b.synthesis[m][q] = values[q];
    }
    for (int i = 0; i < D; ++i) {
        for (int side = 0; side < 2; ++side) {
            auto const face = dg::toFace(i, 2 * side - 1);
            for (int j = 0; j < T::surface; ++j) {
                std::array<double, T::surface> column{};
                column[j] = 1;
                auto const modes = dgLift<double, D, N>(face, column);
                for (int m = 0; m < T::modes; ++m)
                    if (modes[m] != 0) {
                        b.trace[i][m] = j;
                        b.lift[i][side][m] = modes[m];
                    }
            }
        }
        for (int q = 0; q < T::nodes; ++q) {
            std::array<double, T::nodes> column{};
            column[q] = 1;
            auto const derivative = dgAnalyzeDerivative<double, D, N, rule>(i, column);
            for (int m = 0; m < T::lower; ++m) {
                b.target[i][m] = DgModeTable<double, D, N>::pairs[i][m].high;
                b.derivative[i][m][q] = derivative[m];
            }
        }
        for (int j = i + 1; j < D; ++j) {
            int const pair = i + j - 1;
            for (int m = 0; m < A::block; ++m) {
                typename A::Potential unit{};
                unit[pair * A::block + m] = 1;
                auto const field = A::curl(unit, {}, 1.);
                for (int s = 0; s < 2; ++s) {
                    auto const y = evaluate(field[s ? j : i], -1);
                    for (int q = 0; q < T::nodes; ++q)
                        b.curl[pair][s][m][q] = y[q];
                }
            }
            // The interior moments use the volume rule. An exterior
            // edge subtracts the physical flux before the face lifts.
            for (int q = 0; q < T::nodes; ++q) {
                std::array<double, T::nodes> column{};
                column[q] = 1;
                auto const v = dgAnalyze<double, D, N, rule, Degree::tensor>(column);
                auto const stride = [](int n, int d) { return ipow(n, D - 1 - d); };
                for (int a = 0; a <= N; ++a)
                    for (int h = 0; h <= N; ++h)
                        for (int k = 0; k < A::depth; ++k) {
                            int const m = A::index(i, j, a, h, k) - pair * A::block;
                            double &w = b.electric[pair][m][q];
                            if (a > 0 && a < N && h > 0 && h < N) {
                                int const index = (a - 1) * stride(N, i) + (h - 1) * stride(N, j);
                                w = v[index + (D == 3 ? k * stride(N, 3 - i - j) : 0)];
                            } else if ((a == 0 || a == N) && (h == 0 || h == N)) {
                                int const start = a * stride(N + 1, i) + h * stride(N + 1, j);
                                if constexpr (D == 2)
                                    w = -(q == start);
                                else
                                    for (int l = 0; l <= N; ++l)
                                        if (q == start + l * stride(N + 1, 3 - i - j))
                                            w = -double(Mat::analysis[k][l]);
                            }
                        }
            }
        }
    }
    return b;
}

}    // namespace astro_cuda::mhd
