// Nonconforming faces in a fine-first CUDA batch. Each fine subface is
// solved once. A linked list per incident cell orders its modal lifts.
#pragma once

#ifndef __CUDACC__
#include <array>

#include "amr_transfer.hpp"
#include "dg/dg_transforms.hpp"
#endif

namespace astro_cuda::hydro {

struct Mortar {
    int fine, coarse;
    int nextFine, nextCoarse;
    unsigned char axis, half, coarseSide;
};

struct MortarRow {
    int cell, first;
};

// Active cells start a step, finishing cells reach their endpoint. Both
// sets are prefixes, but a waiting parent can finish on a fine-only tick.
struct Window {
    int active, finishing, faces, start, rows;
    // Compact remote strips follow all owned cells, including waiting parents.
    int owned = 0, imports = 0;
};

template <int D>
struct MortarBasis {
    static constexpr int surface = D == 2 ? 3 : 6;
    static constexpr int nodes = D == 2 ? 4 : 16;
    static constexpr int children = 1 << (D - 1);
    double child[children][surface][nodes];
    double restrictToParent[children][surface][surface];
    double time[2][3][4];
    double bernstein[3][3];
};

#ifndef __CUDACC__
// Compose prolongation and evaluation once, using the CPU solver's
// tangential bit order. Restriction includes the subface Jacobian.
template <int D>
MortarBasis<D> const &mortarBasis() {
    using B = MortarBasis<D>;
    static B const result = [] {
        B b{};
        for (int m = 0; m < B::surface; ++m) {
            std::array<double, B::surface> unit{};
            unit[m] = 1;
            for (int c = 0; c < B::children; ++c) {
                auto const values = dgSynthesize<double, D - 1, 3, Quadrature::gaussLobatto>(
                    amr::prolong<D - 1, 3>(unit, c));
                auto const parent = amr::restrictChild<D - 1, 3>(unit, c);
                for (int q = 0; q < B::nodes; ++q)
                    b.child[c][m][q] = values[q];
                for (int j = 0; j < B::surface; ++j)
                    b.restrictToParent[c][j][m] = parent[j];
            }
        }
        for (int m = 0; m < 3; ++m) {
            std::array<double, 3> unit{};
            unit[m] = 1;
            for (int c = 0; c < 2; ++c) {
                auto const values = dgSynthesize<double, 1, 3, Quadrature::gaussLobatto>(
                    amr::prolong<1, 3>(unit, c));
                for (int q = 0; q < 4; ++q)
                    b.time[c][m][q] = values[q];
            }
            auto const controls = dgLegendre2Bernstein<double, 1, 3>(unit);
            for (int j = 0; j < 3; ++j)
                b.bernstein[j][m] = controls[j];
        }
        return b;
    }();
    return result;
}
#endif

}    // namespace astro_cuda::hydro
