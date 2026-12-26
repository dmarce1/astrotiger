#pragma once

#include <array>
#include <stdexcept>
#include <vector>

#ifndef __CUDACC__
#include "amr_transfer.hpp"
#include "dg/dg_transforms.hpp"
#endif
#include "cuda_mhd.hpp"

namespace astro_cuda::mhd {

// A seam is solved once, including each quadrant of a hanging face.
// The first mixed entries also need a coarse trace check at subface nodes.
struct Seam {
    int left, right;
    int axis, half;
    bool coarseLeft;
};

struct SeamRow {
    int cell, first, end;
};

template <int D, int N>
struct FaceOperators {
    using T = Basis<D, N>;
    static constexpr int parts = 1 << (D - 1);
    double interpolate[parts][T::plane][T::plane];
    double restrictMode[parts][T::surface][T::surface];
    double edge[2][N][N + 1];
};

template <int D, int N>
struct FacePlan {
    std::vector<Seam> faces;
    std::vector<SeamRow> rows;
    std::vector<int> links;
    int mixed = 0;
    bool ct;
    FaceOperators<D, N> operators;
};

#ifndef __CUDACC__
namespace mortar_detail {
    template <int D, int N>
    void makeOperators(FaceOperators<D, N> &op) {
        using T = Basis<D, N>;
        constexpr int Q = N + 1;
        using Rule = dg_detail::Rule<Q, Quadrature::gaussLobatto>;
        // The fluid traces have degree N-1. A curl trace can also contain
        // degree N, so interpolate the full Lobatto polynomial on each axis.
        long double child[2][Q][Q];
        for (int part = 0; part < 2; ++part) {
            for (int q = 0; q < Q; ++q) {
                long double const y = (Rule::nodes[q] + 2 * part - 1) / 2;
                for (int k = 0; k < Q; ++k) {
                    long double value = 1;
                    for (int j = 0; j < Q; ++j)
                        if (k != j)
                            value *= (y - Rule::nodes[j]) / (Rule::nodes[k] - Rule::nodes[j]);
                    child[part][q][k] = value;
                }
                for (int k = 0; k < N; ++k)
                    op.edge[part][k][q] = double((k + .5L) * Rule::weights[q] *
                        dg_detail::legendre(k, y) / 2);
            }
        }
        for (int half = 0; half < op.parts; ++half) {
            for (int q = 0; q < T::plane; ++q)
                for (int k = 0; k < T::plane; ++k) {
                    if constexpr (D == 2)
                        op.interpolate[half][q][k] = double(child[half][q][k]);
                    else
                        op.interpolate[half][q][k] = double(child[half & 1][q / Q][k / Q] *
                            child[half >> 1][q % Q][k % Q]);
                }
            // Generate the mass adjoint from the CPU mortar transfer.
            // It already includes the subface area fraction.
            for (int k = 0; k < T::surface; ++k) {
                std::array<double, T::surface> column{};
                column[k] = 1;
                auto const parent = amr::restrictChild<D - 1, N>(column, half);
                for (int m = 0; m < T::surface; ++m)
                    op.restrictMode[half][m][k] = parent[m];
            }
        }
    }
}    // namespace mortar_detail

template <int D, int N>
FacePlan<D, N> makeFacePlan(auto const &layout, auto const &interfaces,
    auto const &packed, bool ct) {
    FacePlan<D, N> plan{};
    plan.ct = ct;
    // The resident batch stores complete patches in level order, which may
    // differ from the layout order used by the CPU exchange plan.
    std::vector<int> base(layout.size(), -1);
    for (int i = 0; i < int(packed.size()); ++i) {
        auto const cell = packed[i];
        if (!cell.index)
            base[cell.patch] = i;
        if (base[cell.patch] < 0 || base[cell.patch] + cell.index != i)
            throw std::logic_error("MHD seam plan requires contiguous patches");
    }
    auto const index = [&](auto const &cell) {
        int const i = base[cell.patch] + cell.index;
        if (i < 0 || i >= int(packed.size()) || packed[i].patch != cell.patch)
            throw std::logic_error("Missing MHD seam cell");
        return i;
    };
    std::vector<int> offsets(packed.size() + 1);
    for (auto const &face : interfaces) {
        ++offsets[index(face.left) + 1];
        ++offsets[index(face.right) + 1];
        plan.mixed += face.half >= 0;
    }
    for (int c = 0; c < int(packed.size()); ++c) {
        offsets[c + 1] += offsets[c];
        if (offsets[c + 1] != offsets[c])
            plan.rows.push_back({c, offsets[c], offsets[c + 1]});
    }
    plan.faces.resize(interfaces.size());
    plan.links.resize(2 * interfaces.size());
    int split = 0, whole = plan.mixed;
    for (auto const &face : interfaces) {
        int const i = face.half < 0 ? whole++ : split++;
        int const l = index(face.left), r = index(face.right);
        plan.faces[i] = {l, r, face.axis, face.half,
            layout[face.left.patch].level < layout[face.right.patch].level};
        // Keep each cell's additions in exchange-plan order. Low bit one
        // selects the high face of the cell to the left of the Riemann solve.
        plan.links[offsets[l]++] = 2 * i + 1;
        plan.links[offsets[r]++] = 2 * i;
    }
    if (plan.mixed)
        mortar_detail::makeOperators(plan.operators);
    return plan;
}
#endif

}    // namespace astro_cuda::mhd
