// Included in the FLD CUDA translation unit after the graph kernels.
#pragma once

#include <cmath>
#include <cstddef>

#include <cuda_runtime.h>

#include "fld_gpu_kernels.cuh"
#include "fld_material.hpp"

namespace fld::gpu {

// The CSR entries group interior and mortar faces by owned cell. The second
// endpoint of a remote face is always the ghost, so axis >= 3 reverses it.
// Read both faces in their physical order on both owners. No atomic scatter.
__global__ void movingFaces(Matrix a, Faces faces, double const *pack, double *values,
    MaterialBand const *bands, std::size_t groups, double courant, bool fixed, int *failed) {
    std::size_t const i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= a.size) return;
    auto const *in = pack + 2ull * a.size;
    auto const *here = in + i * (groups + 3);
    auto *out = values + i * (groups + 1);
    auto *delta = values + a.size * (groups + 1) + 4 * i;
    out[groups] = pack[a.size + i];
    if (fixed) {
        for (std::size_t g = 0; g < groups; ++g) out[g] = here[3 + g];
        return;
    }

    double const side = faces.side[i];
    double const scale = courant / (side * side * side);
    double total = here[3];
    for (std::size_t g = 1; g < groups; ++g) total += here[3 + g];
    double kick[3]{}, divergence = 0.;
    for (Index k = a.begin[i]; k < a.begin[i + 1]; ++k) {
        auto const link = a.links[k];
        auto const *there = in + link.neighbor * (groups + 3);
        int const axis = faces.axis[link.face];
        int const d = axis % 3;
        bool const left = axis < 3 && faces.cells[link.face].x == i;
        double const h = fmin(side, double(faces.side[link.neighbor]));
        double const factor = (left ? scale : -scale) * h * h;
        double neighbor = there[3];
        for (std::size_t g = 1; g < groups; ++g) neighbor += there[3 + g];
        kick[d] = fma(-factor, (neighbor - total) / 6., kick[d]);
        divergence = fma(factor, .5 * (there[d] - here[d]), divergence);
    }
    double work = 0.;
    for (int d = 0; d < 3; ++d) {
        delta[d] = kick[d] * pack[i];
        work = fma(here[d] + .5 * delta[d], kick[d], work);
    }
    delta[3] = work;

    // Integrate enthalpy and midpoint work for one band at a time.
    // Traverse upwind in frequency, so one register carries the incoming
    // flux. The unbounded last band's nu^-2 tail has unit lower weight.
    double const drift = -divergence / 3.;
    double incoming = 0.;
    for (std::size_t b = 0; b < groups; ++b) {
        auto const g = drift >= 0. ? b : groups - 1 - b;
        double const e = here[3 + g];
        double change = 0.;
        for (Index k = a.begin[i]; k < a.begin[i + 1]; ++k) {
            auto const link = a.links[k];
            auto const *there = in + link.neighbor * (groups + 3);
            int const axis = faces.axis[link.face];
            int const d = axis % 3;
            bool const left = axis < 3 && faces.cells[link.face].x == i;
            double const h = fmin(side, double(faces.side[link.neighbor]));
            double const factor = scale * h * h;
            double const v = .5 * (here[d] + there[d]);
            double const other = there[3 + g];
            double const upwind = (v >= 0.) == left ? e : other;
            double const flux = v * (upwind + (e + other) / 6.);
            double net = left ? -flux : flux;
            if (groups > 1) {
                double const jump = (left ? other - e : e - other) / 6.;
                net = fma(here[d] + .5 * delta[d], jump, net);
            }
            change = fma(factor, net, change);
        }
        if (groups == 1) out[g] = (e + change) - work;
        else {
            double const lo = g ? bands[g - 1].upper : 0.;
            double const hi = bands[g].upper;
            double const weight = g + 1 == groups ? double(drift < 0.) :
                (drift >= 0. ? hi : lo) / (hi - lo);
            double const q = fabs(drift) * weight;
            out[g] = (e + change + incoming) / (1. + q);
            incoming = q * out[g];
        }
        if (!(out[g] >= 0. && isfinite(out[g]))) atomicOr(failed, 1);
    }
    if (!(out[groups] > 0. && isfinite(out[groups]) && isfinite(work))) atomicOr(failed, 1);
}

}    // namespace fld::gpu
