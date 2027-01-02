#pragma once

#include <cstddef>

#include <cuda_runtime.h>

#include "cuda_common.hpp"
#include "cuda_hydro.hpp"

namespace astro_cuda::hydro {

// All patches of a synchronized step have the same dt. h and neighbors
// remain in the topology table. Refresh only step and shock metadata.
template <int D>
__global__ void retime(Cell<D> *cells, int count, CellMetric *metrics, int metricCount,
    double dt, unsigned char const *flags) {
    int const i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i < metricCount)
        metrics[i].scale = 2 * dt / metrics[i].h;
    if (i < count) {
        cells[i].transverse = flags ? flags[i] : 0;
    }
}

template <int D, bool sr>
__global__ void scatterChanges(Modes<D, sr> *state, Change<D> const *changes, int n) {
    int const i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i < n) {
        auto const edit = changes[i];
        auto const *values = reinterpret_cast<double const *>(changes + n) + edit.offset;
        constexpr int modes = Basis<D>::modes;
        auto bits = edit.changed;
        while (bits) {
            int const k = __ffsll(static_cast<long long>(bits)) - 1;
            state[edit.cell].value[k / modes][k % modes] =
                ((edit.nonzero >> k) & 1) ? *values++ : 0.;
            bits &= bits - 1;
        }
    }
}

// Keep the same left-to-right accumulation as Rk3Stage3 on the host.
// The K0 slot becomes the partial final sum once K1 has been evaluated.
template <int D, bool sr>
__global__ void nextStage(Modes<D, sr> *current, Modes<D, sr> const *increment,
    Modes<D, sr> const *base, Modes<D, sr> *partial, int stage, std::size_t size) {
    auto const i = std::size_t(blockIdx.x) * blockDim.x + threadIdx.x;
    if (i >= size)
        return;
    constexpr int extent = Basis<D>::modes;
    constexpr int width = Modes<D, sr>::fields * extent;
    auto const c = i / width;
    int const f = i % width / extent, m = i % extent;
    double const k = increment[c].value[f][m];
    double &value = current[c].value[f][m];
    double &sum = partial[c].value[f][m];
    if (stage == 0) {
        sum = k;
        value = base[c].value[f][m] + k;
    } else if (stage == 1) {
        double const u = base[c].value[f][m];
        value = (u + 0.25 * sum) + 0.25 * k;
        sum = (u + (1. / 6) * sum) + (1. / 6) * k;
    } else {
        value = sum + (2. / 3) * k;
    }
}

}    // namespace astro_cuda::hydro
