// Device reductions for the periodic Euler pre-kick CFL estimate and
// synchronization of the first mass and angular momentum defects.
#pragma once

#include <cmath>
#include <cstddef>
#include <type_traits>

#include <cuda_runtime.h>

#include "cuda_common.hpp"
#include "cuda_hydro.hpp"

namespace astro_cuda::hydro {
namespace {
namespace euler_step {

using M = Modes<3, false>;
using C = Cell<3>;
using B = Basis<3>;

constexpr int threads = 128;

struct Rate {
    double axis[3];
};

__device__ inline double warpMax(double x) {
    for (int d = 16; d; d >>= 1)
        x = fmax(x, __shfl_down_sync(0xffffffffu, x, d));
    return x;
}

// Reduce all three axes separately before summing the directional bounds.
__global__ void maxRate(Rate *partial, int n) {
    int const t = threadIdx.x;
    __shared__ Rate high[threads / 32];
    Rate r{};
    for (int i = t; i < n; i += threads)
        for (int d = 0; d < 3; ++d)
            r.axis[d] = fmax(r.axis[d], partial[i].axis[d]);
    for (int d = 0; d < 3; ++d) {
        double const x = warpMax(r.axis[d]);
        if (!(t % 32)) high[t / 32].axis[d] = x;
    }
    __syncthreads();
    if (!t) {
        double rate = 0;
        for (int d = 0; d < 3; ++d) {
            double x = 0;
            for (auto const &v : high) x = fmax(x, v.axis[d]);
            rate += x;
        }
        partial[0].axis[0] = rate;
    }
}

// Match euler::Moments<double, 3>: three first moments, three angular
// moments and two sets of five capacity sums. Keep one row per block
// across all fine ticks. A fixed reduction tree avoids scatter atomics.
struct Sums {
    double value[16];
};

__device__ inline double warpSum(double x) {
    for (int d = 16; d; d >>= 1)
        x += __shfl_down_sync(0xffffffffu, x, d);
    return x;
}

template <int n>
__device__ void accumulate(Sums const &s, Sums *blocks, bool initial) {
    __shared__ double rows[threads / 32][n];
    int const t = threadIdx.x;
    #pragma unroll
    for (int k = 0; k < n; ++k) {
        double const sum = warpSum(s.value[k]);
        if (!(t % 32)) rows[t / 32][k] = sum;
    }
    __syncthreads();
    if (t < (initial ? 16 : n)) {
        double sum = 0;
        if (t < n)
            for (auto const &row : rows) sum += row[t];
        auto &dest = blocks[blockIdx.x].value[t];
        dest = initial ? sum : dest + sum;
    }
}

// Compute the target dipole drift immediately after the first kick.
// This is one coarse interval even in levels starting several substeps.
template <int D>
__global__ void startDrift(Cell<D> const *cells, Modes<D, false> const *state,
    Window step, Sums *blocks) {
    int const i = blockIdx.x * threads + threadIdx.x;
    Sums s{};
    if (i < step.active) {
        auto const &cell = cells[i];
        int const steps = step.start < 0 ? 1 : 1 << (cell.rotationSlot - step.start);
        double const h = cell.metric->h;
        double const w = 6 * (steps * .5 * cell.metric->scale * h) * (D == 2 ? h * h : h * h * h);
        for (int d = 0; d < D; ++d)
            s.value[d] = w * state[i].value[d][0];
    }
    accumulate<3>(s, blocks, true);
}

template <int D>
__device__ inline void capacity(Sums &s, Modes<D, false> const &u, LimiterLoss<D> &loss, double h4) {
    double const rho = u.value[D][0], energy = u.value[D + 1][0];
    double const r = loss.density / rho, e = loss.energy / energy;
    double const room = fmax(0., fmin(1., fmin(r - (D == 3 ? .1 : 0x1p-26), e - 0x1p-26)));
    double const active = fmin(room, fmax(0., 1 - fmin(r, e)));
    double const scale = sqrt(rho) * sqrt(energy);
    for (int k = 0; k < 2; ++k) {
        int const base = 6 + 5 * k;
        double const weight = k ? room : active;
        s.value[base] = h4 * (weight * rho);
        for (int d = 0; d < D; ++d)
            s.value[base + 1 + d] = h4 * (weight * u.value[d][0]);
        s.value[base + 4] = h4 * (weight * scale);
    }
    // The endpoint limiter's two bounds are dead. Store the weights
    // here until the projection, without another full-size allocation.
    loss.density = active;
    loss.energy = room;
}

template <bool final, int D>
__global__ void collect(Cell<D> const *cells, Modes<D, false> const *state,
    Modes<D, false> const *base, Window step,
    Predictor<D> const *predictor, bool drift, LimiterLoss<D> *loss, double const *means,
    Sums *blocks) {
    int const i = blockIdx.x * threads + threadIdx.x;
    Sums s{};
    if (i < step.active || i < step.finishing) {
        auto const &cell = cells[i];
        double const h = cell.metric->h, volume = D == 2 ? h * h : h * h * h;
        if (drift && i < step.active) {
            double const w = (0.5 * cell.metric->scale * h) * volume;
            auto const *p = means ? means + std::size_t(i) * D : nullptr;
            for (int d = 0; d < D; ++d) {
                // SSPRK3 weights are 1/6, 1/6, 2/3. ADER returns the
                // time-averaged predictor. Defects have a factor of six.
                double const x = predictor ? 6 * predictor[i].value[d][0] :
                    base[i].value[d][0] + p[d] + 4 * p[std::size_t(step.active) * D + d];
                s.value[d] = -w * x;
            }
        }
        if (i < step.finishing) {
            auto &row = loss[i];
            double const h4 = h * volume;
            for (int k = 0; k < D; ++k)
                s.value[k] += h4 * row.removed[k];
            // Keep the same six reduction slots. In 2D only xy is present.
            for (int k = D; k < D * (D + 1) / 2; ++k)
                s.value[3 + k - D] = h4 * row.removed[k];
            if constexpr (final)
                capacity(s, state[i], row, h4);
        }
    }
    accumulate<final ? 16 : 6>(s, blocks, false);
}

// Each warp handles one column, then lane zero of one warp computes
// the six coupled coefficients. Reuse the first row of the reduction.
__global__ void project(Sums *blocks, int n, int *error) {
    int const lane = threadIdx.x % 32;
    __shared__ double sums[16];
    for (int k = threadIdx.x / 32; k < 16; k += threads / 32) {
        double x = 0;
        for (int i = lane; i < n; i += 32) x += blocks[i].value[k];
        double const sum = warpSum(x);
        if (!lane) sums[k] = sum;
    }
    __syncthreads();
    if (threadIdx.x) return;
    auto &a = blocks[0].value;
    a[6] = -1;
    double const demand = fabs(sums[0]) + fabs(sums[1]) + fabs(sums[2]);
    if (demand == 0 && sums[3] == 0 && sums[4] == 0 && sums[5] == 0) return;
    bool const all = !(sums[6] > fmax(demand, 0x1p-26 * sums[11]));
    int const base = all ? 11 : 6;
    if (!(sums[base] > demand)) {
        *error = 3;
        return;
    }
    for (int i = 0; i < 3; ++i)
        a[i] = sums[i] / sums[base];
    double transverse = 0;
    int k = 3;
    for (int i = 0; i < 3; ++i) {
        for (int j = i + 1; j < 3; ++j) {
            a[k] = sums[k] - a[i] * sums[base + 1 + j] + a[j] * sums[base + 1 + i];
            transverse += fabs(a[k++]);
        }
    }
    bool const spinAll = all || !(sums[10] > transverse);
    double const scale = spinAll ? sums[15] : sums[10];
    if (!(transverse <= 2 * scale)) {
        *error = 3;
        return;
    }
    if (transverse > 0) {
        for (int i = 3; i < 6; ++i)
            a[i] = .5 * (a[i] / scale);
    }
    a[6] = all;
    a[7] = spinAll;
}

// Hydro stores the two capacities in the spent limiter losses. A remap
// has no limiter packet and uses two idle mass-flux planes instead.
template <int D, typename Weight>
__global__ void restore(Basis<D> const *basis, Modes<D, false> *state, Weight const *loss,
    int count, Sums const *projection) {
    int const cell = blockIdx.x * threads + threadIdx.x;
    auto const &a = projection[0].value;
    if (cell >= count || a[6] < 0) return;
    auto const weight = [&](bool all) {
        if constexpr (std::is_same_v<Weight, double>)
            return loss[(all ? std::size_t(count) : 0) + cell];
        else
            return all ? loss[cell].energy : loss[cell].density;
    };
    double const w = weight(a[6]);
    double const sw = weight(a[7]);
    if (!(w + sw > 0)) return;
    auto &u = state[cell].value;
    double const rho = u[D][0], energy = u[D + 1][0];
    double const rootDensity = sqrt(rho);
    double const inverse = 1 / rootDensity;
    double kinetic = 0;
    for (int d = 0; d < D; ++d) {
        double const scaled = u[d][0] * inverse;
        kinetic += (.5 * scaled) * scaled;
    }
    kinetic = fmin(energy, kinetic);
    double const spinScale = sw * (rootDensity * sqrt(energy));
    int k = 3;
    for (int i = 0; i < D; ++i) {
        int const x = basis->target[i][0];
        double const factor = w * a[i];
        u[D][x] += rho * factor;
        u[D + 1][x] += kinetic * factor;
        u[i][x] += u[i][0] * factor;
        for (int j = i + 1; j < D; ++j) {
            int const y = basis->target[j][0];
            double const spin = spinScale * a[k++];
            u[j][x] += u[j][0] * factor + spin;
            u[i][y] += u[i][0] * (w * a[j]) - spin;
        }
    }
}

template <typename State>
struct Storage {
    Buffer<State> rollback;
    Buffer<Sums> blocks;
    Buffer<int> offsets, donors;
    Buffer<double> analyze;
    int count;
};

}    // namespace euler_step
}    // namespace
}    // namespace astro_cuda::hydro
