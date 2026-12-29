// Fixed two-pass reductions. A single pair is returned to the HPX driver.
// Only the integer re-limit flag is shared between blocks via atomic OR.
#pragma once

#include <cmath>
#include <cstddef>

#include <cuda_runtime.h>

#include "fld_gpu_kernels.cuh"

namespace fld::gpu {

enum class Measure { range, initial, dots, positive, verified, product };

constexpr unsigned maxPartials = 256;

template <bool maximum>
__device__ double2 combine(double2 a, double2 b) {
    if constexpr (maximum)
        return make_double2(fmax(a.x, b.x), fmax(a.y, b.y));
    return make_double2(a.x + b.x, a.y + b.y);
}

template <bool maximum>
__device__ double2 identity() {
    return make_double2(0., maximum ? -INFINITY : 0.);
}

template <bool maximum>
__device__ double2 tree(double2 local) {
    __shared__ double2 partial[threads];
    auto const k = threadIdx.x;
    partial[k] = local;
    for (unsigned stride = threads / 2; stride; stride >>= 1) {
        __syncthreads();
        if (k < stride)
            partial[k] = combine<maximum>(partial[k], partial[k + stride]);
    }
    return partial[k];
}

template <Measure what>
__global__ void reduceRows(Matrix a, Band field, double *x, detail::Width const *side,
    double const *direction, double peak, double2 *out) {
    constexpr bool maximum = what == Measure::range;
    double2 local = identity<maximum>();
    for (std::size_t i = blockIdx.x * blockDim.x + threadIdx.x; i < a.size;
         i += gridDim.x * blockDim.x) {
        double2 val;
        if constexpr (maximum) {
            double const e = field[i];
            val = make_double2(e >= 0 && isfinite(e) ? e : INFINITY, -e);
        } else if constexpr (what == Measure::initial) {
            double const u = field[i] / peak;
            x[i] = u;
            double const mass = detail::cellVolume(side[i]) * u;
            val = make_double2(mass, mass * u);
        } else if constexpr (what == Measure::positive) {
            val = make_double2(isfinite(x[i]) ? detail::cellVolume(side[i]) * fmax(0., x[i]) : INFINITY, 0.);
        } else if constexpr (what == Measure::product) {
            val = make_double2(direction[i] * a.work[i], 0.);
        } else {
            double const r = a.rhs[i];
            double const rr = r * r / detail::cellVolume(side[i]);
            if constexpr (what == Measure::dots)
                val = make_double2(r * a.phi[i], rr);
            else
                val = make_double2(rr, 0.);
        }
        local = combine<maximum>(local, val);
    }
    auto const result = tree<maximum>(local);
    if (threadIdx.x == 0) out[blockIdx.x] = result;
}

template <bool maximum>
__global__ void finish(unsigned n, double2 *out, int const *changed) {
    static_assert(maxPartials <= threads);
    auto const k = threadIdx.x;
    auto result = tree<maximum>(k < n ? out[k] : identity<maximum>());
    if (k == 0) {
        if (changed) result.y = *changed;
        out[0] = result;
    }
}

}    // namespace fld::gpu
