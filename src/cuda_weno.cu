#include <cfloat>
#include <cmath>
#include <cstddef>

#include "cuda_common.cuh"
#include "cuda_weno.hpp"

namespace astro_cuda::weno {
namespace {

thread_local std::size_t completed = 0;

struct Workspace {
    int device = deviceIndex();
    Buffer<double> averages, modes;
};

struct Pair {
    double slope, curvature;
};

__device__ inline double weight(double tau, double beta, double epsilon) {
    double const ratio = tau / (beta + epsilon);
    return fma(ratio, ratio, 1.);
}

// CWENOZ3. Keep the same dimensionless differences, explicit FMAs and
// paired products as weno::detail::line and quadratic in weno.hpp.
__device__ inline Pair line(double lo, double mean, double hi, double epsilon) {
    if (lo == mean && hi == mean)
        return {};
    double const scale = fmax(fabs(mean), fmax(fabs(lo), fabs(hi)));
    double left, right;
    if (scale > DBL_MAX / 2 || scale < DBL_MIN) {
        double const center = mean / scale;
        left = center - lo / scale;
        right = hi / scale - center;
    } else {
        double const inverse = 1. / scale;
        left = (mean - lo) * inverse;
        right = (hi - mean) * inverse;
    }
    double const slope = .5 * (left + right);
    double const curvature = right - left;
    double const square = curvature * curvature;
    double const beta = fma(13. / 12., square, slope * slope);
    double const tau = (5. / 3.) * square;
    double const center = weight(tau, beta, epsilon);
    double const a = 3. * center + weight(tau, left * left, epsilon);
    double const b = 3. * center + weight(tau, right * right, epsilon);
    double const inverse = 1. / (a + b);
    return {.5 * (a * left + b * right) * inverse * scale,
        (2. / 3.) * center * curvature * inverse * scale};
}

template <int D, int N>
__global__ void reconstruct(Layout a, double const *input, double *output) {
    unsigned const idx = blockIdx.x * blockDim.x + threadIdx.x;
    if (idx >= unsigned(a.cells * a.fields))
        return;
    int const f = int(idx) / a.cells;
    int const i = int(idx) - f * a.cells;
    int low[D], high[D];
    int j = i, center = f * a.inputs, stride = 1;
#pragma unroll
    for (int d = D - 1; d >= 0; --d) {
        int const n = a.span[d];
        int const x = j % n;
        j /= n;
        center += (x + a.halo) * stride;
        low[d] = !a.halo && x == 0 ? (n - 1) * stride : -stride;
        high[d] = !a.halo && x == n - 1 ? (1 - n) * stride : stride;
        stride *= n + 2 * a.halo;
    }
    auto const *v = input + center;
    auto *out = output + f * a.rows * a.cells + i;
#pragma unroll
    for (int d = 0; d < D; ++d) {
        auto const q = line(v[low[d]], v[0], v[high[d]], a.epsilon);
        out[a.slope[d] * a.cells] = q.slope;
        if constexpr (N == 3) {
            out[a.curvature[d] * a.cells] = q.curvature;
            // Total degree two needs exactly one plane per axis pair.
            // Sweep the later axis first, as in the host tensor recursion.
#pragma unroll
            for (int e = 0; e < d; ++e) {
                auto const *l = v + low[e];
                auto const *r = v + high[e];
                auto const minus = line(l[low[d]], l[0], l[high[d]], a.epsilon);
                auto const plus = line(r[low[d]], r[0], r[high[d]], a.epsilon);
                out[a.cross[d][e] * a.cells] =
                    line(minus.slope, q.slope, plus.slope, a.epsilon).slope;
            }
        }
    }
}

}    // namespace

std::size_t completedBlocks() noexcept {
    return completed;
}

template <int D, int N>
void execute(Layout const &a, double const *means, double *higher) {
    static thread_local Workspace work;
    if (work.device != deviceIndex())
        work = Workspace{};
    auto const n = std::size_t(a.cells) * a.fields;
    work.averages.upload(means, std::size_t(a.inputs) * a.fields);
    work.modes.reserve(n * a.rows);
    constexpr int threads = 128;
    reconstruct<D, N><<<(n + threads - 1) / threads, threads>>>(
        a, work.averages.data(), work.modes.data());
    check(cudaGetLastError(), "CUDA CWENO reconstruction");
    work.modes.download(higher, n * a.rows);
    ++completed;
}

template void execute<1, 2>(Layout const &, double const *, double *);
template void execute<2, 2>(Layout const &, double const *, double *);
template void execute<3, 2>(Layout const &, double const *, double *);
template void execute<1, 3>(Layout const &, double const *, double *);
template void execute<2, 3>(Layout const &, double const *, double *);
template void execute<3, 3>(Layout const &, double const *, double *);

}    // namespace astro_cuda::weno
