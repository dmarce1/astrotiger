#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <vector>

#include <cuda_runtime.h>

#include "../cuda_common.cuh"
#include "diffusion_matrix.hpp"

namespace mcfld {
namespace {
    constexpr int threads = 128;

    struct System {
        int count;
        int const *offset, *column;
        double const *weight, *diagonal, *source;
        double *x, *residual, *direction, *product;

        __device__ double row(int i, double const* input) const {
            double sum = diagonal[i] * input[i];
            for (int k = offset[i]; k < offset[i + 1]; ++k) {
                sum -= weight[k] * input[column[k]];
            }
            return sum;
        }
    };

    struct Control {
        double rz, norm2, alpha, beta;
        int iterations;
        bool converged, failed;
    };

    // The same two-stage reduction is used for p.Ap and (r.z,r.r).
    // A fixed reduction order avoids a race between atomic sums near tolerance.
    __device__ double2 sumWarp(double2 pair) {
        for (int offset = 16; offset > 0; offset /= 2) {
            pair.x += __shfl_down_sync(0xffffffffu, pair.x, offset);
            pair.y += __shfl_down_sync(0xffffffffu, pair.y, offset);
        }
        return pair;
    }

    __device__ double2 sumBlock(double2 pair) {
        __shared__ double2 partial[threads / 32];
        pair = sumWarp(pair);
        if (threadIdx.x % 32 == 0) {
            partial[threadIdx.x / 32] = pair;
        }
        __syncthreads();
        if (threadIdx.x < 32) {
            pair =
                sumWarp(threadIdx.x < threads / 32 ? partial[threadIdx.x] : make_double2(0., 0.));
        }
        return pair;    // only thread 0 consumes the result
    }

    __global__ void initialize(System system) {
        int const i = blockIdx.x * blockDim.x + threadIdx.x;
        if (i < system.count) {
            system.x[i] = system.source[i] / system.diagonal[i];
        }
    }

    // Combine the SpMV and the first stage of the denominator reduction.
    __global__ void multiply(System s, Control const* control, double2* scratch) {
        if (control->converged || control->failed)
            return;
        int const i = blockIdx.x * blockDim.x + threadIdx.x;
        double dot = 0.;
        if (i < s.count) {
            s.product[i] = s.row(i, s.direction);
            dot = s.direction[i] * s.product[i];
        }
        auto const sum = sumBlock(make_double2(dot, 0.));
        if (threadIdx.x == 0)
            scratch[blockIdx.x] = sum;
    }

    // Restart from the true residual on initial entry and whenever the
    // recursive norm reaches tolerance. Otherwise fuse both vector updates
    // with the two residual reductions, without storing a separate z vector.
    template <bool restart>
    __global__ void residual(System s, Control const* control, double2* scratch) {
        if (!restart && (control->converged || control->failed))
            return;
        int const i = blockIdx.x * blockDim.x + threadIdx.x;
        double2 local{};
        if (i < s.count) {
            double r;
            if (restart) {
                r = s.source[i] - s.row(i, s.x);
                s.direction[i] = r / s.diagonal[i];
            } else {
                s.x[i] = __fma_rn(control->alpha, s.direction[i], s.x[i]);
                r = s.residual[i] - control->alpha * s.product[i];
            }
            s.residual[i] = r;
            local = make_double2(r * (r / s.diagonal[i]), r * r);
        }
        auto const sum = sumBlock(local);
        if (threadIdx.x == 0)
            scratch[blockIdx.x] = sum;
    }

    enum class Reduction { restart, denominator, update };

    template <Reduction operation>
    __global__ void finish(double2 const* partial, int blocks, double target, Control* control) {
        double2 sum{};
        // Always sum initialized partials. Only thread zero reads/writes the
        // flags in this kernel, even for a skipped iteration within a batch.
        for (int i = threadIdx.x; i < blocks; i += threads) {
            sum.x += partial[i].x;
            sum.y += partial[i].y;
        }
        sum = sumBlock(sum);
        if (threadIdx.x != 0)
            return;
        if (operation != Reduction::restart && (control->converged || control->failed))
            return;
        if (operation == Reduction::denominator) {
            if (!(sum.x > 0.) || !isfinite(sum.x)) {
                control->failed = true;
            } else {
                control->alpha = control->rz / sum.x;
            }
        } else {
            if (operation == Reduction::update) {
                control->beta = sum.x / control->rz;
                ++control->iterations;
            }
            control->rz = sum.x;
            control->norm2 = sum.y;
            control->converged = sqrt(sum.y) <= target;
            control->failed =
                !isfinite(sum.y) || !isfinite(sum.x) || (!control->converged && !(sum.x > 0.));
        }
    }

    __global__ void direction(System s, Control const* control) {
        if (control->converged || control->failed)
            return;
        int const i = blockIdx.x * blockDim.x + threadIdx.x;
        if (i < s.count) {
            s.direction[i] = __fma_rn(control->beta, s.direction[i], s.residual[i] / s.diagonal[i]);
        }
    }
}    // namespace

CgResult solveDiffusionCuda(DiffusionMatrix const& rows, std::vector<double> const& diagonal,
    std::vector<double>& values, double target, int maxIterations) {
    using astro_cuda::Buffer;
    using astro_cuda::check;
    int const n = static_cast<int>(values.size());
    int const blocks = (n + threads - 1) / threads;
    Buffer<int> offset, column;
    Buffer<double> weight, diag, source;
    offset.upload(rows.offset.data(), rows.offset.size());
    column.upload(rows.column.data(), rows.column.size());
    weight.upload(rows.weight.data(), rows.weight.size());
    diag.upload(diagonal.data(), n);
    source.upload(values.data(), n);
    Buffer<double> vectors(4 * values.size());
    auto* x = vectors.data();
    System const s{n, offset.data(), column.data(), weight.data(), diag.data(), source.data(), x,
        x + n, x + 2 * n, x + 3 * n};
    Buffer<double2> partial(blocks);
    Buffer<Control> state(1);
    Control host{};
    state.upload(&host, 1);
    auto read = [&] {
        check(cudaGetLastError(), "MCFLD diffusion kernel launch");
        state.download(&host, 1);
        if (host.failed)
            throw std::runtime_error("MCFLD CUDA PCG lost positive definiteness");
    };
    auto restart = [&] {
        residual<true><<<blocks, threads>>>(s, state.data(), partial.data());
        finish<Reduction::restart><<<1, threads>>>(partial.data(), blocks, target, state.data());
        read();
    };
    initialize<<<blocks, threads>>>(s);
    restart();
    double const initial = std::sqrt(host.norm2);
    double recursive = initial;
    while (!host.converged && host.iterations < maxIterations) {
        // Only the small control record comes back between batches. Kernels
        // after convergence are inert, so batching cannot overshoot the stop.
        int const batch = std::min(4, maxIterations - host.iterations);
        for (int step = 0; step < batch; ++step) {
            multiply<<<blocks, threads>>>(s, state.data(), partial.data());
            finish<Reduction::denominator>
                <<<1, threads>>>(partial.data(), blocks, target, state.data());
            residual<false><<<blocks, threads>>>(s, state.data(), partial.data());
            finish<Reduction::update><<<1, threads>>>(partial.data(), blocks, target, state.data());
            direction<<<blocks, threads>>>(s, state.data());
        }
        read();
        recursive = std::sqrt(host.norm2);
        if (host.converged && host.iterations < maxIterations)
            restart();
    }
    vectors.download(values.data(), values.size());
    return {host.iterations, initial, recursive};
}
}    // namespace mcfld
