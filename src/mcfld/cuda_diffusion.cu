#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <memory>
#include <stdexcept>
#include <vector>

#include <cuda_runtime.h>

#include "../cuda_common.cuh"
#include "diffusion_matrix.hpp"

namespace mcfld {
namespace {
    using astro_cuda::Buffer;
    using astro_cuda::check;
    constexpr int threads = 128;

    int blocksFor(std::size_t count) {
        return static_cast<int>((count + threads - 1) / threads);
    }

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

    struct Storage {
        int blocks;
        Buffer<int> offset, column;
        Buffer<double> weight, diag, source, vectors;
        Buffer<double2> partial;
        System system;

        Storage(DiffusionMatrix const& rows, std::vector<double> const& diagonal,
            std::vector<double> const& rhs, std::size_t extra = 0)
          : blocks(blocksFor(rhs.size()))
          , vectors(4 * rhs.size() + extra)
          , partial(blocks) {
            auto const n = rhs.size();
            offset.upload(rows.offset.data(), rows.offset.size());
            column.upload(rows.column.data(), rows.column.size());
            weight.upload(rows.weight.data(), rows.weight.size());
            diag.upload(diagonal.data(), n);
            source.upload(rhs.data(), n);
            auto* x = vectors.data();
            system = {static_cast<int>(n), offset.data(), column.data(), weight.data(),
                diag.data(), source.data(), x, x + n, x + 2 * n, x + 3 * n};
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

    // An owner and its peers must see the same direction. Neither preparing
    // the local input nor packing a peer request modifies the published p.
    __global__ void gather(System s, int count, int const* indices, bool restart, double beta,
        double* output) {
        int const k = blockIdx.x * blockDim.x + threadIdx.x;
        if (k < count) {
            int const i = indices ? indices[k] : k;
            output[k] = restart ? s.x[i]
                                : __fma_rn(beta, s.direction[i], s.residual[i] / s.diagonal[i]);
        }
    }

    // Combine the SpMV and the first stage of the denominator reduction.
    template <bool distributed>
    __global__ void multiply(System s, Control const* control, double2* scratch) {
        if (!distributed && (control->converged || control->failed))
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
    template <bool restart, bool distributed>
    __global__ void residual(System s, Control const* control, double2* scratch,
        double const* input, double alpha) {
        if (!restart && !distributed && (control->converged || control->failed))
            return;
        int const i = blockIdx.x * blockDim.x + threadIdx.x;
        double2 local{};
        if (i < s.count) {
            double r;
            if (restart) {
                r = s.source[i] - s.row(i, distributed ? input : s.x);
                s.direction[i] = r / s.diagonal[i];
            } else {
                // Only update publishes the staged p, after all reads finish.
                if constexpr (distributed)
                    s.direction[i] = input[i];
                else
                    alpha = control->alpha;
                s.x[i] = __fma_rn(alpha, s.direction[i], s.x[i]);
                r = s.residual[i] - alpha * s.product[i];
            }
            s.residual[i] = r;
            local = make_double2(r * (r / s.diagonal[i]), r * r);
        }
        auto const sum = sumBlock(local);
        if (threadIdx.x == 0)
            scratch[blockIdx.x] = sum;
    }

    enum class Reduction { restart, denominator, update };

    __device__ double2 sumPartials(double2 const* partial, int blocks) {
        double2 sum{};
        for (int i = threadIdx.x; i < blocks; i += threads) {
            sum.x += partial[i].x;
            sum.y += partial[i].y;
        }
        return sumBlock(sum);
    }

    // Local dot products can vanish or have either sign. The console checks
    // the global reductions and controls convergence for the whole solve.
    __global__ void finishOwner(double2* partial, int blocks) {
        auto const sum = sumPartials(partial, blocks);
        if (threadIdx.x == 0)
            partial[0] = sum;
    }

    template <Reduction operation>
    __global__ void finish(double2 const* partial, int blocks, double target, Control* control) {
        // Even in a skipped iteration, sum the initialized partials before
        // thread zero inspects or updates the control flags.
        auto const sum = sumPartials(partial, blocks);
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
    Storage storage(rows, diagonal, values);
    int const blocks = storage.blocks;
    auto const& s = storage.system;
    auto& partial = storage.partial;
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
        residual<true, false><<<blocks, threads>>>(s, state.data(), partial.data(), nullptr, 0.);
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
            multiply<false><<<blocks, threads>>>(s, state.data(), partial.data());
            finish<Reduction::denominator>
                <<<1, threads>>>(partial.data(), blocks, target, state.data());
            residual<false, false>
                <<<blocks, threads>>>(s, state.data(), partial.data(), nullptr, 0.);
            finish<Reduction::update><<<1, threads>>>(partial.data(), blocks, target, state.data());
            direction<<<blocks, threads>>>(s, state.data());
        }
        read();
        recursive = std::sqrt(host.norm2);
        if (host.converged && host.iterations < maxIterations)
            restart();
    }
    storage.vectors.download(values.data(), values.size());
    return {host.iterations, initial, recursive, 1};
}

namespace pcg {

struct CudaOwner::State : Storage {
    struct Export {
        int count;
        Buffer<int> indices;
        Buffer<double> values;
    };

    std::vector<Export> peers;
    double* input;
    int device;

    State(DiffusionMatrix const& rows, std::vector<double> const& diagonal,
        std::vector<double> const& rhs, std::vector<std::vector<int>> const& exports, int ghosts)
      : Storage(rows, diagonal, rhs, rhs.size() + ghosts)
      , peers(exports.size())
      , input(system.product + rhs.size()) {
        check(cudaGetDevice(&device), "MCFLD CUDA diffusion device");
        for (std::size_t i = 0; i < peers.size(); ++i) {
            auto& peer = peers[i];
            auto const n = exports[i].size();
            peer.count = static_cast<int>(n);
            peer.indices.upload(exports[i].data(), n);
            peer.values.reserve(n);
        }
        initialize<<<blocks, threads>>>(system);
        check(cudaGetLastError(), "MCFLD CUDA diffusion initialization");
        check(cudaStreamSynchronize(nullptr), "MCFLD CUDA diffusion initial guess");
    }

    // HPX may dispatch each action (including destruction) on a new worker.
    void bind() const {
        int current;
        check(cudaGetDevice(&current), "MCFLD CUDA diffusion worker device");
        if (current != device)
            check(cudaSetDevice(device), "MCFLD CUDA diffusion select device");
    }

    ~State() {
        cudaSetDevice(device);
    }

    std::array<double, 2> dots() {
        finishOwner<<<1, threads>>>(partial.data(), blocks);
        check(cudaGetLastError(), "MCFLD CUDA diffusion owner kernels");
        double2 pair;
        partial.download(&pair, 1);
        return {pair.x, pair.y};
    }
};

CudaOwner::CudaOwner(DiffusionMatrix const& rows, std::vector<double> const& diagonal,
    std::vector<double> const& rhs, std::vector<std::vector<int>> const& exports, int ghosts)
  : state_(std::make_unique<State>(rows, diagonal, rhs, exports, ghosts)) {}

CudaOwner::~CudaOwner() = default;

std::vector<double> CudaOwner::read(unsigned slot, bool restart, double beta) const {
    auto& state = *state_;
    state.bind();
    // There is exactly one request per slot per phase. Distinct peers may
    // execute concurrently, even while apply() is preparing the local input.
    auto& peer = state.peers.at(slot);
    std::vector<double> values(peer.count);
    gather<<<blocksFor(peer.count), threads>>>(state.system, peer.count, peer.indices.data(),
        restart, beta, peer.values.data());
    check(cudaGetLastError(), "MCFLD CUDA diffusion ghost gather");
    peer.values.download(values.data(), values.size());
    return values;
}

std::array<double, 2> CudaOwner::apply(
    bool restart, double beta, std::vector<double> const& ghosts) {
    auto& state = *state_;
    state.bind();
    auto s = state.system;
    auto const blocks = state.blocks;
    auto* partial = state.partial.data();
    gather<<<blocks, threads>>>(s, s.count, nullptr, restart, beta, state.input);
    if (!ghosts.empty()) {
        auto const bytes = ghosts.size() * sizeof(double);
        check(cudaMemcpy(state.input + s.count, ghosts.data(), bytes, cudaMemcpyHostToDevice),
            "MCFLD CUDA diffusion ghost upload");
        astro_cuda::recordTransfer(cudaMemcpyHostToDevice, bytes);
    }
    if (restart) {
        residual<true, true><<<blocks, threads>>>(s, nullptr, partial, state.input, 0.);
    } else {
        s.direction = state.input;
        multiply<true><<<blocks, threads>>>(s, nullptr, partial);
    }
    return state.dots();
}

std::array<double, 2> CudaOwner::update(double alpha) {
    auto& state = *state_;
    state.bind();
    residual<false, true><<<state.blocks, threads>>>(
        state.system, nullptr, state.partial.data(), state.input, alpha);
    return state.dots();
}

std::vector<double> CudaOwner::solution() const {
    state_->bind();
    std::vector<double> x(state_->system.count);
    state_->vectors.download(x.data(), x.size());
    return x;
}

}    // namespace pcg
}    // namespace mcfld
