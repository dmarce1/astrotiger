// Each thread advances one species in one cell. No reduction or fixed
// species extent is needed for the cell-local part of the DG equations.
#include <algorithm>
#include <cstddef>
#include <stdexcept>

#include "cuda_common.cuh"
#include "cuda_species_volume.hpp"

namespace astro_cuda::species_device {
namespace {

struct Modes {
    int average[10];
};

template <int D, int P, bool ST>
__global__ void evaluate(double const* table, Modes modes, int nodes, double scale,
    double const* gas, std::size_t n, std::size_t size, double const* input,
    double* output, double* predictor) {
    constexpr int M = P == 2 ? D + 1 : (D + 1) * (D + 2) / 2;
    constexpr int K = ST ? (P == 2 ? D + 2 : (D + 2) * (D + 3) / 2) : M;
    auto const* weak = table + nodes * K;
    auto const* predict = weak + D * nodes * M;
    auto const* rho = gas + D * nodes * n;
    for (std::size_t tid = blockIdx.x * blockDim.x + threadIdx.x; tid < size;
            tid += std::size_t(gridDim.x) * blockDim.x) {
        std::size_t const i = tid % n;
        std::size_t const higher = size + (tid - i) * (M - 1) + i;
        double const fraction = ST ? input[tid] / rho[i] : 0.;
        double base[M], state[K]{};
#pragma unroll
        for (int m = 0; m < M; ++m) {
            double const value = m ? input[higher + (m - 1) * n] : input[tid];
            base[m] = ST ? value - fraction * rho[m * n + i] : value;
            state[ST ? modes.average[m] : m] = base[m];
        }
        // ADER evolves the departure from a uniform mixture. Its constant
        // fraction follows the gas exactly, including positivity rescaling.
        for (int sweep = ST ? 1 : P; sweep <= P; ++sweep) {
            double increment[K]{};
            for (int q = 0; q < nodes; ++q) {
                double partial = 0.;
#pragma unroll
                for (int m = 0; m < K; ++m)
                    partial += table[q * K + m] * state[m];
#pragma unroll
                for (int d = 0; d < D; ++d) {
                    int const column = d * nodes + q;
                    double const flux = partial * gas[column * n + i];
                    if (ST && sweep < P) {
#pragma unroll
                        for (int m = 0; m < K; ++m)
                            increment[m] += predict[column * K + m] * flux;
                    } else {
#pragma unroll
                        for (int m = 1; m < M; ++m)
                            increment[m] += weak[column * M + m] * flux;
                    }
                }
            }
            if (ST && sweep < P) {
#pragma unroll
                for (int m = 0; m < K; ++m)
                    state[m] = (0.5 * scale) * increment[m];
#pragma unroll
                for (int m = 0; m < M; ++m)
                    state[modes.average[m]] += base[m];
            } else {
#pragma unroll
                for (int m = 0; m < M; ++m) {
                    double v = scale * increment[m];
                    if (ST)
                        v = base[m] + v + fraction * rho[(M + m) * n + i];
                    output[m ? higher + (m - 1) * n : tid] = v;
                }
            }
        }
        if (ST) {
            auto const start = size + (tid - i) * (K - 1) + i;
#pragma unroll
            for (int m = 0; m < K; ++m)
                predictor[m ? start + (m - 1) * n : tid] =
                    state[m] + fraction * rho[(2 * M + m) * n + i];
        }
    }
}

// Reuse a single bounded tile per calling thread. No HPX task suspension
// or asynchronous copy can outlive the call.
struct Workspace {
    int device = deviceIndex();
    VolumeBasis const* basis = nullptr;
    Buffer<double> table, gas, input, result;
};

template <int D, int P, bool ST>
void launch(VolumeBasis const& basis, double scale, double const* gas, std::size_t pitch,
    std::size_t first, std::size_t n, std::size_t cells, int count, double const* density,
    double const* higher, Planes update, Planes predictor, Workspace& w) {
    constexpr int M = P == 2 ? D + 1 : (D + 1) * (D + 2) / 2;
    constexpr int K = ST ? (P == 2 ? D + 2 : (D + 2) * (D + 3) / 2) : M;
    auto const copy = [&](double* dst, std::size_t to, double const* src, std::size_t from,
                          std::size_t rows, cudaMemcpyKind kind) {
        check(cudaMemcpy2D(dst, to * sizeof(double), src, from * sizeof(double),
                  n * sizeof(double), rows, kind), "CUDA species volume transfer");
        recordTransfer(kind, rows * n * sizeof(double));
    };
    Modes modes{};
    std::copy_n(basis.average, M, modes.average);
    if (w.basis != &basis) {
        w.table.upload(basis.coefficients.data(), basis.coefficients.size());
        w.basis = &basis;
    }
    std::size_t const planes = D * basis.nodes + (ST ? 2 * M + K : 0);
    w.gas.reserve(planes * n);
    copy(w.gas.data(), n, gas, pitch, planes, cudaMemcpyHostToDevice);
    // Limit the device scratch for partial densities, even for very large mixtures.
    std::size_t const stride = M + (ST ? K : 0);
    std::size_t const batch = std::max<std::size_t>(1, (1u << 20) / (n * stride));
    for (std::size_t s = 0; s < std::size_t(count); s += batch) {
        auto const species = std::min(batch, std::size_t(count) - s);
        auto const size = n * species;
        w.input.reserve(size * M);
        w.result.reserve(size * stride);
        auto* in = w.input.data();
        auto* out = w.result.data();
        copy(in, n, density + s * cells + first, cells, species, cudaMemcpyHostToDevice);
        copy(in + size, n, higher + s * (M - 1) * cells + first, cells, species * (M - 1),
            cudaMemcpyHostToDevice);
        int const blocks = int((size + 127) / 128);
        evaluate<D, P, ST><<<blocks, 128>>>(w.table.data(), modes, basis.nodes, scale,
            w.gas.data(), n, size, in, out, out + size * M);
        check(cudaGetLastError(), "CUDA species DG volume");
        auto const store = [&](Planes fields, int terms, double const* src) {
            copy(fields.mean + s * cells + first, cells, src, n, species, cudaMemcpyDeviceToHost);
            copy(fields.higher + s * (terms - 1) * cells + first, cells, src + size, n,
                species * (terms - 1), cudaMemcpyDeviceToHost);
        };
        store(update, M, out);
        if (ST)
            store(predictor, K, out + size * M);
    }
}

}    // namespace

void volume(VolumeBasis const& basis, double scale, double const* gas, std::size_t pitch,
    std::size_t first, std::size_t n, std::size_t cells, int species, double const* density,
    double const* higher, Planes update, Planes predictor) {
    static thread_local Workspace work;
    if (work.device != deviceIndex())
        work = Workspace{};
    auto const run = [&](auto kernel) {
        kernel(basis, scale, gas, pitch, first, n, cells, species, density, higher,
            update, predictor, work);
    };
#define SPECIES_DG(D, P) case 10 * D + P: \
    return run(basis.spaceTime ? launch<D, P, true> : launch<D, P, false>)
    switch (10 * basis.dimensions + basis.order) {
        SPECIES_DG(1, 2);
        SPECIES_DG(1, 3);
        SPECIES_DG(2, 2);
        SPECIES_DG(2, 3);
        SPECIES_DG(3, 2);
        SPECIES_DG(3, 3);
        default: throw std::invalid_argument("Unsupported CUDA species basis");
    }
#undef SPECIES_DG
}

}    // namespace astro_cuda::species_device
