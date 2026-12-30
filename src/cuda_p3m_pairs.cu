// Periodic P3M and TreePM. One thread gathers each target in a fixed order.
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <type_traits>

#include <cuda_runtime.h>
#include <math_constants.h>

#include "cuda_common.cuh"
#include "cuda_p3m_pairs.hpp"

namespace astro_cuda::p3m {
namespace {

struct Neighbor {
    int bin;
    double origin, shift;
};

__device__ Neighbor neighbor(PairGrid const &grid, int j, double x) {
    if (j >= 0 && j < grid.bins)
        return {j, x, 0.};
    int const image = j < 0 ? (j + 1) / grid.bins - 1 : j / grid.bins;
    // Shift the higher coordinate down for either orientation of a
    // seam pair so the two targets see exactly opposite displacements.
    double const offset = image * grid.length;
    return {j - image * grid.bins, image > 0 ? x - offset : x, image < 0 ? offset : 0.};
}

// Same finite-core series, shift and Gaussian complement as pairKernel.
__device__ void interaction(PairGrid const &grid, double r2, double &phi, double &force) {
    double const b = grid.refinement, c = grid.inverseSqrtPi;
    if (r2 < 1 / (b * b)) {
        double const t = .25 * r2;
        double const smooth = c * (1 - t * (1./3 - t * (1./10 - t * (1./42 -
            t * (1./216 - t / 1320)))));
        double const derivative = c * (1./6 - t * (1./10 - t * (1./28 - t * (1./108 -
            t * (1./528 - t / 3120)))));
        phi = .5 * b * (3 - b * b * r2) - smooth - grid.shift;
        force = b * b * b - derivative;
    } else {
        double const r = sqrt(r2);
        double const tail = erfc(.5 * r) / r;
        phi = tail - grid.shift;
        force = (tail + c * exp(-.25 * r2)) / r2;
    }
}

struct Accumulate {
    PairGrid const &grid;
    PairRow &result;

    __device__ bool operator()(double const *dx, double r2, double mass) const {
        double phi, force;
        interaction(grid, r2, phi, force);
        double const factor = grid.acceleration * force;
        for (int d = 0; d < 3; ++d) {
            if (fabs(dx[d]) < grid.small && dx[d] != 0.) {
                // Mass weighting can bring a tiny component back into
                // range. The NaN survives the rest of a tree walk.
                result.mass = CUDART_NAN;
                return false;
            }
            result.x[d] += mass * (factor * dx[d]);
        }
        result.mass -= mass * (grid.unit * phi);
        return true;
    }
};

__global__ void gatherNodes(PairGrid grid, treepm::Node const *nodes, PairRow const *sources,
    unsigned first, unsigned count, PairRow *out) {
    unsigned const thread = blockIdx.x * blockDim.x + threadIdx.x;
    if (thread >= count) return;
    unsigned const i = first + thread;
    PairRow result{};
    if (sources[i].mass >= 0.) {
        Accumulate add{grid, result};
        treepm::walk(nodes, sources, i, grid.length, grid.inverse, add);
    }
    out[thread] = result;
}

__global__ void gather(PairGrid grid, unsigned const *starts, PairRow const *sources,
    unsigned first, unsigned count, PairRow *out) {
    unsigned const thread = blockIdx.x * blockDim.x + threadIdx.x;
    if (thread >= count) return;
    unsigned const i = first + thread;
    auto const target = sources[i];
    PairRow result{};
    if (target.mass < 0.) {
        out[thread] = result;
        return;
    }
    Accumulate add{grid, result};
    int lo[3], hi[3];
    for (int d = 0; d < 3; ++d) {
        double const u = __dmul_rn(target.x[d], grid.scale);
        lo[d] = int(floor(u - grid.reach));
        hi[d] = int(floor(u + grid.reach));
    }
    for (int u = lo[0]; u <= hi[0]; ++u) {
        auto const x = neighbor(grid, u, target.x[0]);
        for (int v = lo[1]; v <= hi[1]; ++v) {
            auto const y = neighbor(grid, v, target.x[1]);
            unsigned const base = (unsigned(x.bin) * grid.bins + y.bin) * grid.bins;
            for (int w = lo[2]; w <= hi[2]; ++w) {
                auto const z = neighbor(grid, w, target.x[2]);
                unsigned const bin = base + z.bin;
                unsigned const end = starts[bin + 1];
                for (unsigned j = starts[bin]; j < end; ++j) {
                    if (i == j) continue;    // Exclude every image of this same particle.
                    auto const source = sources[j];
                    double const dx[] = {
                        (source.x[0] + x.shift - x.origin) * grid.inverse,
                        (source.x[1] + y.shift - y.origin) * grid.inverse,
                        (source.x[2] + z.shift - z.origin) * grid.inverse};
                    // Match the host cutoff predicate even when nvcc contracts
                    // arithmetic in the force calculation into FMAs.
                    double const r2 = __dmul_rn(dx[0], dx[0]) + __dmul_rn(dx[1], dx[1]) +
                        __dmul_rn(dx[2], dx[2]);
                    if (r2 >= grid.cutoff2) continue;
                    if (!add(dx, r2, fabs(source.mass))) {
                        out[thread] = result;
                        return;
                    }
                }
            }
        }
    }
    out[thread] = result;
}

template <class Index>
bool gatherRows(PairGrid grid, Index const *index, std::size_t entries, PairRow *rows,
    std::size_t count) {
    Buffer<Index> lookup;
    Buffer<PairRow> sources;
    lookup.upload(index, entries);
    sources.upload(rows, count);
    // Stage at most 4 MiB of results. All targets still see the entire
    // immutable local source list, including any remote halo particles.
    constexpr unsigned threads = 128;
    auto const capacity = std::min<std::size_t>(count, 1u << 17);
    Buffer<PairRow> results(capacity);
    for (std::size_t first = 0; first < count; first += capacity) {
        unsigned const size = unsigned(std::min(count - first, capacity));
        unsigned const blocks = (size + threads - 1) / threads;
        if constexpr (std::is_same_v<Index, treepm::Node>) {
            gatherNodes<<<blocks, threads>>>(grid, lookup.data(), sources.data(),
                unsigned(first), size, results.data());
            check(cudaGetLastError(), "CUDA TreePM particle gather");
        } else {
            gather<<<blocks, threads>>>(grid, lookup.data(), sources.data(),
                unsigned(first), size, results.data());
            check(cudaGetLastError(), "CUDA P3M particle gather");
        }
        results.download(rows + first, size);
        for (std::size_t j = first; j < first + size; ++j)
            if (!std::isfinite(rows[j].mass)) return false;
    }
    return true;
}

}    // namespace

bool gatherPairs(PairGrid grid, unsigned const *starts, std::size_t offsets, PairRow *rows,
    std::size_t count) {
    return gatherRows(grid, starts, offsets, rows, count);
}

bool gatherTree(PairGrid grid, treepm::Node const *nodes, std::size_t nodeCount,
    treepm::Body *rows, std::size_t count) {
    return gatherRows(grid, nodes, nodeCount, rows, count);
}

}    // namespace astro_cuda::p3m
