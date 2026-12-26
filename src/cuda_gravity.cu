#include <algorithm>
#include <cmath>
#include <cstddef>
#include <memory>
#include <stdexcept>
#include <utility>
#include <vector>

#include <cuda_runtime.h>

#include "cuda_common.cuh"
#include "cuda_gravity.hpp"

namespace astro_cuda {
namespace {

constexpr int threads = 256;

std::size_t cube(int n) {
    return std::size_t(n) * n * n;
}

unsigned blocks(std::size_t cells) {
    return static_cast<unsigned>((cells + threads - 1) / threads);
}

__device__ std::size_t threadIndex() {
    return std::size_t(blockIdx.x) * blockDim.x + threadIdx.x;
}

// Only the finest grid has a physical halo. Wrap periodic accesses in the
// stencil and evaluate coarse reflection from that cell's pre-update value.
// No halo copy, or separate synchronization, is needed between colors.
struct Grid {
    int n, shift, halo;
    bool periodic;
    double reflection;
    double *phi, *rhs;

    __device__ void unpack(std::size_t p, int &i, int &j, int &k) const {
        i = int(p >> (2 * shift));
        j = int(p >> shift) & (n - 1);
        k = int(p & (n - 1));
    }

    __device__ std::size_t cell(int i, int j, int k) const {
        return (std::size_t(i) * n + j) * n + k;
    }

    __device__ std::ptrdiff_t index(int i, int j, int k) const {
        int const pitch = n + 2 * halo;
        return ((std::ptrdiff_t(i) + halo) * pitch + j + halo) * pitch + k + halo;
    }

    template <int radius>
    __device__ double pair(std::ptrdiff_t p, int x, std::ptrdiff_t stride) const {
        if (periodic) {
            int const lo = x < radius ? n - radius : -radius;
            int const hi = x + radius >= n ? radius - n : radius;
            return phi[p + lo * stride] + phi[p + hi * stride];
        }
        if (halo == 0) {
            // All coarse levels have radius one.
            return (x == 0 ? reflection * phi[p] : phi[p - stride]) +
                (x == n - 1 ? reflection * phi[p] : phi[p + stride]);
        }
        return phi[p - radius * stride] + phi[p + radius * stride];
    }

    template <int radius>
    __device__ double shell(std::ptrdiff_t p, int i, int j, int k) const {
        std::ptrdiff_t const pitch = n + 2 * halo;
        return pair<radius>(p, i, pitch * pitch) + pair<radius>(p, j, pitch) +
            pair<radius>(p, k, 1);
    }

    template <int order>
    __device__ double numerator(std::ptrdiff_t p, int i, int j, int k) const {
        double s = shell<1>(p, i, j, k);
        if constexpr (order == 4) {
            s = (16 * s - shell<2>(p, i, j, k)) * (1.0 / 12);
        }
        return rhs[cell(i, j, k)] + s;
    }

    template <int order>
    __device__ double residual(int i, int j, int k) const {
        auto const p = index(i, j, k);
        return numerator<order>(p, i, j, k) - (order == 4 ? 7.5 : 6.) * phi[p];
    }
};

// One thread per member of a color. Use kernel boundaries for global
// ordering, but keep all passes in one block on grids of width <= 8.
template <int order, bool small>
__global__ void smooth(Grid g, int first, int direction, int passes) {
    auto const t = threadIndex() * order;
    int i, j, start;
    g.unpack(t, i, j, start);
    for (int pass = 0; pass < passes; ++pass) {
        if (i < g.n) {
            int const color = first + direction * pass;
            int const k = start + ((i + j + color) & (order - 1));
            auto const p = g.index(i, j, k);
            g.phi[p] = g.numerator<order>(p, i, j, k) * (1. / (order == 4 ? 7.5 : 6.));
        }
        if constexpr (small)
            __syncthreads();
    }
}

template <int order>
void sweep(Grid g, int sweeps, bool reverse) {
    int const direction = reverse ? -1 : 1;
    int const first = reverse ? order - 1 : 0;
    if (g.n <= 8) {
        smooth<order, true><<<1, threads>>>(g, first, direction, order * sweeps);
        check(cudaGetLastError(), "gravity coarse smoother");
    } else {
        auto const count = blocks(cube(g.n) / order);
        for (int pass = 0; pass < sweeps * order; ++pass) {
            int const color = first + direction * (pass % order);
            smooth<order, false><<<count, threads>>>(g, color, 0, 1);
            check(cudaGetLastError(), "gravity smoother");
        }
    }
}

// The scaled coarse source is four times the mean of the eight defects.
// Clear the initial coarse correction while assigning each coarse cell.
template <int order>
__global__ void restrictMean(Grid fine, Grid coarse) {
    int i, j, k;
    auto const p = threadIndex();
    coarse.unpack(p, i, j, k);
    if (i >= coarse.n)
        return;
    double sum = 0;
    for (int x = 2 * i; x < 2 * i + 2; ++x)
        for (int y = 2 * j; y < 2 * j + 2; ++y)
            for (int z = 2 * k; z < 2 * k + 2; ++z)
                sum += fine.residual<order>(x, y, z);
    coarse.rhs[p] = 0.5 * sum;
    coarse.phi[p] = 0;
}

// Map one virtual ghost back to its owner. In the transpose transfer the
// exterior fine residual receives the *coarse* reflection coefficient.
__device__ int mapGhost(int x, int n, Grid coarse, double &weight) {
    if (coarse.periodic)
        return x & (n - 1);
    if (x < 0 || x >= n) {
        weight *= coarse.reflection;
        return x < 0 ? 0 : n - 1;
    }
    return x;
}

constexpr int tileX = 4, tileY = 4, tileZ = 8;

// Gather the adjoint [1,3,3,1]^3 stencil from a shared fine defect tile.
// This avoids both atomic scatters and a separate full-size defect volume.
template <int order>
__global__ void restrictAdjoint(Grid fine, Grid coarse) {
    constexpr int nx = 2 * tileX + 2, ny = 2 * tileY + 2, nz = 2 * tileZ + 2;
    __shared__ double r[nx][ny][nz];
    int const i0 = blockIdx.z * tileX, j0 = blockIdx.y * tileY, k0 = blockIdx.x * tileZ;
    int const lane = threadIdx.x;
    for (int q = lane; q < nx * ny * nz; q += tileX * tileY * tileZ) {
        int const a = q / (ny * nz), b = q / nz % ny, c = q % nz;
        int const x = 2 * i0 + a - 1, y = 2 * j0 + b - 1, z = 2 * k0 + c - 1;
        if (x <= fine.n && y <= fine.n && z <= fine.n) {
            double w = 1;
            int const i = mapGhost(x, fine.n, coarse, w);
            int const j = mapGhost(y, fine.n, coarse, w);
            int const k = mapGhost(z, fine.n, coarse, w);
            r[a][b][c] = w * fine.residual<order>(i, j, k);
        }
    }
    __syncthreads();
    int const u = lane / (tileY * tileZ), v = lane / tileZ % tileY, t = lane % tileZ;
    int const i = i0 + u, j = j0 + v, k = k0 + t;
    if (i >= coarse.n || j >= coarse.n || k >= coarse.n)
        return;
    double sum = 0;
    for (int a = 0; a < 4; ++a) {
        double row = 0;
        for (int b = 0; b < 4; ++b) {
            double const *s = &r[2 * u + a][2 * v + b][2 * t];
            row += (b == 1 || b == 2 ? 3. : 1.) * (s[0] + 3 * (s[1] + s[2]) + s[3]);
        }
        sum += (a == 1 || a == 2 ? 3. : 1.) * row;
    }
    auto const p = coarse.cell(i, j, k);
    coarse.rhs[p] = sum * (1. / 128);
    coarse.phi[p] = 0;
}

__global__ void prolong(Grid fine, Grid coarse) {
    int i, j, k;
    fine.unpack(threadIndex(), i, j, k);
    if (i >= fine.n)
        return;
    int const a = i / 2, b = j / 2, c = k / 2;
    double wx = 1, wy = 1, wz = 1;
    int const x = mapGhost(a + ((i & 1) ? 1 : -1), coarse.n, coarse, wx);
    int const y = mapGhost(b + ((j & 1) ? 1 : -1), coarse.n, coarse, wy);
    int const z = mapGhost(c + ((k & 1) ? 1 : -1), coarse.n, coarse, wz);
    auto const xy = [&](int l) {
        double const *v = coarse.phi;
        return 9 * v[coarse.cell(a, b, l)] +
            3 * (wx * v[coarse.cell(x, b, l)] + wy * v[coarse.cell(a, y, l)]) +
            wx * wy * v[coarse.cell(x, y, l)];
    };
    fine.phi[fine.index(i, j, k)] += (3 * xy(c) + wz * xy(z)) * (1. / 64);
}

template <int order>
void cycle(Grid const *levels, bool symmetric) {
    auto const grid = levels[0];
    if (grid.n == 2) {
        sweep<order>(grid, symmetric ? 8 : 16, false);
        if (symmetric)
            sweep<order>(grid, 8, true);
        return;
    }
    sweep<order>(grid, 2, false);
    auto const coarse = levels[1];
    if (symmetric) {
        int const m = coarse.n;
        dim3 const tiles((m + tileZ - 1) / tileZ, (m + tileY - 1) / tileY, (m + tileX - 1) / tileX);
        restrictAdjoint<order><<<tiles, tileX * tileY * tileZ>>>(grid, coarse);
    } else {
        restrictMean<order><<<blocks(cube(coarse.n)), threads>>>(grid, coarse);
    }
    check(cudaGetLastError(), "gravity restriction");
    cycle<2>(levels + 1, symmetric);
    prolong<<<blocks(cube(grid.n)), threads>>>(grid, coarse);
    check(cudaGetLastError(), "gravity prolongation");
    sweep<order>(grid, 2, symmetric);
}

// Fixed reduction tree for deterministic convergence checks. The final pass
// (order == 0) reduces the block totals in place using a single block.
template <int order>
__global__ void sumSquares(Grid g, std::size_t count, double *partial) {
    __shared__ double sums[threads];
    double sum = 0;
    for (auto p = threadIndex(); p < count; p += std::size_t(gridDim.x) * threads) {
        if constexpr (order == 0) {
            sum += partial[p];
        } else {
            int i, j, k;
            g.unpack(p, i, j, k);
            double const value = g.residual<order>(i, j, k);
            sum += value * value;
        }
    }
    int const lane = threadIdx.x;
    sums[lane] = sum;
    __syncthreads();
    for (int stride = threads / 2; stride > 0; stride /= 2) {
        if (lane < stride)
            sums[lane] += sums[lane + stride];
        __syncthreads();
    }
    if (lane == 0)
        partial[blockIdx.x] = sums[0];
}

}    // namespace

struct Gravity::Impl {
    int order;
    unsigned groups;
    Buffer<double> phi, rhs, coarse, partial;
    std::vector<Grid> levels;

    Impl(int n, int stencil, bool periodic)
      : order(stencil)
      , groups(std::min(blocks(cube(n)), 1024u))
      , phi(cube(n + order))
      , rhs(cube(n))
      , partial(groups) {
        std::size_t cells = 0;
        int shift = 1;
        for (int m = n / 2; m >= 2; m /= 2) {
            cells += cube(m);
            ++shift;
        }
        levels.push_back({n, shift, order / 2, periodic, 0., phi.data(), rhs.data()});
        if (cells) {
            coarse.reserve(2 * cells);
            auto *p = coarse.data();
            for (int m = n / 2; m >= 2; m /= 2) {
                levels.push_back({m, --shift, 0, periodic, double(m - n) / (m + n), p, p + cube(m)});
                p += 2 * cube(m);
            }
        }
    }

    template <int stencil>
    std::pair<int, double> run(double *potential, double sourceNorm, double tolerance, int limit,
        bool symmetric) {
        auto const fine = levels.front();
        for (int pass = 1; pass <= limit; ++pass) {
            cycle<stencil>(levels.data(), symmetric);
            if (symmetric && pass != limit)
                continue;
            sumSquares<stencil><<<groups, threads>>>(fine, cube(fine.n), partial.data());
            check(cudaGetLastError(), "gravity residual");
            sumSquares<0><<<1, threads>>>(fine, groups, partial.data());
            check(cudaGetLastError(), "gravity norm");
            double norm2;
            partial.download(&norm2, 1);
            double const norm = std::sqrt(norm2);
            if (norm <= tolerance * sourceNorm) {
                phi.download(potential, cube(fine.n + order));
                return {pass, norm / sourceNorm};
            }
            if (!std::isfinite(norm))
                break;
        }
        throw std::runtime_error("Gravity multigrid did not converge");
    }
};

Gravity::Gravity(int width, int order, bool periodic)
  : impl_(std::make_unique<Impl>(width, order, periodic)) {}

Gravity::~Gravity() = default;

std::pair<int, double> Gravity::solve(double *phi, double const *rhs, double sourceNorm,
    double tolerance, int maxCycles, int symmetricCycles) {
    auto &g = *impl_;
    auto const fine = g.levels.front();
    auto const size = cube(fine.n + g.order);
    g.rhs.upload(rhs, cube(fine.n));
    if (fine.periodic) {
        check(cudaMemset(g.phi.data(), 0, sizeof(double) * size), "gravity initial potential");
    } else {
        // Preserve both the exterior potential and the warm start for James.
        g.phi.upload(phi, size);
    }
    int const limit = symmetricCycles ? symmetricCycles : maxCycles;
    return g.order == 4 ? g.run<4>(phi, sourceNorm, tolerance, limit, symmetricCycles != 0)
                        : g.run<2>(phi, sourceNorm, tolerance, limit, symmetricCycles != 0);
}

}    // namespace astro_cuda
