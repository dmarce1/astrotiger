#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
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

// In compact periodic grids each coordinate occupies its own bit field.
// Wrap just the displaced field, ignoring carries into the other axes.
__device__ double periodicPair(double const *phi, unsigned p, unsigned delta, unsigned mask) {
    unsigned const base = p & ~mask;
    return phi[base | ((p - delta) & mask)] + phi[base | ((p + delta) & mask)];
}

template <unsigned radius>
__device__ double periodicShell(double const *phi, unsigned p, unsigned n) {
    unsigned const plane = n * n;
    return phi[(p - radius * plane) & (plane * n - 1)] +
        phi[(p + radius * plane) & (plane * n - 1)] +
        periodicPair(phi, p, radius * n, (n - 1) * n) + periodicPair(phi, p, radius, n - 1);
}

template <int order>
__global__ void smoothPeriodic(double *phi, double const *rhs, unsigned n, int shift, int color) {
    unsigned const t = (blockIdx.x * blockDim.x + threadIdx.x) * order;
    // row = i * n + j, so row mod order is j mod order.
    unsigned const row = t >> shift;
    unsigned const p = t + (((row >> shift) + row + color) & (order - 1));
    double s = periodicShell<1>(phi, p, n);
    if constexpr (order == 4)
        s = (16 * s - periodicShell<2>(phi, p, n)) * (1.0 / 12);
    phi[p] = (rhs[p] + s) * (1. / (order == 4 ? 7.5 : 6.));
}

template <int order>
void sweep(Grid g, int sweeps, bool reverse) {
    int const direction = reverse ? -1 : 1;
    int const first = reverse ? order - 1 : 0;
    if (g.n <= 8) {
        smooth<order, true><<<1, threads>>>(g, first, direction, order * sweeps);
        check(cudaGetLastError(), "gravity coarse smoother");
    } else {
        // Widths 16..1024 fill whole blocks and fit in 30 index bits.
        constexpr unsigned compactThreads = 128;
        bool const compact = g.periodic && g.halo == 0 && g.n <= 1024;
        unsigned const count = compact ? static_cast<unsigned>(cube(g.n) / (order * compactThreads))
                                       : blocks(cube(g.n) / order);
        for (int pass = 0; pass < sweeps * order; ++pass) {
            int const color = first + direction * (pass % order);
            if (compact)
                smoothPeriodic<order><<<count, compactThreads>>>(g.phi, g.rhs, g.n, g.shift, color);
            else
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
    __shared__ double upper[threads / 2];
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
    // Keep the original cross-warp pairs (128, 64, 32) before the
    // shuffle tree. A lane reads its own slot before reusing it. Later
    // strides write below the range read by the preceding stride.
    int const lane = threadIdx.x;
    if (lane >= threads / 2)
        upper[lane - threads / 2] = sum;
    __syncthreads();
    if (lane < threads / 2)
        sum += upper[lane];
    for (int stride = threads / 4; stride >= 32; stride /= 2) {
        if (lane >= stride && lane < 2 * stride)
            upper[lane] = sum;
        __syncthreads();
        if (lane < stride)
            sum += upper[lane + stride];
    }
    // All 32 lanes participate, including zero-filled tails.
    if (lane < 32) {
        for (int stride = 16; stride; stride /= 2)
            sum += __shfl_down_sync(0xffffffffu, sum, stride);
        if (lane == 0)
            partial[blockIdx.x] = sum;
    }
}

// A James screen reads the first one or two interior layers of every
// face. On upload include the entire exterior shell, assigning edges and
// corners to the first incident axis so Hermite interpolation retains them.
struct Plane {
    std::size_t offset, start, row, step;
    int rows, cols;

    __host__ __device__ Plane(int n, int halo, int plane, bool exterior) {
        int const face = plane / halo;
        int const depth = exterior ? -(plane % halo) : 1 + plane % halo;
        int const normal = face % 2 ? n + halo - depth : halo - 1 + depth;
        int const pad = exterior ? 0 : halo;
        std::size_t const pitch = n + 2 * halo;
        std::size_t const length = exterior ? pitch : n;
        rows = face < 2 ? int(length) : n;
        cols = face < 4 ? int(length) : n;
        row = face < 2 ? pitch : pitch * pitch;
        step = face < 4 ? 1 : pitch;
        if (face < 2) {
            start = (normal * pitch + pad) * pitch + pad;
            offset = plane * length * length;
        } else if (face < 4) {
            start = (halo * pitch + normal) * pitch + pad;
            offset = 2 * halo * length * length + (plane - 2 * halo) * length * n;
        } else {
            start = (halo * pitch + halo) * pitch + normal;
            offset = 2 * halo * length * (length + n) + std::size_t(plane - 4 * halo) * n * n;
        }
    }
};

template <bool upload>
__global__ void exchangePlanes(Grid fine, double *packed) {
    Plane const plane(fine.n, fine.halo, blockIdx.y, upload);
    auto const t = threadIndex();
    if (t >= std::size_t(plane.rows) * plane.cols)
        return;
    auto const p = plane.start + (t / plane.cols) * plane.row + (t % plane.cols) * plane.step;
    if constexpr (upload)
        fine.phi[p] = packed[plane.offset + t];
    else
        packed[plane.offset + t] = fine.phi[p];
}

}    // namespace

struct Gravity::Impl {
    int order;
    unsigned groups;
    Buffer<double> phi, rhs, coarse, partial;
    std::vector<Grid> levels;
    std::vector<double> packed;
    bool grounded = false;

    Impl(int n, int stencil, bool periodic)
      : order(stencil)
      , groups(std::min(blocks(cube(n)), 1024u))
      , phi(cube(periodic ? n : n + order))
      , rhs(cube(n))
      , partial(groups) {
        std::size_t cells = 0;
        int shift = 1;
        for (int m = n / 2; m >= 2; m /= 2) {
            cells += cube(m);
            ++shift;
        }
        levels.push_back({n, shift, order / 2, periodic, 0., phi.data(), rhs.data()});
        // The coarse hierarchy is idle during boundary exchange. Reserve
        // enough space upfront so the level pointers never become stale.
        auto const shell = periodic ? 0 : cube(n + order) - cube(n);
        coarse.reserve(std::max(2 * cells, shell));
        if (cells) {
            auto *p = coarse.data();
            for (int m = n / 2; m >= 2; m /= 2) {
                levels.push_back({m, --shift, 0, periodic, double(m - n) / (m + n), p, p + cube(m)});
                p += 2 * cube(m);
            }
        }
    }

    template <bool upload>
    void exchange(double *potential) {
        auto const fine = levels.front();
        int const n = fine.n, planes = 6 * fine.halo;
        std::size_t const side = upload ? n + order : n;
        std::size_t const count = upload ? cube(n + order) - cube(n) : planes * side * side;
        if (packed.empty())
            packed.resize(cube(n + order) - cube(n));
        dim3 const grid(blocks(side * side), planes);
        if constexpr (!upload) {
            exchangePlanes<false><<<grid, threads>>>(fine, coarse.data());
            check(cudaGetLastError(), "gravity screening faces");
            coarse.download(packed.data(), count);
        }
        for (int t = 0; t < planes; ++t) {
            Plane const plane(n, fine.halo, t, upload);
            for (int i = 0; i < plane.rows; ++i) {
                auto * const a = potential + plane.start + i * plane.row;
                auto * const b = packed.data() + plane.offset + std::size_t(i) * plane.cols;
                for (int j = 0; j < plane.cols; ++j) {
                    if constexpr (upload)
                        b[j] = a[j * plane.step];
                    else
                        a[j * plane.step] = b[j];
                }
            }
        }
        if constexpr (upload) {
            coarse.upload(packed.data(), count);
            exchangePlanes<true><<<grid, threads>>>(fine, coarse.data());
            check(cudaGetLastError(), "gravity boundary ghosts");
        }
    }

    template <int stencil>
    std::pair<int, double> run(double sourceNorm, double tolerance, int limit, bool symmetric) {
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
                return {pass, sourceNorm == 0. ? 0. : norm / sourceNorm};
            }
            if (!std::isfinite(norm))
                break;
        }
        throw std::runtime_error("Gravity multigrid did not converge");
    }
};

Gravity::Gravity(int width, int order, bool periodic) {
    // Grid::unpack uses shifts and masks. Prolongation launches one
    // thread per fine cell on a one-dimensional CUDA grid. Bound the
    // volume before multiplying dimensions or allocating padded levels.
    constexpr auto maxCells = std::size_t(std::numeric_limits<int>::max()) * threads;
    if ((order != 2 && order != 4) || width < order || (width & (width - 1)) != 0 ||
        std::size_t(width) > maxCells / width / width) {
        throw std::invalid_argument("Unsupported CUDA gravity width or stencil order");
    }
    impl_ = std::make_unique<Impl>(width, order, periodic);
}

Gravity::~Gravity() = default;

double *Gravity::periodicSource() {
    if (!impl_->levels.front().periodic || impl_->order != 2)
        throw std::logic_error("Expected second-order periodic gravity");
    return impl_->rhs.data();
}

double *Gravity::solvePeriodic(double sourceNorm, double tolerance, int cycles, double &residual) {
    auto &g = *impl_;
    auto &fine = g.levels.front();
    if (!fine.periodic || g.order != 2 || cycles <= 0 || !std::isfinite(sourceNorm))
        throw std::invalid_argument("Invalid resident periodic gravity solve");
    fine.halo = 0;
    check(cudaMemset(fine.phi, 0, sizeof(double) * cube(fine.n)), "gravity initial potential");
    residual = sourceNorm == 0 ? 0. : g.run<2>(sourceNorm, tolerance, cycles, true).second;
    return fine.phi;
}

std::pair<int, double> Gravity::solve(double *phi, double const *rhs, double sourceNorm,
    double tolerance, int maxCycles, int symmetricCycles) {
    return solvePass(Pass::supplied, phi, rhs, sourceNorm, tolerance, maxCycles, symmetricCycles);
}

std::pair<int, double> Gravity::solvePass(Pass pass, double *phi, double const *rhs,
    double sourceNorm, double tolerance, int maxCycles, int symmetricCycles) {
    auto &g = *impl_;
    auto &fine = g.levels.front();
    if (pass != Pass::supplied && fine.periodic != (pass == Pass::compactPeriodic))
        throw std::invalid_argument("Gravity pass does not match the boundary");
    if (pass == Pass::screened && !g.grounded)
        throw std::logic_error("James feedback requires a grounded gravity solve");
    g.grounded = false;
    // The legacy padded entry point can use a larger periodic allocation.
    fine.halo = pass == Pass::compactPeriodic ? 0 : g.order / 2;
    auto const size = cube(fine.n + 2 * fine.halo);
    g.phi.reserve(size);
    fine.phi = g.phi.data();
    if (pass != Pass::screened) {
        g.rhs.upload(rhs, cube(fine.n));
        if (pass == Pass::supplied && !fine.periodic)
            g.phi.upload(phi, size);
        else
            check(cudaMemset(g.phi.data(), 0, sizeof(double) * size), "gravity initial potential");
    }
    if (pass == Pass::exterior || pass == Pass::screened)
        g.exchange<true>(phi);

    int const limit = symmetricCycles ? symmetricCycles : maxCycles;
    auto const result = g.order == 4 ? g.run<4>(sourceNorm, tolerance, limit, symmetricCycles != 0)
                                     : g.run<2>(sourceNorm, tolerance, limit, symmetricCycles != 0);
    if (pass == Pass::grounded) {
        g.exchange<false>(phi);
        g.grounded = true;
    } else {
        g.phi.download(phi, size);
    }
    return result;
}

}    // namespace astro_cuda
