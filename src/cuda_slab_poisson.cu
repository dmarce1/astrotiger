// Periodic seven-point V-cycle on one contiguous slab per level. The
// collective driver owns all communication and selects the coarse owners.
#include <algorithm>
#include <cstddef>
#include <memory>
#include <vector>

#include <cuda_runtime.h>

#include "cuda_common.hpp"
#include "cuda_slab_poisson.hpp"

namespace astro_cuda {
namespace {

constexpr int threads = 256;

unsigned blocks(std::size_t size) {
    return unsigned((size + threads - 1) / threads);
}

__device__ std::size_t index() {
    return std::size_t(blockIdx.x) * blockDim.x + threadIdx.x;
}

struct Grid {
    int n, first, planes, shift;
    std::size_t plane;
    double *phi, *rhs;

    std::size_t cells() const { return planes * plane; }
    std::size_t padded() const { return planes ? (planes + 2) * plane : 0; }
    std::size_t face(int color) const {
        return color < 0 ? std::size_t(n) * (n / 2 + 2) : plane / 2;
    }

    // The x plane is relative to this slab. Only x has physical ghosts.
    __device__ std::size_t at(int i, int j, int k) const {
        return std::size_t(i + 1) * plane + std::size_t(j & (n - 1)) * n + (k & (n - 1));
    }

    __device__ double stencil(int i, int j, int k, std::size_t p) const {
        double const x = phi[p - plane] + phi[p + plane];
        double const y = phi[at(i, j - 1, k)] + phi[at(i, j + 1, k)];
        double const z = phi[at(i, j, k - 1)] + phi[at(i, j, k + 1)];
        return rhs[p - plane] + ((x + y) + z);
    }

    __device__ double defect(int i, int j, int k) const {
        auto const p = at(i, j, k);
        return stencil(i, j, k, p) - 6 * phi[p];
    }

    // Match the scalar row fold. The two periodic end terms scatter to
    // separate slots and must not be reassociated with their central rows.
    __device__ double row(int i, int j, int k) const {
        int const z = 2 * k;
        double const prev = z ? defect(i, j, z - 1) : 0.;
        double const next = z + 2 < n ? defect(i, j, z + 2) : 0.;
        return prev + 3 * (defect(i, j, z) + defect(i, j, z + 1)) + next;
    }
};

// A single block can advance all passes on an unsplit grid of width <= 8.
// For a local periodic boundary the updating lane also owns the ghost.
template <bool small>
__global__ void relax(Grid g, int firstColor, int passes) {
    auto const q = 2 * index();
    int const i = int(q >> (2 * g.shift));
    int const j = int(q >> g.shift) & (g.n - 1), pair = int(q & (g.n - 1));
    for (int pass = 0; pass < passes; ++pass) {
        if (i < g.planes) {
            int const k = pair + ((g.first + i + j + firstColor + pass) & 1);
            auto const p = g.at(i, j, k);
            double const value = g.stencil(i, j, k, p) * (1. / 6.);
            g.phi[p] = value;
            if (g.planes == g.n) {
                if (i == 0) g.phi[p + g.n * g.plane] = value;
                if (i + 1 == g.n) g.phi[p - g.n * g.plane] = value;
            }
        }
        if constexpr (small) __syncthreads();
    }
}

// Pack the low then high plane. At the receiver the neighbor's low
// face goes to the high ghost, and its high face to the low ghost.
template <bool sending>
__global__ void parity(Grid g, int color, double *packet) {
    auto const q = index();
    if (q >= g.plane) return;
    bool const high = q >= g.plane / 2;
    int const i = sending ? (high ? g.planes - 1 : 0) : (high ? -1 : g.planes);
    int const j = int(2 * q >> g.shift) & (g.n - 1);
    int const k = int((2 * q) & (g.n - 1)) + ((g.first + i + j + color) & 1);
    auto const p = g.at(i, j, k);
    // On a split width-two mesh each rank owns a single plane. Send
    // its color just once and use it for both of the opposite ghosts.
    if constexpr (sending) {
        if (!high || g.planes > 1) packet[q] = g.phi[p];
    } else {
        g.phi[p] = packet[g.planes == 1 ? q % (g.plane / 2) : q];
    }
}

__global__ void restrictFaces(Grid g, std::size_t face, double *packet) {
    auto const q = index();
    if (q >= 2 * face) return;
    int const m = g.n / 2;
    int const i = q < face ? 0 : g.planes - 1;
    int const j = int((q % face) / (m + 2)), k = int((q % face) % (m + 2));
    packet[q] = k == 0 ? g.defect(i, j, 0) :
        k == m + 1 ? g.defect(i, j, g.n - 1) : g.row(i, j, k - 1);
}

__global__ void restrictMean(Grid fine, double *out) {
    auto const p = index();
    int const shift = fine.shift - 1, mask = fine.n / 2 - 1;
    int const x = 2 * int(p >> (2 * shift));
    if (x >= fine.planes) return;
    int const y = 2 * (int(p >> shift) & mask), z = 2 * int(p & mask);
    double sum = 0;
    for (int i = x; i < x + 2; ++i)
        for (int j = y; j < y + 2; ++j)
            for (int k = z; k < z + 2; ++k)
                sum += fine.defect(i, j, k);
    out[p] = .5 * sum;
}

// Gather the adjoint in the host scatter order. A coarse coordinate u
// receives fine rows 2u-1 through 2u+2. Rotate those four indices into
// increasing global order when the stencil straddles a periodic seam.
__device__ int rotation(int u, int m) {
    return u == 0 ? 1 : u + 1 == m ? 3 : 0;
}

constexpr int tileX = 4, tileY = 4, tileZ = 8;
constexpr int tileThreads = tileX * tileY * tileZ;

__global__ void restrictAdjoint(Grid g, double const *faces, double *out) {
    constexpr int nx = 2 * tileX + 2, ny = 2 * tileY + 2;
    __shared__ double rows[nx * ny][tileZ], head[nx * ny], tail[nx * ny];
    int const m = g.n / 2, lane = threadIdx.x;
    int const x0 = blockIdx.z * tileX, y0 = blockIdx.y * tileY, z0 = blockIdx.x * tileZ;
    for (int t = lane; t < nx * ny * tileZ; t += tileThreads) {
        int const r = t / tileZ, s = t % tileZ, k = z0 + s;
        int i = 2 * x0 + r / ny - 1;
        if (i > g.planes || k >= m) continue;
        int const j = (2 * y0 + r % ny - 1) & (g.n - 1);
        if (g.planes == g.n) i &= g.n - 1;
        if (i == -1 || i == g.planes) {
            // Packets hold the high ghost first, just like parity().
            auto const *v = faces + std::size_t(j + (i == -1 ? g.n : 0)) * (m + 2);
            rows[r][s] = v[k + 1];
            if (k + 1 == m) head[r] = v[0];
            if (!k) tail[r] = v[m + 1];
        } else {
            rows[r][s] = g.row(i, j, k);
            if (k + 1 == m) head[r] = g.defect(i, j, 0);
            if (!k) tail[r] = g.defect(i, j, g.n - 1);
        }
    }
    __syncthreads();
    int const u = lane / (tileY * tileZ), v = lane / tileZ % tileY, s = lane % tileZ;
    int const x = x0 + u, y = y0 + v, z = z0 + s;
    if (x >= g.planes / 2 || y >= m || z >= m) return;
    int const rx = rotation(g.first / 2 + x, m), ry = rotation(y, m);
    double sum = 0;
    for (int a = 0; a < 4; ++a) {
        int const i = (a + rx) & 3;
        for (int b = 0; b < 4; ++b) {
            int const j = (b + ry) & 3;
            int const r = (2 * u + i) * ny + 2 * v + j;
            double const w = (i == 1 || i == 2 ? 3. : 1.) * (j == 1 || j == 2 ? 3. : 1.);
            if (z + 1 == m) sum += w * (head[r] * (1. / 128));
            sum += w * (rows[r][s] * (1. / 128));
            if (!z) sum += w * (tail[r] * (1. / 128));
        }
    }
    out[(std::size_t(x) * m + y) * m + z] = sum;
}

// Correct both fine ghost planes from the same padded coarse slice. Each
// thread updates two consecutive k positions, sharing the central xy term.
__global__ void interpolate(Grid g, double const *v) {
    auto const p = 2 * index();
    int const i = int(p >> (2 * g.shift)) - 1;
    if (i > g.planes) return;
    int const j = int(p >> g.shift) & (g.n - 1), k = int(p & (g.n - 1)) / 2;
    int const m = g.n / 2;
    int const a = (i + 2) / 2, b = (i & 1) ? a + 1 : a - 1;
    int const c = j / 2, d = (c + ((j & 1) ? 1 : -1)) & (m - 1);
    auto const xy = [&](int z) {
        auto const get = [&](int u, int w) {
            return v[(std::size_t(u) * m + w) * m + (z & (m - 1))];
        };
        return (9 * get(a, c) + 3 * (get(b, c) + get(a, d)) + get(b, d)) * (1. / 64);
    };
    double const middle = 3 * xy(k);
    g.phi[p] += middle + xy(k - 1);
    g.phi[p + 1] += middle + xy(k + 1);
}

}    // namespace

namespace {
__global__ void physicalField(double *phi, std::size_t size, double gauge, double units) {
    auto const p = index();
    if (p < size) phi[p] = (phi[p] - gauge) * units;
}

void upload(double *target, double const *source, std::size_t count) {
    auto const bytes = count * sizeof(double);
    check(cudaMemcpy(target, source, bytes, cudaMemcpyHostToDevice), "CUDA Poisson slab upload");
    recordTransfer(cudaMemcpyHostToDevice, bytes);
}

void download(double *target, double const *source, std::size_t count) {
    auto const bytes = count * sizeof(double);
    check(cudaMemcpy(target, source, bytes, cudaMemcpyDeviceToHost), "CUDA Poisson slab download");
    recordTransfer(cudaMemcpyDeviceToHost, bytes);
}
}    // namespace

struct SlabPoisson::Impl {
    std::vector<Grid> grids;
    Buffer<double> storage;
    double *scratch = nullptr, *faces = nullptr;

    Impl(Level const *levels, int count, std::size_t workspace) {
        std::size_t size = 0, packets = 0;
        grids.reserve(count);
        for (int i = 0; i < count; ++i) {
            auto const &l = levels[i];
            int shift = 0;
            for (int n = l.width; n > 1; n /= 2) ++shift;
            Grid const g{l.width, l.first, l.planes, shift, std::size_t(l.width) * l.width,
                nullptr, nullptr};
            grids.push_back(g);
            size += g.padded() + g.cells();
            if (g.planes && g.planes != g.n)
                packets = std::max(packets, g.n == 2 ? g.face(0) : 2 * g.face(-1));
        }
        if (!size) return;
        storage.reserve(size + workspace + packets);
        auto *next = storage.data();
        for (auto &g : grids) {
            if (!g.planes) continue;
            g.phi = next;
            next += g.padded();
            g.rhs = next;
            next += g.cells();
        }
        scratch = next;
        faces = next + workspace;
    }

    double *source(int depth, bool returning) const {
        return returning ? grids[depth + 1].phi : scratch;
    }
    double *target(int depth, bool returning) const {
        return returning ? scratch : grids[depth + 1].rhs;
    }
};

SlabPoisson::SlabPoisson(Level const *levels, int count, std::size_t workspace)
  : impl_(std::make_unique<Impl>(levels, count, workspace)) {}

SlabPoisson::~SlabPoisson() = default;

void SlabPoisson::begin(double const *source) {
    auto const &g = impl_->grids.front();
    if (!g.planes) return;
    if (source) upload(g.rhs, source, g.cells());
    check(cudaMemset(g.phi, 0, g.padded() * sizeof(double)), "CUDA Poisson slab reset");
}

void SlabPoisson::read(double *potential) const {
    auto const &g = impl_->grids.front();
    if (g.planes) download(potential, g.phi, g.padded());
}

void SlabPoisson::restore(double gauge, double units, double const *physical) {
    auto const &g = impl_->grids.front();
    if (!g.planes) return;
    if (physical) {
        upload(g.phi, physical, g.padded());
    } else {
        physicalField<<<blocks(g.padded()), threads>>>(g.phi, g.padded(), gauge, units);
        check(cudaGetLastError(), "CUDA Poisson slab gauge");
    }
}

double const *SlabPoisson::potential() const {
    return impl_->grids.front().phi;
}

void SlabPoisson::smooth(int depth, int color, int passes) {
    auto const &g = impl_->grids[depth];
    if (!g.planes) return;
    if (g.n <= 8) {
        relax<true><<<1, threads>>>(g, color, passes);
    } else {
        for (int p = 0; p < passes; ++p)
            relax<false><<<blocks(g.cells() / 2), threads>>>(g, (p + color) & 1, 1);
    }
    check(cudaGetLastError(), "CUDA Poisson slab smoother");
}

void SlabPoisson::pack(int depth, int color, double *left, double *right) {
    auto const &g = impl_->grids[depth];
    auto const size = g.face(color);
    auto *v = impl_->faces;
    if (color < 0)
        restrictFaces<<<blocks(2 * size), threads>>>(g, size, v);
    else
        parity<true><<<blocks(g.plane), threads>>>(g, color, v);
    check(cudaGetLastError(), "CUDA Poisson slab face packing");
    if (right) {
        download(left, v, size);
        download(right, v + size, size);
    } else {
        download(left, v, g.planes == 1 ? size : 2 * size);
    }
}

void SlabPoisson::unpack(int depth, int color, double const *left, double const *right) {
    auto const &g = impl_->grids[depth];
    auto const size = g.face(color);
    auto *v = impl_->faces;
    if (right) {
        upload(v, right, size);
        upload(v + size, left, size);
    } else {
        upload(v, left, g.planes == 1 ? size : 2 * size);
    }
    if (color >= 0) {
        parity<false><<<blocks(g.plane), threads>>>(g, color, v);
        check(cudaGetLastError(), "CUDA Poisson slab ghost update");
    }
}

void SlabPoisson::restrictSource(int depth, bool aligned, bool adjoint) {
    auto const &g = impl_->grids[depth];
    auto const &coarse = impl_->grids[depth + 1];
    if (coarse.planes)
        check(cudaMemset(coarse.phi, 0, coarse.padded() * sizeof(double)), "CUDA coarse reset");
    if (!g.planes) return;
    double *out = aligned ? coarse.rhs : impl_->scratch;
    if (adjoint) {
        int const m = g.n / 2;
        dim3 const tiles((m + tileZ - 1) / tileZ, (m + tileY - 1) / tileY,
            (g.planes / 2 + tileX - 1) / tileX);
        restrictAdjoint<<<tiles, tileThreads>>>(g, impl_->faces, out);
    } else {
        restrictMean<<<blocks(g.cells() / 8), threads>>>(g, out);
    }
    check(cudaGetLastError(), "CUDA Poisson slab restriction");
}

void SlabPoisson::prolong(int depth, bool aligned) {
    auto const &g = impl_->grids[depth];
    if (!g.planes) return;
    auto const *v = aligned ? impl_->grids[depth + 1].phi : impl_->scratch;
    interpolate<<<blocks(g.padded() / 2), threads>>>(g, v);
    check(cudaGetLastError(), "CUDA Poisson slab prolongation");
}

void SlabPoisson::send(int depth, bool returning, std::size_t offset, std::size_t size, double *out) {
    download(out, impl_->source(depth, returning) + offset, size);
}

void SlabPoisson::receive(int depth, bool returning, std::size_t offset, std::size_t size,
    double const *in) {
    upload(impl_->target(depth, returning) + offset, in, size);
}

void SlabPoisson::local(int depth, bool returning, std::size_t from, std::size_t to,
    std::size_t size) {
    check(cudaMemcpyAsync(impl_->target(depth, returning) + to, impl_->source(depth, returning) + from,
        size * sizeof(double), cudaMemcpyDeviceToDevice), "CUDA Poisson slab redistribution");
}

}    // namespace astro_cuda
