// Device operations on volume-integrated rows. Both rows of an interior
// face read the same conductance. No floating-point scatter or atomic sum.
#pragma once

#include <cmath>
#include <cstddef>

#include <cuda_runtime.h>

#include "fld_graph.hpp"
#include "fld_limiter.hpp"

namespace fld::gpu {

using detail::Index;
constexpr unsigned threads = 256;

inline unsigned blocks(std::size_t count) {
    return static_cast<unsigned>((count + threads - 1) / threads);
}

struct Link {
    Index neighbor, face;
};

struct Matrix {
    Index size;
    Index const *begin;
    Link const *links;
    double *weight, *mass, *inverse, *rhs, *phi, *work;

    __device__ double defect(Index i, double const *v) const {
        double r = rhs[i] - mass[i] * v[i];
        for (Index k = begin[i]; k < begin[i + 1]; ++k) {
            auto const entry = links[k];
            // External weights are already included in the block mass.
            if (entry.neighbor < size)
                r -= weight[entry.face] * (v[i] - v[entry.neighbor]);
        }
        return r;
    }
};

struct Faces {
    Index count;
    uint2 const *cells;
    unsigned char const *axis;
    detail::Width const *side;
};

struct Band {
    double *data;
    std::size_t stride;

    __device__ double &operator[](Index i) const { return data[stride * i]; }
};

__global__ void slopes(Matrix a, Faces faces, double const *x, double *grad) {
    Index const i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= a.size) return;
    double g[3]{};
    double const ha = faces.side[i];
    for (Index k = a.begin[i]; k < a.begin[i + 1]; ++k) {
        auto const entry = a.links[k];
        auto const cell = faces.cells[entry.face];
        int const axis = faces.axis[entry.face];
        double const diff = axis < 3 ? x[cell.y] - x[cell.x] : x[cell.x] - x[cell.y];
        double const hb = faces.side[entry.neighbor];
        double const h = fmin(ha, hb);
        g[axis % 3] += (h * h * diff / (ha + hb)) / (ha * ha);
    }
    for (int d = 0; d < 3; ++d)
        grad[3ull * i + d] = g[d];
}

__global__ void conductance(Faces faces, double const *x, double const *grad, double *weight,
    double dx, double courant, double cap, double chi, double const *spatial) {
    Index const f = blockIdx.x * blockDim.x + threadIdx.x;
    if (f >= faces.count) return;
    auto const cell = faces.cells[f];
    Index const i = cell.x, j = cell.y;
    int const axis = faces.axis[f];
    double const hi = faces.side[i], hj = faces.side[j];
    double const distance = .5 * (hi + hj);
    double const h = fmin(hi, hj);
    double const normal = x[j] - x[i];
    int const p = (axis + 1) % 3, q = (axis + 2) % 3;
    double const y = .5 * distance * (grad[3ull * i + p] + grad[3ull * j + p]);
    double const z = .5 * distance * (grad[3ull * i + q] + grad[3ull * j + q]);
    double const jump = sqrt(normal * normal + y * y + z * z);
    double const opacity = spatial ? .5 * spatial[i] + .5 * spatial[j] : chi;
    double const path = detail::diffusivity(.5 * (x[i] + x[j]), jump, opacity * (dx * distance));
    weight[f] = courant * h * h * fmin(path, cap);
}

__global__ void limitFlux(Faces faces, double const *x, double *weight, double courant, int *changed) {
    Index const f = blockIdx.x * blockDim.x + threadIdx.x;
    if (f >= faces.count) return;
    auto const cell = faces.cells[f];
    Index const i = cell.x, j = cell.y;
    double const h = fmin(double(faces.side[i]), double(faces.side[j]));
    double const safe = .5 * courant * h * h;
    if (weight[f] > safe && weight[f] * fabs(x[i] - x[j]) > safe * (x[i] + x[j])) {
        weight[f] = safe;
        atomicOr(changed, 1);
    }
}

__global__ void prepare(Matrix a, detail::Width const *side) {
    Index const i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= a.size) return;
    double mass = side ? detail::cellVolume(side[i]) : a.mass[i];
    double local = 0;
    for (Index k = a.begin[i]; k < a.begin[i + 1]; ++k) {
        auto const entry = a.links[k];
        double const w = a.weight[entry.face];
        if (entry.neighbor < a.size)
            local += w;
        else
            mass += w;
    }
    a.mass[i] = mass;
    a.inverse[i] = (2. / 3) / (mass + local);
}

// Transfer rows are the inverse of the CPU parent/face maps. Each parent
// reads its children in their original order, including on non-dyadic grids.
__global__ void restrictSum(Index count, Index const *begin, Index const *children,
    double const *values, double *out) {
    Index const i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= count) return;
    double sum = 0;
    for (Index k = begin[i]; k < begin[i + 1]; ++k)
        sum += values[children[k]];
    out[i] = sum;
}

__global__ void jacobi(Matrix a, double const *source, double *out) {
    Index const i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= a.size) return;
    // All down sweeps start from zero, so skip one matrix application.
    out[i] = source ? fma(a.inverse[i], a.defect(i, source), source[i]) : a.inverse[i] * a.rhs[i];
}

__global__ void defect(Matrix a) {
    Index const i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i < a.size) a.work[i] = a.defect(i, a.phi);
}

__global__ void correct(Matrix a, Index const *parent, double const *coarse) {
    Index const i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i < a.size) a.phi[i] += coarse[parent[i]];
}

__global__ void bottom(Matrix a) {
    a.phi[0] = a.rhs[0] / a.mass[0];
}

// The Krylov operator, unlike the preconditioner, reads remote unknowns.
template <bool residual>
__global__ void apply(Matrix a, detail::Width const *side, double const *v, double *out,
    Band energy, double peak) {
    Index const i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= a.size) return;
    double const volume = detail::cellVolume(side[i]);
    double value = volume * v[i];
    for (Index k = a.begin[i]; k < a.begin[i + 1]; ++k) {
        auto const entry = a.links[k];
        value += a.weight[entry.face] * (v[i] - v[entry.neighbor]);
    }
    out[i] = residual ? volume * (energy[i] / peak) - value : value;
}

__global__ void directionStep(Matrix a, double *p, double beta) {
    Index const i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i < a.size)
        p[i] = beta == 0 ? a.phi[i] : fma(beta, p[i], a.phi[i]);
}

__global__ void update(Matrix a, double *x, double const *p, double const *product, double alpha) {
    Index const i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i < a.size) {
        x[i] = fma(alpha, p[i], x[i]);
        a.rhs[i] = fma(-alpha, product[i], a.rhs[i]);
    }
}

__global__ void normalize(Index n, double *x, double factor) {
    Index const i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i < n) x[i] = factor * fmax(0., x[i]);
}

__global__ void commit(Index n, Band energy, double const *x, double peak) {
    Index const i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i < n) energy[i] = peak * x[i];
}

template <bool pack>
__global__ void transfer(Index n, Index const *map, int fields, double *values, double *wire) {
    Index const i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= n) return;
    for (int d = 0; d < fields; ++d) {
        auto &cell = values[std::size_t(map[i]) * fields + d];
        auto &slot = wire[std::size_t(i) * fields + d];
        if (pack)
            slot = cell;
        else
            cell = slot;
    }
}

}    // namespace fld::gpu
