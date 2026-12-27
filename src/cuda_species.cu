// One lane per spatial or space-time quadrature node. Two passes over
// the species keep the working set independent of the mixture size.
#include <cmath>
#include <cstddef>
#include <memory>
#include <stdexcept>
#include <utility>

#include <cuda_runtime.h>

#include "cuda_common.cuh"
#include "cuda_species.hpp"

namespace astro_cuda::species_device {
namespace {

constexpr int threads = 128;

struct Inputs {
    int modes, faceModes, nodes, surface, width, count;
    std::size_t cells;
    double const *density, *higher, *reference, *evaluate, *project;

    __device__ double trace(double const* row, std::size_t cell, int s) const {
        double value = density[s * cells + cell] * row[0];
        auto const start = std::size_t(s) * (modes - 1);
        for (int m = 1; m < modes; ++m)
            value += higher[(start + m - 1) * cells + cell] * row[m * nodes];
        return value;
    }
};

// std::lerp for the nonnegative reference and [0,1] weights used by
// species::Blend, including cancellation at the positivity bound.
__device__ double blend(double a, double b, double weight) {
    if (a == 0 || b <= 0)
        return weight * b + (1 - weight) * a;
    if (weight == 1)
        return b;
    double const x = a + weight * (b - a);
    return b > a ? fmin(x, b) : fmax(x, b);
}

__global__ void split(Inputs u, std::size_t n, Face const* faces, double const* mass, double* out) {
    __shared__ double values[threads];
    int const lane = threadIdx.x % u.width;
    int const base = threadIdx.x - lane;
    auto const f = (std::size_t(blockIdx.x) * threads + threadIdx.x) / u.width;
    bool const active = f < n && lane < u.nodes;
    std::size_t cell = 0;
    double const* row = nullptr;
    double flux = 0, high = 0, low = 0, weight = 1;
    if (active) {
        for (int m = 0; m < u.faceModes; ++m)
            flux += mass[f * u.faceModes + m] * u.evaluate[m * u.nodes + lane];
        auto const face = faces[f];
        cell = flux > 0 ? face.left : face.right;
        int const side = face.boundary ? face.boundary : flux > 0 ? 1 : -1;
        int const edge = 2 * face.dim + (side > 0);
        row = u.evaluate + (u.faceModes + edge * u.modes) * u.nodes + lane;
        for (int s = 0; s < u.count; ++s) {
            double const ref = u.reference[s * u.cells + cell];
            double const q = u.trace(row, cell, s);
            high += q;
            low += ref;
            if (q < 0)
                weight = fmin(weight, ref / (ref - q));
        }
    }
    double const sum = blend(low, high, weight);
    // Each tile projects its nodal values in a fixed order. Even padded
    // lanes participate in both barriers so all tiles can reuse the strip.
    for (int s = 0; s < u.count; ++s) {
        if (active) {
            double const ref = u.reference[s * u.cells + cell];
            double const x = high > 0 && sum > 0 ?
                fmax(0., blend(ref, u.trace(row, cell, s), weight)) / sum : ref / low;
            values[threadIdx.x] = flux * x;
        }
        __syncthreads();
        if (f < n && lane < u.surface) {
            double integral = 0;
            for (int q = 0; q < u.nodes; ++q)
                integral += values[base + q] * u.project[lane * u.nodes + q];
            out[(f * u.count + s) * u.surface + lane] = integral;
        }
        __syncthreads();
    }
}

}    // namespace

struct FaceDevice::Storage {
    int device;
    FaceBasis const* basis = nullptr;
    Inputs input;
    Buffer<Face> faces;
    Buffer<double> operators, density, higher, reference, mass, result;
};

FaceDevice::FaceDevice() = default;
FaceDevice::~FaceDevice() = default;

void FaceDevice::prepare(FaceBasis const& basis, std::size_t cells, int species,
    double const* density, double const* higher, double const* reference) {
    if (basis.nodes > threads || basis.nodes < basis.surface || basis.surface < 1)
        throw std::invalid_argument("Unsupported CUDA species face quadrature");
    int const device = deviceIndex();
    auto w = std::move(storage_);
    if (!w || w->device != device) {
        w.reset();
        w = std::make_unique<Storage>();
        w->device = device;
    }
    // Every host instantiation supplies an immutable, static basis.
    if (w->basis != &basis) {
        w->operators.upload(basis.coefficients.data(), basis.coefficients.size());
        w->basis = &basis;
    }
    w->density.upload(density, cells * species);
    w->higher.upload(higher, cells * species * (basis.modes - 1));
    w->reference.upload(reference, cells * species);
    int width = 1;
    while (width < basis.nodes)
        width *= 2;
    auto const* table = w->operators.data();
    w->input = {basis.modes, basis.faceModes, basis.nodes, basis.surface, width, species, cells,
        w->density.data(), w->higher.data(), w->reference.data(), table,
        table + basis.coefficients.size() - basis.surface * basis.nodes};
    storage_ = std::move(w);
}

void FaceDevice::project(std::size_t count, Face const* faces, double const* mass, double* output) {
    auto& w = *storage_;
    auto const& u = w.input;
    w.faces.upload(faces, count);
    w.mass.upload(mass, count * u.faceModes);
    auto const size = count * u.count * u.surface;
    w.result.reserve(size);
    auto const blocks = unsigned((count * u.width + threads - 1) / threads);
    split<<<blocks, threads>>>(u, count, w.faces.data(), w.mass.data(), w.result.data());
    check(cudaGetLastError(), "CUDA species face flux");
    w.result.download(output, size);
}

}    // namespace astro_cuda::species_device
