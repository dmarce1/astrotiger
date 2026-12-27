// One lane per spatial or space-time quadrature node. Two passes over
// the species keep the working set independent of the mixture size.
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <memory>
#include <stdexcept>
#include <utility>
#include <vector>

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

__global__ void split(Inputs u, std::size_t n, Face const* faces, double const* mass,
    double* out, FaceOutput update) {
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
            // Internal and upper faces own the outgoing slot. A physical
            // lower face owns a separate strip. Each slot has one writer.
            if (!lane)
                update.transfers[s * update.stride + faces[f].slot] += update.weight * integral;
        }
        __syncthreads();
    }
}

// Each cell owns an ordered chain of incident face sides. A self-periodic
// face visits both sides of the same cell, in positive then negative order.
struct Row {
    std::size_t cell;
    int first;
};

__global__ void lift(std::size_t count, Row const* rows, Face const* faces,
    FaceLift const* table, double const* flux, int modes, Inputs u, FaceOutput out) {
    auto const index = std::size_t(blockIdx.x) * blockDim.x + threadIdx.x;
    // Adjacent threads write adjacent cells of a single output plane.
    if (index >= count * modes * u.count) return;
    auto const row = rows[index % count];
    int const m = (index / count) % modes;
    auto const s = (index / count) / modes;
    double& result = m == 0 ? out.density[s * u.cells + row.cell] :
        out.higher[(s * (modes - 1) + m - 1) * u.cells + row.cell];
    double value = result;
    for (int j = row.first; j >= 0;) {
        int const f = j / 2, side = j % 2;
        auto const& face = faces[f];
        auto const op = table[(2 * face.dim + side) * modes + m];
        double const v = flux[(std::size_t(f) * u.count + s) * u.surface + op.mode];
        value += (side ? -out.scale : out.scale) * (op.factor * v);
        j = face.next[side];
    }
    result = value;
}

}    // namespace

struct FaceDevice::Storage {
    int device;
    FaceBasis const* basis = nullptr;
    Buffer<Face> faces;
    Buffer<FaceLift> liftTable;
    Buffer<Row> rows;
    Buffer<double> operators, density, higher, reference, mass, result;
    Buffer<double> means, modes, transfers;
    std::vector<Row> active;
    std::vector<int> positions;

    // Reverse insertion preserves the serial record order. Only stage
    // touched rows, even when a large grid requires many small batches.
    void chain(Face* batch, int count) {
        active.clear();
        auto const prepend = [&](std::size_t cell, int f, int side) {
            int& pos = positions[cell];
            if (std::size_t(pos) >= active.size() || active[pos].cell != cell) {
                pos = int(active.size());
                active.push_back({cell, -1});
            }
            batch[f].next[side] = active[pos].first;
            active[pos].first = 2 * f + side;
        };
        for (int f = count; f-- > 0;) {
            auto const& face = batch[f];
            if (face.boundary <= 0) prepend(face.right, f, 0);
            if (face.boundary >= 0) prepend(face.left, f, 1);
        }
        rows.upload(active.data(), active.size());
    }
};

FaceDevice::FaceDevice() = default;
FaceDevice::~FaceDevice() = default;

void FaceDevice::apply(FaceBasis const& basis, std::size_t cells, int species,
    double const* density, double const* higher, double const* reference,
    std::size_t count, Face* faces, double const* mass, FaceOutput out) {
    if (!count) return;
    if (basis.nodes > threads || basis.nodes < basis.surface || basis.surface < 1)
        throw std::invalid_argument("Unsupported CUDA species face quadrature");
    int const device = deviceIndex();
    if (!storage_ || storage_->device != device) {
        storage_ = std::make_unique<Storage>();
        storage_->device = device;
    }
    auto& w = *storage_;
    // Every host instantiation supplies an immutable, static basis.
    if (w.basis != &basis) {
        w.basis = nullptr;
        w.operators.upload(basis.coefficients.data(), basis.coefficients.size());
        w.liftTable.upload(basis.lift.data(), basis.lift.size());
        w.basis = &basis;
    }
    auto const size = cells * species;
    w.density.upload(density, size);
    w.higher.upload(higher, size * (basis.modes - 1));
    w.reference.upload(reference, size);
    int width = 1;
    while (width < basis.nodes)
        width *= 2;
    auto const* table = w.operators.data();
    Inputs const u{basis.modes, basis.faceModes, basis.nodes, basis.surface, width, species, cells,
        w.density.data(), w.higher.data(), w.reference.data(), table,
        table + basis.coefficients.size() - basis.surface * basis.nodes};
    // Keep the volume increment and accumulated transfers live across
    // batches. A patch may already have nonzero exterior contributions.
    auto const higherSize = size * (basis.spatial - 1);
    w.means.upload(out.density, size);
    w.modes.upload(out.higher, higherSize);
    w.transfers.upload(out.transfers, out.stride * species);
    FaceOutput const update{w.means.data(), w.modes.data(), w.transfers.data(),
        out.stride, out.scale, out.weight};

    // Limit the projected face scratch to 8 MiB or one whole face.
    auto const stride = std::size_t(species) * u.surface;
    auto const batch = std::min(count, std::max<std::size_t>(1, (1u << 20) / stride));
    w.result.reserve(batch * stride);
    w.active.reserve(std::min(cells, 2 * batch));
    w.positions.resize(cells);
    for (std::size_t first = 0; first < count; first += batch) {
        auto const n = std::min(batch, count - first);
        w.chain(faces + first, int(n));
        w.faces.upload(faces + first, n);
        w.mass.upload(mass + first * u.faceModes, n * u.faceModes);
        auto const blocks = unsigned((n * width + threads - 1) / threads);
        split<<<blocks, threads>>>(u, n, w.faces.data(), w.mass.data(), w.result.data(), update);
        check(cudaGetLastError(), "CUDA species face flux");
        auto const entries = w.active.size() * basis.spatial * species;
        auto const groups = unsigned((entries + threads - 1) / threads);
        lift<<<groups, threads>>>(w.active.size(), w.rows.data(), w.faces.data(),
            w.liftTable.data(), w.result.data(), basis.spatial, u, update);
        check(cudaGetLastError(), "CUDA species face lift");
    }
    w.means.download(out.density, size);
    w.modes.download(out.higher, higherSize);
    w.transfers.download(out.transfers, out.stride * species);
}

}    // namespace astro_cuda::species_device
