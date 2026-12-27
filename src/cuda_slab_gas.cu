// Local slab projections for distributed periodic Euler-Poisson. Every
// sum has one writer and follows the same order as the host overlap loops.
#include <algorithm>
#include <climits>
#include <cstddef>
#include <memory>
#include <stdexcept>
#include <vector>

#include <cuda_runtime.h>

#include "cuda_common.cuh"
#include "cuda_slab_gas.hpp"

namespace astro_cuda {
namespace {

constexpr int threads = 128;
constexpr int tile = 4;

struct Geometry {
    int width, first, planes, bins;

    std::size_t cells() const {
        return std::size_t(planes) * width * width;
    }

    __device__ std::size_t index(int x, int y, int z) const {
        int const mask = width - 1;
        return (std::size_t(x - first + 1) * width + (y & mask)) * width + (z & mask);
    }
};

struct Packet {
    int row;
    std::size_t start;
};

__device__ int overlap(int a, int h, int b, int k) {
    return min((a + 1) * h, (b + 1) * k) - max(a * h, b * k);
}

// Reverse the interpolation stencil. Tile bins preserve patch order and
// contain plane indices only, never one entry per cell intersection.
__global__ void project(Geometry g, GasPlane const *rows, int const *bins,
    double const *means, double *density) {
    auto const p = std::size_t(blockIdx.x) * blockDim.x + threadIdx.x;
    int const w = g.width;
    int const i = int(p / (std::size_t(w) * w));
    if (i >= g.planes) return;
    int const j = int(p / w) & (w - 1), k = int(p) & (w - 1);
    int const bin = (i / tile * g.bins + j / tile) * g.bins + k / tile;
    int const x = i + g.first;
    double rho = 0.;
    for (int t = bins[bin]; t < bins[bin + 1]; ++t) {
        auto const &r = rows[bins[t]];
        int const n = r.n;
        int const dx = overlap(x, n, r.x, w);
        if (dx <= 0) continue;
        int const lo = max(j * n / w, r.y), hi = min(((j + 1) * n - 1) / w + 1, r.y + r.ny);
        int const l = max(k * n / w, r.z), u = min(((k + 1) * n - 1) / w + 1, r.z + r.nz);
        double const inverse = 1. / (double(n) * n * n);
        for (int y = lo; y < hi; ++y) {
            double const area = double(dx) * overlap(j, n, y, w);
            for (int z = l; z < u; ++z) {
                auto const cell = r.offset + std::size_t(y - r.y) * r.nz + (z - r.z);
                double const volume = area * overlap(k, n, z, w);
                rho += (means[cell] * inverse) * volume;
            }
        }
    }
    density[p] = rho;
}

// One thread per destination cell. If a hydro plane crosses an owner cut,
// the packet already holds the partial sum from all preceding slabs.
__global__ void interpolate(Geometry g, GasPlane const *rows, Packet const *order,
    double gradient, double inverse, double const *phi, double const *work, double *packet) {
    auto const line = order[blockIdx.x];
    auto const &r = rows[line.row];
    int const w = g.width, n = r.n;
    int const stride = work ? 5 : 4;
    auto const plane = std::size_t(w) * w;
    auto const cells = std::size_t(r.ny) * r.nz;
    for (std::size_t c = std::size_t(blockIdx.y) * blockDim.x + threadIdx.x; c < cells;
         c += std::size_t(gridDim.y) * blockDim.x) {
        auto *value = packet + (line.start + c) * stride;
        double sum[5]{};
        if (r.depth) {
            for (int d = 0; d < stride; ++d) sum[d] = value[d];
        }
        int const y = r.y + int(c / r.nz), z = r.z + int(c % r.nz);
        int const end = min(g.first + g.planes, ((r.x + 1) * w - 1) / n + 1);
        for (int i = max(g.first, r.x * w / n); i < end; ++i) {
            int const dx = overlap(r.x, w, i, n);
            for (int j = y * w / n; j * n < (y + 1) * w; ++j) {
                double const area = double(dx) * overlap(y, w, j, n);
                for (int k = z * w / n; k * n < (z + 1) * w; ++k) {
                    auto const p = g.index(i, j, k);
                    double const weight = area * overlap(z, w, k, n) * inverse;
                    sum[0] += weight * ((phi[p - plane] - phi[p + plane]) * gradient);
                    sum[1] += weight * ((phi[g.index(i, j - 1, k)] -
                        phi[g.index(i, j + 1, k)]) * gradient);
                    sum[2] += weight * ((phi[g.index(i, j, k - 1)] -
                        phi[g.index(i, j, k + 1)]) * gradient);
                    sum[3] += weight * phi[p];
                    if (work) sum[4] += weight * work[p - plane];
                }
            }
        }
        for (int d = 0; d < stride; ++d) value[d] = sum[d];
    }
}

__global__ void fieldWork(Geometry g, double mean, double scale, bool step, double const *phi,
    double *previous, double *defect, double *source) {
    auto const a = std::size_t(blockIdx.x) * blockDim.x + threadIdx.x;
    int const n = g.width;
    auto const plane = std::size_t(n) * n;
    int const i = int(a / plane) + g.first;
    if (i >= g.first + g.planes) return;
    int const j = int(a / n) & (n - 1), k = int(a) & (n - 1);
    auto const p = a + plane;
    double const lap = (phi[p - plane] + phi[p + plane]) +
        (phi[g.index(i, j - 1, k)] + phi[g.index(i, j + 1, k)]) +
        (phi[g.index(i, j, k - 1)] + phi[g.index(i, j, k + 1)]) - 6 * phi[p];
    double const residual = source[a] - mean - scale * lap;
    source[a] = step ? 0.5 * (previous[a] * residual - phi[p] * defect[a]) : 0.;
    previous[a] = phi[p];
    defect[a] = residual;
}

}    // namespace

struct SlabGas::Impl {
    Geometry g;
    Buffer<GasPlane> rows;
    Buffer<int> bins;
    Buffer<Packet> order;
    // Projection uses disjoint ranges for input means and output
    // density. Sampling reuses the whole workspace for replies.
    Buffer<double> packet;
    std::size_t cells = 0;
    struct Round {
        int start = 0, count = 0;
        std::size_t cells = 0;
    };
    std::vector<Round> rounds;

    Impl(int width, int first, int planes, std::vector<GasPlane> const &input)
      : g{width, first, planes, (width + tile - 1) / tile} {
        if (input.size() > INT_MAX) throw std::length_error("Too many CUDA gas planes");
        rows.upload(input.data(), input.size());
        for (auto const &r : input) {
            if (r.n <= 0 || r.n > INT_MAX / width)
                throw std::length_error("CUDA slab overlap exceeds index range");
            if (std::size_t(r.depth) >= rounds.size()) rounds.resize(r.depth + 1);
            ++rounds[r.depth].count;
        }
        std::vector<Packet> entries(input.size());
        int start = 0;
        for (auto &round : rounds) {
            round.start = start;
            start += round.count;
            round.count = 0;
        }
        for (int i = 0; i < int(input.size()); ++i) {
            auto const &r = input[i];
            auto &round = rounds[r.depth];
            entries[round.start + round.count++] = {i, round.cells};
            auto const size = std::size_t(r.ny) * r.nz;
            round.cells += size;
            cells += size;
        }
        order.upload(entries.data(), entries.size());

        // Index only tiles belonging to this locality. Each bin lists
        // the input planes in the same order as CPU deposition.
        int const m = g.bins;
        auto const total = std::size_t((planes + tile - 1) / tile) * m * m;
        if (total >= INT_MAX) throw std::length_error("Too many CUDA slab tiles");
        std::vector<int> offsets(total + 1);
        auto const visit = [&](auto const &add) {
            for (int p = 0; p < int(input.size()); ++p) {
                auto const &r = input[p];
                int const lo = std::max(0, r.x * width / r.n - first);
                int const hi = std::min(planes - 1, ((r.x + 1) * width - 1) / r.n - first);
                int const y1 = ((r.y + r.ny) * width - 1) / r.n / tile;
                int const z1 = ((r.z + r.nz) * width - 1) / r.n / tile;
                for (int x = lo / tile; x <= hi / tile; ++x)
                    for (int y = r.y * width / r.n / tile; y <= y1; ++y)
                        for (int z = r.z * width / r.n / tile; z <= z1; ++z)
                            add((x * m + y) * m + z, p);
            }
        };
        visit([&](int i, int) { ++offsets[i + 1]; });
        std::size_t size = offsets.size();
        for (int &offset : offsets) {
            size += offset;
            if (size > INT_MAX) throw std::length_error("Too many CUDA slab intersections");
            offset = int(size);
        }
        std::vector<int> list(offsets);
        list.resize(size);
        visit([&](int i, int p) { list[offsets[i]++] = p; });
        bins.upload(list.data(), list.size());
        std::size_t capacity = g.cells() + cells;
        for (auto const &round : rounds) capacity = std::max(capacity, 5 * round.cells);
        packet.reserve(capacity);
    }
};

SlabGas::SlabGas(int width, int first, int planes, std::vector<GasPlane> const &rows)
  : impl_(std::make_unique<Impl>(width, first, planes, rows)) {}

SlabGas::~SlabGas() = default;

std::size_t SlabGas::size() const { return impl_->cells; }

std::size_t SlabGas::size(std::size_t depth) const {
    return depth < impl_->rounds.size() ? impl_->rounds[depth].cells : 0;
}

void SlabGas::deposit(double const *means, double *density) {
    auto &s = *impl_;
    auto *input = s.packet.data() + s.g.cells();
    if (s.cells) {
        check(cudaMemcpy(input, means, s.cells * sizeof(double), cudaMemcpyHostToDevice),
            "Upload CUDA slab density means");
        recordTransfer(cudaMemcpyHostToDevice, s.cells * sizeof(double));
    }
    auto const blocks = unsigned((s.g.cells() + threads - 1) / threads);
    project<<<blocks, threads>>>(s.g, s.rows.data(), s.bins.data(), input, s.packet.data());
    check(cudaGetLastError(), "CUDA slab density projection");
    s.packet.download(density, s.g.cells());
}

void SlabGas::sample(std::size_t depth, double gradient, double const *potential,
    double const *residual, double *packet) {
    auto &s = *impl_;
    if (!size(depth)) return;
    auto const &round = s.rounds[depth];
    auto const n = round.cells * (residual ? 5 : 4);
    if (depth) s.packet.upload(packet, n);
    unsigned const y = unsigned(std::min<std::size_t>(65535,
        1 + (round.cells - 1) / round.count / threads));
    // Overlap volumes use the whole periodic grid, including planes on other owners.
    int const w = s.g.width;
    double const inverse = 1. / (double(w) * w * w);
    interpolate<<<dim3(round.count, y), threads>>>(s.g, s.rows.data(), s.order.data() + round.start,
        gradient, inverse, potential, residual, s.packet.data());
    check(cudaGetLastError(), "CUDA slab force and potential sampling");
    s.packet.download(packet, n);
}

struct SlabFieldWork::Impl {
    Buffer<double> previous, defect, source;
};

SlabFieldWork::SlabFieldWork() : impl_(std::make_unique<Impl>()) {}
SlabFieldWork::~SlabFieldWork() = default;

void SlabFieldWork::finish(int width, int planes, double mean, double scale, bool step,
    double const *potential, double const *density) {
    Geometry const g{width, 0, planes, 0};
    auto &s = *impl_;
    s.previous.reserve(g.cells());
    s.defect.reserve(g.cells());
    s.source.upload(density, g.cells());
    auto const blocks = unsigned((g.cells() + threads - 1) / threads);
    fieldWork<<<blocks, threads>>>(g, mean, scale, step, potential,
        s.previous.data(), s.defect.data(), s.source.data());
    check(cudaGetLastError(), "CUDA local slab field work");
}

double const *SlabFieldWork::data() const {
    return impl_->source.data();
}

}    // namespace astro_cuda
