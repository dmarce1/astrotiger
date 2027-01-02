#include <algorithm>
#include <cfloat>
#include <cmath>
#include <cstddef>
#include <memory>
#include <stdexcept>

#include <cuda_runtime.h>

#include "cuda_common.hpp"
#include "cuda_species_positivity.hpp"
#include "species_transport.hpp"

namespace astro_cuda::species_device::positivity {
namespace {

namespace transport = ::species::transport;

using std::size_t;
constexpr unsigned threads = 128;

unsigned blocks(size_t count) {
    return unsigned(std::min<size_t>(65535, (count + threads - 1) / threads));
}

void copy(double* dst, size_t to, double const* src, size_t from, size_t width,
    size_t rows, cudaMemcpyKind direction) {
    if (!width || !rows)
        return;
    check(cudaMemcpy2D(dst, to * sizeof(double), src, from * sizeof(double), width * sizeof(double),
              rows, direction), "CUDA species positivity transfer");
    recordTransfer(direction, rows * width * sizeof(double));
}

// Match std::lerp on [0,1], including opposite signs at the positivity bound.
__device__ double interpolate(double a, double b, double t) {
    if ((a <= 0 && b >= 0) || (b <= 0 && a >= 0))
        return t * b + (1 - t) * a;
    if (t == 1)
        return b;
    double const x = a + t * (b - a);
    return b > a ? fmin(x, b) : fmax(x, b);
}

// One thread owns a cell. Its registers scale with polynomial order, not
// species count. The same contraction is applied to all partial densities.
template <int M>
__global__ void project(size_t n, int count, int controls, double const* table,
    double const* gas, double* means, double* higher, double const* anchor, int* negative) {
    for (size_t i = blockIdx.x * blockDim.x + threadIdx.x; i < n; i += gridDim.x * blockDim.x) {
        double rho[M], residual[M];
#pragma unroll
        for (int m = 0; m < M; ++m)
            residual[m] = rho[m] = gas[m * n + i];
        double low = 0., high = 0., weight = 1.;
        for (int s = 0; s < count; ++s) {
            auto const k = s * n + i;
            if (means[k] < 0)
                atomicExch(negative, 1);
            if (anchor) {
                high += means[k];
                low += anchor[k];
                if (means[k] < 0)
                    weight = fmin(weight, anchor[k] / (anchor[k] - means[k]));
            } else if (means[k] >= 0 && means[k] <= 64 * DBL_EPSILON * rho[0]) {
                // Match Field::limit before distributing the modal residual.
                bool nonzero = false;
                auto const first = size_t(s) * (M - 1) * n + i;
#pragma unroll
                for (int m = 1; m < M; ++m)
                    nonzero |= higher[first + (m - 1) * n] != 0;
                if (nonzero) {
                    bool repair = means[k] == 0;
                    for (int j = 0; j < controls && !repair; ++j) {
                        double value = means[k];
#pragma unroll
                        for (int m = 1; m < M; ++m)
                            value += higher[first + (m - 1) * n] * table[j * M + m];
                        repair = value < 0;
                    }
                    if (repair) {
#pragma unroll
                        for (int m = 1; m < M; ++m)
                            higher[first + (m - 1) * n] = (means[k] / rho[0]) * rho[m];
                    }
                }
            }
#pragma unroll
            for (int m = 1; m < M; ++m)
                residual[m] -= higher[(size_t(s) * (M - 1) + m - 1) * n + i];
        }
        double const sum = interpolate(low, high, weight);
        double theta = 1.;
        for (int s = 0; s < count; ++s) {
            auto const k = s * n + i;
            if (anchor) {
                double const x = high > 0 && sum > 0 ?
                    fmax(0., interpolate(anchor[k], means[k], weight)) / sum : anchor[k] / low;
                means[k] = rho[0] * x;
            }
            double q[M];
            q[0] = means[k];
            double const fraction = q[0] / rho[0];
#pragma unroll
            for (int m = 1; m < M; ++m) {
                auto const j = (size_t(s) * (M - 1) + m - 1) * n + i;
                q[m] = higher[j] + fraction * residual[m];
                higher[j] = q[m];
            }
            for (int j = 0; j < controls; ++j) {
                double value = 0.;
#pragma unroll
                for (int m = 0; m < M; ++m)
                    value += q[m] * table[j * M + m];
                if (value < 0) {
                    double ref = 0.;
#pragma unroll
                    for (int m = 0; m < M; ++m)
                        ref += rho[m] * table[j * M + m];
                    double const base = fraction * fmax(0., ref);
                    theta = fmin(theta, base / (base - value));
                }
            }
        }
        if (theta < 1) {
            for (int s = 0; s < count; ++s) {
                double const fraction = means[s * n + i] / rho[0];
#pragma unroll
                for (int m = 1; m < M; ++m) {
                    auto const j = (size_t(s) * (M - 1) + m - 1) * n + i;
                    higher[j] = interpolate(fraction * rho[m], higher[j], theta);
                }
            }
        }
    }
}

struct Tile {
    int device = deviceIndex();
    Basis const* basis = nullptr;
    Buffer<double> table, data;
    Buffer<int> negative;
};

}    // namespace

bool limit(Basis const& basis, size_t cells, int count, double const* const* gas,
    double* density, double* higher, double const* reference) {
    // This tile never survives an HPX suspension. Bound the cached working
    // space even on a large grid with many species.
    static thread_local Tile tile;
    if (tile.device != deviceIndex())
        tile = Tile{};
    if (tile.basis != &basis) {
        tile.table.upload(basis.coefficients.data(), basis.coefficients.size());
        tile.basis = &basis;
    }
    size_t const modes = basis.modes;
    size_t const rows = modes + size_t(count) * (modes + bool(reference));
    auto const width = std::min(cells, std::max<size_t>(1, (1u << 18) / rows));
    tile.data.reserve(width * rows);
    int negative = 0;
    tile.negative.upload(&negative, 1);
    for (size_t first = 0; first < cells; first += width) {
        auto const n = std::min(cells - first, width);
        auto* rho = tile.data.data();
        auto* means = rho + modes * n;
        auto* extra = means + count * n;
        auto* anchor = reference ? extra + count * (modes - 1) * n : nullptr;
        for (int m = 0; m < basis.modes; ++m)
            copy(rho + m * n, n, gas[m] + first, cells, n, 1, cudaMemcpyHostToDevice);
        copy(means, n, density + first, cells, n, count, cudaMemcpyHostToDevice);
        if (modes > 1)
            copy(extra, n, higher + first, cells, n, count * (modes - 1), cudaMemcpyHostToDevice);
        if (anchor)
            copy(anchor, n, reference + first, cells, n, count, cudaMemcpyHostToDevice);
#define PROJECT(M) case M: project<M><<<blocks(n), threads>>>(n, count, basis.controls, \
        tile.table.data(), rho, means, extra, anchor, tile.negative.data()); break
        switch (modes) {
            PROJECT(1);
            PROJECT(2);
            PROJECT(3);
            PROJECT(4);
            PROJECT(6);
            PROJECT(10);
            default: throw std::invalid_argument("Unsupported CUDA species limiter basis");
        }
#undef PROJECT
        check(cudaGetLastError(), "CUDA species Bernstein limiter");
        copy(density + first, cells, means, n, n, count, cudaMemcpyDeviceToHost);
        if (modes > 1)
            copy(higher + first, cells, extra, n, n, count * (modes - 1), cudaMemcpyDeviceToHost);
    }
    tile.negative.download(&negative, 1);
    return negative != 0;
}

namespace {

// Each entry identifies both a face and the incident side. Faces straddling
// an HPX cut have exactly one local entry; both owners compute the same
// antidiffusive transfer from the exchanged donor fractions and budgets.
struct Graph {
    size_t cells, all;
    int count;
    size_t const *end, *entry;
    Edge const* edge;
    double *means, *aux, *transfers;

    __device__ size_t first(size_t i) const {
        return i ? end[i - 1] : 0;
    }
};

__global__ void checkSigns(size_t size, double const* means, int* bad) {
    for (size_t k = blockIdx.x * blockDim.x + threadIdx.x; k < size; k += gridDim.x * blockDim.x) {
        if (!(means[k] >= 0)) {
            atomicExch(bad, 1);
            return;
        }
    }
}

// Minimum over cells. All contributions to each outgoing mass are summed
// in face order before the reduction, including mixed-level subfaces.
__global__ void donorStep(Graph g, double* totals, double remaining, double* minimum) {
    double candidate = remaining;
    for (size_t i = blockIdx.x * blockDim.x + threadIdx.x; i < g.cells; i += gridDim.x * blockDim.x) {
        double rho = g.means[i], out = 0.;
        for (int s = 1; s < g.count; ++s)
            rho += g.means[s * g.cells + i];
        totals[i] = rho;
        if (!(rho > 0)) {
            candidate = -1.;
            continue;
        }
        for (size_t j = g.first(i); j < g.end[i]; ++j) {
            auto const side = g.entry[j];
            auto const& e = g.edge[side / 2];
            double const mass = side & 1 ? -e.fr : e.fl;
            if (mass > 0)
                out += mass;
        }
        if (out * candidate > .99 * rho)
            candidate = .99 * rho / out;
    }
    if (candidate < remaining) {
        auto* bits = reinterpret_cast<unsigned long long*>(minimum);
        unsigned long long expected = __double_as_longlong(remaining);
        while (__longlong_as_double(expected) > candidate) {
            auto const old = atomicCAS(bits, expected, __double_as_longlong(candidate));
            if (old == expected)
                break;
            expected = old;
        }
    }
}

__global__ void makeFractions(Graph g, double step, double const* totals) {
    for (size_t k = blockIdx.x * blockDim.x + threadIdx.x; k < g.cells * g.count;
         k += gridDim.x * blockDim.x) {
        size_t const i = k % g.cells;
        g.aux[(k / g.cells) * g.all + i] = transport::fraction(g.means[k], totals[i], step);
    }
}

__global__ void donorUpdate(Graph g) {
    for (size_t k = blockIdx.x * blockDim.x + threadIdx.x; k < g.cells * g.count;
         k += gridDim.x * blockDim.x) {
        size_t const i = k % g.cells, s = k / g.cells;
        double value = g.means[k];
        for (size_t j = g.first(i); j < g.end[i]; ++j) {
            auto const side = g.entry[j];
            auto const& e = g.edge[side / 2];
            double const x = g.aux[s * g.all + (e.fl > 0 ? e.left : e.right)];
            auto const q = transport::donor(e.fl, e.fr, e.wl, e.wr, x);
            value += side & 1 ? q.right : -q.left;
            // Update the signed transfer once, even for a periodic self-face.
            if (g.transfers && (!(side & 1) || e.left >= g.cells)) {
                g.transfers[(side / 2) * g.count + s] -= fabs(e.fl) > fabs(e.fr) ? q.left : q.right;
            }
        }
        g.means[k] = value;
    }
}

__global__ void zeroSum(size_t faces, int count, double* transfers) {
    for (size_t f = blockIdx.x * blockDim.x + threadIdx.x; f < faces; f += gridDim.x * blockDim.x) {
        double* t = transfers + f * count;
        double sum = 0.;
        int largest = 0;
        for (int s = 0; s < count; ++s) {
            sum += t[s];
            if (fabs(t[s]) > fabs(t[largest]))
                largest = s;
        }
        t[largest] -= sum;
    }
}

__global__ void makeBudgets(Graph g) {
    for (size_t k = blockIdx.x * blockDim.x + threadIdx.x; k < g.cells * g.count;
         k += gridDim.x * blockDim.x) {
        size_t const i = k % g.cells, s = k / g.cells;
        double out = 0.;
        for (size_t j = g.first(i); j < g.end[i]; ++j) {
            auto const side = g.entry[j];
            auto const& e = g.edge[side / 2];
            double const t = g.transfers[(side / 2) * g.count + s];
            out += side & 1 ? -e.wr * fmin(0., t) : e.wl * fmax(0., t);
        }
        g.aux[s * g.all + i] = transport::budget(g.means[k], out);
    }
}

__global__ void limitFaces(Graph g, size_t faces) {
    for (size_t f = blockIdx.x * blockDim.x + threadIdx.x; f < faces; f += gridDim.x * blockDim.x) {
        auto const& e = g.edge[f];
        double* t = g.transfers + f * g.count;
        double theta = 1.;
        for (int s = 0; s < g.count; ++s) {
            if (t[s] > 0 && e.wl)
                theta = fmin(theta, g.aux[s * g.all + e.left]);
            if (t[s] < 0 && e.wr)
                theta = fmin(theta, g.aux[s * g.all + e.right]);
        }
        for (int s = 0; s < g.count; ++s)
            t[s] = transport::correction(t[s], theta, e.wl, e.wr);
    }
}

__global__ void applyCorrection(Graph g) {
    for (size_t k = blockIdx.x * blockDim.x + threadIdx.x; k < g.cells * g.count;
         k += gridDim.x * blockDim.x) {
        size_t const i = k % g.cells, s = k / g.cells;
        double value = g.means[k];
        for (size_t j = g.first(i); j < g.end[i]; ++j) {
            auto const side = g.entry[j];
            auto const& e = g.edge[side / 2];
            value += (side & 1 ? e.wr : -e.wl) * g.transfers[(side / 2) * g.count + s];
        }
        g.means[k] = value;
    }
}

__global__ void checkBalance(Graph g, double const* gas, int* bad) {
    for (size_t i = blockIdx.x * blockDim.x + threadIdx.x; i < g.cells; i += gridDim.x * blockDim.x) {
        size_t largest = i;
        double total = g.means[i];
        bool valid = total >= 0;
        for (int s = 1; s < g.count; ++s) {
            auto const k = s * g.cells + i;
            valid &= g.means[k] >= 0;
            total += g.means[k];
            if (g.means[k] > g.means[largest])
                largest = k;
        }
        double bound = fmax(gas[i], total);
        if (g.end) {
            for (size_t j = g.first(i); j < g.end[i]; ++j) {
                auto const side = g.entry[j];
                auto const& e = g.edge[side / 2];
                bound = fmax(bound, fabs(side & 1 ? e.fr : e.fl));
            }
        }
        double const residual = gas[i] - total;
        double const tolerance = (256. + 8. * g.count) * DBL_EPSILON * bound +
            8. * g.count * 0x1p-1074;
        if (!valid || !(fabs(residual) <= tolerance) || g.means[largest] + residual < 0) {
            atomicExch(bad, 1);
            return;
        }
        g.means[largest] += residual;
    }
}

}    // namespace

// Keep the transport state with the calling operation, independent of the
// worker thread that resumes it after each HPX reduction or halo exchange.
struct Transport::Storage {
    size_t cells, all, faces = 0;
    int count;
    Buffer<int> bad;
    Buffer<double> means, gas, aux, transfers, totals, minimum;
    Buffer<Edge> edges;
    Buffer<size_t> ends, entries;

    Storage(size_t n, int species)
      : cells(n), all(n), count(species), bad(n ? 1 : 0), means(n * species), gas(n) {}

    Graph graph() {
        return {cells, all, count, ends.data(), entries.data(), edges.data(), means.data(),
            aux.data(), transfers.data()};
    }
};

Transport::Transport(size_t cells, int count)
  : work_(std::make_unique<Storage>(cells, count)) {}

Transport::~Transport() = default;

void Transport::load(size_t start, size_t n, double const* means, double const* gas) {
    auto& w = *work_;
    if (n) {
        copy(w.means.data() + start, w.cells, means, n, n, w.count, cudaMemcpyHostToDevice);
        if (gas)
            copy(w.gas.data() + start, w.cells, gas, n, n, 1, cudaMemcpyHostToDevice);
    }
}

bool Transport::negative() {
    auto& w = *work_;
    if (!w.cells)
        return false;
    int bad = 0;
    w.bad.upload(&bad, 1);
    auto const size = w.cells * w.count;
    checkSigns<<<blocks(size), threads>>>(size, w.means.data(), w.bad.data());
    check(cudaGetLastError(), "CUDA species mean check");
    w.bad.download(&bad, 1);
    return bad != 0;
}

void Transport::reserve(size_t all, size_t faces, bool donor, bool correct) {
    auto& w = *work_;
    w.all = all;
    w.faces = faces;
    w.edges.reserve(faces);
    if (donor && w.cells) {
        w.aux.reserve(all * w.count);
        w.totals.reserve(w.cells);
        w.minimum.reserve(1);
    }
    if (correct)
        w.transfers.reserve(faces * w.count);
}

void Transport::edges(size_t start, size_t n, Edge const* list, double const* transfers) {
    auto& w = *work_;
    check(cudaMemcpy(w.edges.data() + start, list, n * sizeof(Edge), cudaMemcpyHostToDevice),
        "CUDA species faces");
    recordTransfer(cudaMemcpyHostToDevice, n * sizeof(Edge));
    if (transfers)
        copy(w.transfers.data() + start * w.count, w.count, transfers, w.count, w.count, n,
            cudaMemcpyHostToDevice);
}

void Transport::connect(size_t const* ends, size_t const* entries, size_t n) {
    auto& w = *work_;
    w.ends.upload(ends, w.cells);
    w.entries.upload(entries, n);
}

double Transport::step(double remaining) {
    auto& w = *work_;
    if (!w.cells)
        return remaining;
    w.minimum.upload(&remaining, 1);
    donorStep<<<blocks(w.cells), threads>>>(w.graph(), w.totals.data(), remaining, w.minimum.data());
    check(cudaGetLastError(), "CUDA species donor step");
    w.minimum.download(&remaining, 1);
    return remaining;
}

void Transport::fractions(double value) {
    auto& w = *work_;
    if (w.cells) {
        makeFractions<<<blocks(w.cells * w.count), threads>>>(w.graph(), value, w.totals.data());
        check(cudaGetLastError(), "CUDA species donor fractions");
    }
}

void Transport::send(size_t start, size_t n, double* output) {
    auto& w = *work_;
    copy(output, n, w.aux.data() + start, w.all, n, w.count, cudaMemcpyDeviceToHost);
}

void Transport::receive(size_t start, size_t n, double const* input) {
    auto& w = *work_;
    copy(w.aux.data() + start, w.all, input, n, n, w.count, cudaMemcpyHostToDevice);
}

void Transport::sweep() {
    auto& w = *work_;
    if (w.cells) {
        donorUpdate<<<blocks(w.cells * w.count), threads>>>(w.graph());
        check(cudaGetLastError(), "CUDA species donor update");
    }
}

void Transport::budgets() {
    auto& w = *work_;
    if (w.faces) {
        zeroSum<<<blocks(w.faces), threads>>>(w.faces, w.count, w.transfers.data());
        check(cudaGetLastError(), "CUDA species antidiffusive transfers");
    }
    if (w.cells) {
        makeBudgets<<<blocks(w.cells * w.count), threads>>>(w.graph());
        check(cudaGetLastError(), "CUDA species outgoing budgets");
    }
}

void Transport::correct() {
    auto& w = *work_;
    if (w.faces) {
        limitFaces<<<blocks(w.faces), threads>>>(w.graph(), w.faces);
        check(cudaGetLastError(), "CUDA species shared face limiter");
        applyCorrection<<<blocks(w.cells * w.count), threads>>>(w.graph());
        check(cudaGetLastError(), "CUDA species flux correction");
    }
}

bool Transport::invalid() {
    auto& w = *work_;
    if (!w.cells)
        return false;
    int bad = 0;
    w.bad.upload(&bad, 1);
    checkBalance<<<blocks(w.cells), threads>>>(w.graph(), w.gas.data(), w.bad.data());
    check(cudaGetLastError(), "CUDA species mass balance");
    w.bad.download(&bad, 1);
    return bad != 0;
}

void Transport::save(size_t start, size_t n, double* means, double* totals) {
    auto& w = *work_;
    if (n) {
        copy(means, n, w.means.data() + start, w.cells, n, w.count, cudaMemcpyDeviceToHost);
        if (totals)
            copy(totals, n, w.totals.data() + start, w.cells, n, 1, cudaMemcpyDeviceToHost);
    }
}

}    // namespace astro_cuda::species_device::positivity
