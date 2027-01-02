// Full 3D kinetic Compton exchange. See kinetic_compton.hpp for the CPU
// quadrature and Vurm & Poutanen (2009, ApJ 698, 293) for the coupled
// photon and lepton redistribution equations.
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <stdexcept>

#include <cuda_runtime.h>

#include "compton_deposition.hpp"
#include "grrad_cuda_kinetics.hpp"
#include "grrad_device.hpp"

namespace grrad::gpu::collisions {
namespace {

// A thread owns a donor (shell k, incoming ray i, group g). It visits j
// and the electron angles in CPU order. Keep j for photon angular gains
// only. Recoil is already summed over all j before multiplying by the
// photon population. The last index in each histogram is the donor slot.
struct Tile {
    double *data;
    std::size_t first, slots;

    __device__ double *begin(Model const &m) const {
        return data + std::size_t(blockIdx.x) * (m.n * m.m + m.freeBins) * slots;
    }
};

__device__ double knot(Band const &b) {
    return b.photon;
}

__device__ double knot(double gamma) {
    return gamma;
}

// Different donor energies run concurrently, so each starts a new search.
template <class T>
__device__ int receiver(T const *grid, int n, double energy) {
    int lo = 0;
    while (lo < n) {
        int const mid = lo + (n - lo) / 2;
        if (knot(grid[mid]) < energy) {
            lo = mid + 1;
        } else {
            n = mid;
        }
    }
    return lo;
}

// Omit the self-transition. For a sub-bin energy kick add delta/gap
// directly, even when gamma + delta would round back to gamma.
__device__ void kick(Model const &m, int k, double delta, double rate,
    double *row, std::size_t stride) {
    if (delta == 0 || (k == 0 && delta < 0) || (k + 1 == m.freeBins && delta > 0)) {
        return;
    }
    auto const *g = m.gammas;
    int const neighbor = delta < 0 ? k - 1 : k + 1;
    double const gap = g[neighbor] - g[k];
    if (fabs(delta) <= fabs(gap)) {
        row[neighbor * stride] += rate * (delta / gap);
        return;
    }
    double const x = g[k] + delta;
    int const hi = receiver(g, m.freeBins, x);
    if (hi == 0 || hi == m.freeBins) {
        int const edge = hi ? hi - 1 : 0;
        if (edge != k) {
            row[edge * stride] += rate;
        }
    } else {
        double const fraction = (x - g[hi - 1]) / (g[hi] - g[hi - 1]);
        if (hi - 1 != k) {
            row[(hi - 1) * stride] += rate * (1 - fraction);
        }
        if (hi != k) {
            row[hi * stride] += rate * fraction;
        }
    }
}

__device__ Particle electron(Model const &m, double gamma, double p, int t) {
    if (gamma == 1) {
        return {1., 1., 0., 0.};
    }
    RuleNode const node = m.table->gauss8[t];
    double const mu = -1. + (1 + node.x);
    double const out = 1 / fma(p, mu, gamma);
    return {node.w * .5 / gamma, out, p * fma(gamma, mu, p) * out,
        p * sqrt(1 - mu * mu) * out};
}

__device__ double dot3(double const *a, double const *b) {
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
}

__device__ bool assemble(Model const &m, Zone const &a, Tile tile, std::size_t slot) {
    std::size_t const key = tile.first + slot;
    int const g = int(key % m.n), i = int(key / m.n % m.m), k = int(key / m.n / m.m);
    auto const stride = tile.slots;
    double *row = tile.begin(m) + slot;
    double *recoil = row + m.n * m.m * stride;
    for (int t = 0; t < m.n * m.m + m.freeBins; ++t) {
        row[t * stride] = 0;
    }
    double const scale = 2 * a.z[k];
    double const gamma = m.gammas[k], p = sqrt((gamma - 1) * (gamma + 1));
    int const polar = gamma == 1 ? 1 : 8;
    int const angles = gamma == 1 ? 1 : 6;
    // The transported shells and their recoil reside in the lab. Convert
    // the opacity to that clock but keep the dual quadrature's lab weights.
    double const chi = m.leptonTransport ? m.chi * a.w : m.chi;
    bool const lab = m.leptonTransport && dot3(a.beta, a.beta) > 0;
    Ray const &left = a.rays[i];
    double const di = lab ? 1. : left.doppler;
    double const energy = di * m.bands[g].photon;
    double const x = energy / m.rest;
    if (!(isfinite(p) && isfinite(x) && x > 0 && scale >= 0 && isfinite(scale))) {
        return false;
    }
    for (int j = 0; j < m.m; ++j) {
        Ray const &right = a.rays[j];
        double const dj = lab ? 1. : right.doppler;
        double const dot = lab ? dot3(left.lab, right.lab) : dot3(left.fluid, right.fluid);
        double const q = fmin(2., fmax(0., 1 - dot));
        double const sine = sqrt(q * (2 - q));
        double const norm = .75 * chi * di * right.weight / (dj * dj * angles);
        if (!(isfinite(dot) && norm >= 0 && isfinite(norm))) {
            return false;
        }
        for (int t = 0; t < polar; ++t) {
            Particle const e = electron(m, gamma, p, t);
            double const base = fma(e.parallel, q, e.out);
            double const inverse = 1 / (e.out + q * x);
            double const r = e.out * inverse;
            for (int l = 0; l < angles; ++l) {
                double const transverse = e.transverse * sine * m.table->cosines[l];
                double const in = base - transverse;
                double const cosine = fmin(1., fmax(-1., 1 - q / (in * e.out)));
                double const sin2 = (1 - cosine) * (1 + cosine);
                double const weight = norm * e.weight * in;
                double const cross = weight * r * (1 + r * (r - sin2));
                double const photon = energy * (in * inverse) / dj;
                double const delta = x * ((x - e.parallel) * q + transverse) * inverse;
                if (!(photon > 0 && isfinite(photon) && cross >= 0 && isfinite(cross)
                        && isfinite(delta))) {
                    return false;
                }
                if (scale != 0) {
                    int h = receiver(m.bands, m.n, photon);
                    radiation::angular::depositPhoton(row + j * stride, stride * m.m,
                        m.bands, m.n, photon, cross, h);
                }
                kick(m, k, delta, cross, recoil, stride);
            }
        }
    }
    row[(g * m.m + i) * stride] = 0;
    for (int t = 0; t < m.n * m.m; ++t) {
        row[t * stride] *= scale;
    }
    // The 2z in photon rates cancels 2b in the lepton count unit.
    double const population = a.nodes[g * m.m + i].fraction * a.state[g * m.fields] /
        (m.b * (m.bands[g].photon / m.rest));
    for (int l = 0; l < m.freeBins; ++l) {
        recoil[l * stride] *= population;
    }
    return true;
}

__global__ void fill(Model m, Zone *zones, Tile tile) {
    Zone &a = zones[blockIdx.x];
    // Several blocks can share the integer error flag. Each floating
    // point output has exactly one writer.
    __shared__ int status;
    if (threadIdx.x == 0) {
        status = atomicAdd(&a.status, 0);
    }
    __syncthreads();
    if (status != 0) {
        return;
    }
    for (std::size_t s = blockIdx.y * blockDim.x + threadIdx.x; s < tile.slots;
            s += gridDim.y * blockDim.x) {
        if (!assemble(m, a, tile, s)) {
            atomicCAS(&a.status, 0, -61);
            return;
        }
    }
}

__device__ std::size_t smaller(std::size_t a, std::size_t b) {
    return a < b ? a : b;
}

// A cell's output elements are independent. The slots increase first
// in g, then i, then k. Each output visits its contributing slots in
// this same order across any number of tiles.
__global__ void gather(Model m, Zone *zones, Tile tile) {
    Zone &a = zones[blockIdx.x];
    if (a.status) {
        return;
    }
    bool ok = true;
    auto const *data = tile.begin(m);
    auto const slots = tile.slots;
    std::size_t const period = m.m * m.n;
    for (std::size_t t = threadIdx.x; t < smaller(slots, period); t += blockDim.x) {
        auto const key = (tile.first + t) % period;
        int const i = int(key / m.n), g = int(key % m.n);
        auto &node = a.nodes[g * m.m + i];
        double total = node.loss;
        for (auto s = t; s < slots; s += period) {
            for (int j = 0; j < m.m; ++j) {
                for (int h = 0; h < m.n; ++h) {
                    total += data[(h * m.m + j) * slots + s];
                }
            }
        }
        node.loss = total;
        ok &= total >= 0 && isfinite(total);
    }

    std::size_t const gains = smaller(slots, m.n) * m.n * m.fields;
    for (std::size_t t = threadIdx.x; t < gains; t += blockDim.x) {
        int const f = int(t % m.fields), h = int(t / m.fields % m.n);
        auto const offset = t / m.fields / m.n;
        int const g = int((tile.first + offset) % m.n);
        auto &gain = a.gain[(g * m.n + h) * m.fields + f];
        double total = gain;
        int i = int((tile.first + offset) / m.n % m.m);
        for (auto s = offset; s < slots; s += m.n) {
            double const fraction = a.nodes[g * m.m + i].fraction;
            for (int j = 0; j < m.m; ++j) {
                double const q = data[(h * m.m + j) * slots + s] * fraction;
                total += q * a.moments[j * m.fields + f];
            }
            if (++i == m.m) {
                i = 0;
            }
        }
        gain = total;
        ok &= isfinite(total);
    }

    auto const first = tile.first / period, last = (tile.first + slots - 1) / period;
    auto const edges = (last - first + 1) * m.freeBins;
    for (std::size_t t = threadIdx.x; t < edges; t += blockDim.x) {
        auto const k = first + t / m.freeBins, l = t % m.freeBins;
        auto const begin = k == first ? 0 : k * period - tile.first;
        auto const end = k == last ? slots : (k + 1) * period - tile.first;
        auto &transition = a.transitions[k * m.bins + l];
        double total = transition;
        for (auto s = begin; s < end; ++s) {
            total += data[(period + l) * slots + s];
        }
        transition = total;
        ok &= total >= 0 && isfinite(total);
    }
    if (__syncthreads_or(!ok) && threadIdx.x == 0) {
        a.status = -62;
    }
}

} // namespace

void launchCooling(Model m, Zone *zones, int count, double *scratch, std::size_t capacity) {
    if (count == 0 || !m.cooling || m.chi == 0) {
        return;
    }
    if (count < 0 || !zones || !scratch || m.n <= 0 || m.m <= 0 || m.fields <= 0 ||
        m.freeBins <= 0 || m.freeBins > m.bins || !m.gammas || !m.table || !m.bands ||
        !(m.b > 0 && m.rest > 0 && m.chi > 0)) {
        throw std::invalid_argument("Invalid GR CUDA kinetic cooling batch");
    }
    std::size_t const period = std::size_t(m.n) * m.m;
    std::size_t const rows = capacity / (period + m.freeBins);
    if (rows == 0) {
        throw std::invalid_argument("Insufficient GR CUDA kinetic cooling scratch space");
    }
    std::size_t const donors = period * m.freeBins;
    for (int base = 0; base < count;) {
        int const cells = int(std::min<std::size_t>(count - base, rows));
        for (std::size_t first = 0; first < donors;) {
            auto const slots = std::min(rows / cells, donors - first);
            Tile const tile{scratch, first, slots};
            auto const blocks = std::min<std::size_t>(65535, (slots + 63) / 64);
            fill<<<dim3(cells, unsigned(blocks)), 64>>>(m, zones + base, tile);
            grrad::detail::checkCuda(cudaGetLastError());
            gather<<<cells, 128>>>(m, zones + base, tile);
            grrad::detail::checkCuda(cudaGetLastError());
            first += slots;
        }
        base += cells;
    }
}

} // namespace grrad::gpu::collisions
