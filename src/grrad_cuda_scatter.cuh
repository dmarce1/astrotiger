// Deterministic angular_compton.hpp assembly on the full 3D dual ray grid.
// Each tile holds two matrices per unordered pair. Consecutive threads
// access consecutive ray slots at a fixed band transition.
#pragma once

#include <cmath>
#include <cstddef>
#include <limits>
#include <stdexcept>

#include <cuda_runtime.h>

#include "grrad_cuda_kinetics.hpp"
#include "grrad_device.cuh"

namespace grrad::gpu::collisions::scatter {

__device__ inline bool positive(double x) {
    return x > 0 && isfinite(x);
}

__device__ inline bool nonnegative(double x) {
    return x >= 0 && isfinite(x);
}

__device__ inline void electrons(Model const &m, Zone &a) {
    if (a.status != 0 || m.chi == 0) {
        return;
    }
    // Two radial panels in sqrt((gamma-1)/theta), followed by the
    // polar angle of the outgoing ray in the electron rest frame.
    double norm = 0;
    for (int i = 0; i < 12; ++i) {
        RuleNode const node = m.table->gauss6[i % 6];
        double const half = i < 6 ? 1.25 : 2.25;
        double const t = (i < 6 ? 0. : 2.5) + half * (1 + node.x);
        double const kinetic = a.theta * t * t;
        double const gamma = 1 + kinetic;
        double const p = sqrt(kinetic * (2 + kinetic));
        double const mass = (half * node.w) * t * t * gamma * sqrt(2 + kinetic) * exp(-t * t);
        norm += mass;
        for (int j = 0; j < 8; ++j) {
            RuleNode const angle = m.table->gauss8[j];
            double const mu = -1. + (1 + angle.x);
            double const out = 1 / fma(p, mu, gamma);
            Particle const particle{mass * angle.w * .5 / gamma, out,
                p * fma(gamma, mu, p) * out, p * sqrt(1 - mu * mu) * out};
            if (!positive(out) || !isfinite(particle.parallel) || !nonnegative(particle.transverse)) {
                a.status = -23;
                return;
            }
            a.particles[8 * i + j] = particle;
        }
    }
    if (!positive(norm) || !positive(a.theta)) {
        a.status = -23;
        return;
    }
    for (int i = 0; i < 96; ++i) {
        a.particles[i].weight /= norm;
    }
}

struct Pair {
    int i, j;

    __device__ static int first(int m, int i) {
        return int(1LL * i * (2LL * m + 1 - i) / 2);
    }

    __device__ static Pair decode(int m, int key) {
        int lo = 0, hi = m;
        while (hi - lo > 1) {
            int const mid = (lo + hi) / 2;
            if (first(m, mid) <= key) {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        return {lo, lo + (key - first(m, lo))};
    }

    __device__ void next(int m) {
        if (++j == m) {
            j = ++i;
        }
    }
};

struct Tile {
    double *scratch;
    int slots, start, used;

    __device__ double *forward(Model const &m, std::size_t zone) const {
        return scratch + 2 * zone * m.n * m.n * slots;
    }

    __device__ std::size_t stride(Model const &m) const {
        return std::size_t(m.n) * m.n * slots;
    }
};

// Keep one monotone interpolation cursor per azimuth. Recoil factors
// depend on shell and incoming energy, but not the azimuth. Interleaving
// the six walks preserves the addition order of every matrix element.
struct Azimuth {
    double in, sin2, weight;
    int receiver;

    __device__ bool deposit(Model const &m, double *row, int slots, double energy,
        double value) {
        if (!positive(energy) || !nonnegative(value)) {
            return false;
        }
        while (receiver < m.n && m.bands[receiver].photon < energy) {
            ++receiver;
        }
        if (receiver == 0) {
            row[0] += value;
        } else if (receiver == m.n) {
            row[std::size_t(receiver - 1) * slots] += value;
        } else {
            double const lo = m.bands[receiver - 1].photon;
            double const width = m.bands[receiver].photon - lo;
            // Elastic forward events land on the upper representative.
            // (weight * width) / width can round above weight, leaving
            // a negative contribution in the lower bin. Bound the split
            // before forming its conservative complement.
            double const fraction = fmax(0., energy - lo) / width;
            double const up = value * fmin(1., fraction);
            row[std::size_t(receiver - 1) * slots] += value - up;
            row[std::size_t(receiver) * slots] += up;
        }
        return true;
    }
};

__device__ inline bool integrate(Model const &m, Zone const &z, Ray const &a, Ray const &b,
    double q, double sine, double *out, int slots) {
    std::size_t const width = std::size_t(m.n) * slots;
    for (std::size_t i = 0; i < std::size_t(m.n) * m.n; ++i) {
        out[i * slots] = 0;
    }
    double const norm = .75 * m.chi * a.doppler * b.weight / (b.doppler * b.doppler * 6);
    if (!nonnegative(norm)) {
        return false;
    }
    for (int i = 0; i < 96; ++i) {
        Particle const e = z.particles[i];
        double const base = fma(e.parallel, q, e.out);
        Azimuth angles[6];
#pragma unroll
        for (int l = 0; l < 6; ++l) {
            double const transverse = e.transverse * sine * m.table->cosines[l];
            double const in = base - transverse;
            if (!positive(in)) {
                return false;
            }
            double const cosine = fmin(1., fmax(-1., 1 - q / (in * e.out)));
            angles[l] = {in, (1 - cosine) * (1 + cosine), norm * e.weight * in, 0};
        }
        for (int g = 0; g < m.n; ++g) {
            double const energy = a.doppler * m.bands[g].photon;
            double const x = energy / m.rest;
            double const inverse = 1 / (e.out + q * x);
            double const r = e.out * inverse;
#pragma unroll
            for (int l = 0; l < 6; ++l) {
                Azimuth &angle = angles[l];
                double const cross = angle.weight * r * (1 + r * (r - angle.sin2));
                double const photon = energy * (angle.in * inverse) / b.doppler;
                if (!angle.deposit(m, out + g * width, slots, photon, cross)) {
                    return false;
                }
            }
        }
    }
    return true;
}

// Enforce thermal reciprocity (Sarkar, Chluba & Lee 2019, Eq. 5)
// before combining induced products at the lower occupation.
__device__ inline bool balance(Node const &a, Node const &b, double leptons, double &up,
    double &down) {
    if (up == 0 && down == 0) {
        return true;
    }
    double const delta = b.logWeight - a.logWeight;
    double const r = exp(-fabs(delta));
    double &larger = delta > 0 ? up : down;
    double &smaller = delta > 0 ? down : up;
    larger = (larger + r * smaller) / (1 + r * r);
    smaller = r * larger;
    if (a.x < b.x) {
        down *= 1 + a.occupation * (-expm1(a.x - b.x));
    } else if (a.x > b.x) {
        up *= 1 + b.occupation * (-expm1(b.x - a.x));
    }
    up *= leptons;
    down *= leptons;
    return nonnegative(up) && nonnegative(down);
}

__device__ inline int assemble(Model const &m, Zone const &z, Tile tile, int slot) {
    Pair const pair = Pair::decode(m.m, tile.start + slot);
    int const i = pair.i, j = pair.j;
    Ray const &a = z.rays[i], &b = z.rays[j];
    double const dot = a.fluid[0] * b.fluid[0] + a.fluid[1] * b.fluid[1] +
        a.fluid[2] * b.fluid[2];
    if (!isfinite(dot) || !positive(a.doppler) || !positive(b.doppler)) {
        return -25;
    }
    double const q = fmin(2., fmax(0., 1 - dot)), sine = sqrt(q * (2 - q));
    double *forward = tile.forward(m, blockIdx.x) + slot;
    double *back = i == j ? forward : forward + tile.stride(m);
    if (!integrate(m, z, a, b, q, sine, forward, tile.slots) ||
        (i != j && !integrate(m, z, b, a, q, sine, back, tile.slots))) {
        return -26;
    }
    double const leptons = 1 + 2 * z.thermal;
    for (int g = 0; g < m.n; ++g) {
        Node const &left = z.nodes[std::size_t(g) * m.m + i];
        if (i == j) {
            forward[(std::size_t(g) * m.n + g) * tile.slots] = 0;
        }
        for (int h = i == j ? g + 1 : 0; h < m.n; ++h) {
            Node const &right = z.nodes[std::size_t(h) * m.m + j];
            double &up = forward[(std::size_t(g) * m.n + h) * tile.slots];
            double &down = back[(std::size_t(h) * m.n + g) * tile.slots];
            if (!balance(left, right, leptons, up, down)) {
                return -22;
            }
        }
    }
    return 0;
}

static __global__ void fill(Model m, Zone *zones, Tile tile) {
    Zone &z = zones[blockIdx.x];
    // Several blocks can share a zone. Only the integer error flag
    // needs inter-block synchronization.
    __shared__ int status;
    if (threadIdx.x == 0) {
        status = atomicAdd(&z.status, 0);
    }
    __syncthreads();
    if (status != 0) {
        return;
    }
    for (unsigned slot = blockIdx.y * blockDim.x + threadIdx.x; slot < unsigned(tile.used);
            slot += gridDim.y * blockDim.x) {
        int const error = assemble(m, z, tile, int(slot));
        if (error) {
            atomicCAS(&z.status, 0, error);
            return;
        }
    }
}

// For a given donor, the triangular pair index increases monotonically
// with partner direction. Visit h in the original frequency order.
__device__ inline bool loss(Model const &m, Zone const &z, Tile tile, std::size_t index) {
    int const i = int(index % m.m);
    std::size_t const g = index / m.m;
    double const *forward = tile.forward(m, blockIdx.x) + g * m.n * tile.slots;
    double total = z.nodes[index].loss;
    for (int j = 0; j < m.m; ++j) {
        int const key = i <= j ? Pair::first(m.m, i) + (j - i) : Pair::first(m.m, j) + (i - j);
        int const slot = key - tile.start;
        if (slot >= tile.used) {
            break;
        }
        if (slot < 0) {
            continue;
        }
        double const *row = forward + slot + (i <= j ? 0 : tile.stride(m));
        for (int h = 0; h < m.n; ++h) {
            total += row[std::size_t(h) * tile.slots];
        }
    }
    z.nodes[index].loss = total;
    return nonnegative(total);
}

// For a fixed (g,h,f), host assembly visits the reverse transfer first
// when the destination band precedes the donor. Retain this order within
// each pair, and the original lexicographic pair order across tiles.
__device__ inline bool gain(Model const &m, Zone const &z, Tile tile, std::size_t index) {
    std::size_t const element = index / m.fields;
    int const f = int(index % m.fields);
    std::size_t const g = element / m.n, h = element % m.n;
    Node const *donors = z.nodes + g * m.m;
    double const *forward = tile.forward(m, blockIdx.x) + element * tile.slots;
    double const *back = forward + tile.stride(m);
    double total = tile.start ? z.gain[index] : 0.;
    Pair pair = Pair::decode(m.m, tile.start);
    for (int slot = 0; slot < tile.used; ++slot, pair.next(m.m)) {
        int const i = pair.i, j = pair.j;
        double const up = (forward[slot] * donors[i].fraction) *
            z.moments[std::size_t(j) * m.fields + f];
        if (i == j) {
            total += up;
        } else {
            double const down = (back[slot] * donors[j].fraction) *
                z.moments[std::size_t(i) * m.fields + f];
            total += g > h ? down : up;
            total += g > h ? up : down;
        }
    }
    z.gain[index] = total;
    return isfinite(total);
}

static __global__ void gather(Model m, Zone *zones, Tile tile) {
    Zone &z = zones[blockIdx.x];
    if (z.status != 0) {
        return;
    }
    bool ok = true;
    for (std::size_t k = threadIdx.x; k < std::size_t(m.n) * m.m; k += blockDim.x) {
        ok &= loss(m, z, tile, k);
    }
    for (std::size_t k = threadIdx.x; k < std::size_t(m.n) * m.n * m.fields; k += blockDim.x) {
        ok &= gain(m, z, tile, k);
    }
    if (__syncthreads_or(!ok) && threadIdx.x == 0) {
        z.status = -24;
    }
}

static __global__ void clearGain(Model m, Zone *zones) {
    Zone &z = zones[blockIdx.x];
    if (z.status == 0) {
        for (std::size_t k = threadIdx.x; k < std::size_t(m.n) * m.n * m.fields; k += blockDim.x) {
            z.gain[k] = 0;
        }
    }
}

inline void launch(Model m, Zone *zones, int count, double *scratch, int slots) {
    if (count == 0) {
        return;
    }
    if (count < 0 || !zones || m.n <= 0 || m.fields <= 0) {
        throw std::invalid_argument("Invalid GR CUDA Compton batch");
    }
    if (m.chi == 0) {
        clearGain<<<count, 128>>>(m, zones);
        grrad::detail::checkCuda(cudaGetLastError());
        return;
    }
    long long const pairs = m.m * (1LL + m.m) / 2;
    if (!scratch || !m.table || !m.bands || m.m <= 0 || slots <= 0 || slots > pairs ||
        pairs > std::numeric_limits<int>::max() || !(m.rest > 0 && std::isfinite(m.rest)
            && m.chi > 0 && std::isfinite(m.chi))) {
        throw std::invalid_argument("Invalid GR CUDA Compton tile or model");
    }
    constexpr unsigned threads = 64;
    for (int start = 0; start < pairs;) {
        int const used = slots < pairs - start ? slots : int(pairs - start);
        Tile const tile{scratch, slots, start, used};
        unsigned const blocks = (unsigned(used) + threads - 1) / threads;
        dim3 const grid(count, blocks < 65535 ? blocks : 65535);
        fill<<<grid, threads>>>(m, zones, tile);
        grrad::detail::checkCuda(cudaGetLastError());
        gather<<<count, 128>>>(m, zones, tile);
        grrad::detail::checkCuda(cudaGetLastError());
        start += used;
    }
}

} // namespace grrad::gpu::collisions::scatter
