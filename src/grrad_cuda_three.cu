// Three-photon channels for local spectral collisions. The only tables
// shared across zones are functions of invariant energies and model inputs.
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <memory>
#include <stdexcept>

#include <cuda_runtime.h>

#include "grrad_cuda_three.hpp"
#include "grrad_cuda_three_rates.cuh"
#include "grrad_device.cuh"

namespace grrad::gpu::collisions {
namespace three {

using grrad::detail::checkCuda;

struct Triple {
    int i, j, k;

    __device__ static std::size_t count(int n) {
        return std::size_t(n) * (n + 1) * (n + 2) / 6;
    }

    // Used for the bounded, invariant energy table only.
    __device__ static Triple decode(int n, std::size_t t) {
        int i = 0;
        while (t >= std::size_t(n - i) * (n - i + 1) / 2) {
            t -= std::size_t(n - i) * (n - i + 1) / 2;
            ++i;
        }
        int j = i;
        while (t >= std::size_t(n - j)) {
            t -= n - j;
            ++j;
        }
        return {i, j, j + int(t)};
    }

    // Advance a thread's lexicographic cursor over i <= j <= k.
    __device__ void advance(int n, int distance) {
        while (i < n && distance >= n - k) {
            distance -= n - k;
            if (++j == n) {
                j = ++i;
            }
            k = j;
        }
        k += distance;
    }
};

__global__ void tabulate(Model m) {
    ThreeData const &t = *m.three;
    std::size_t const index = std::size_t(blockIdx.x) * blockDim.x + threadIdx.x;
    if (m.anisotropicThreePhoton) {
        if (index >= t.entries) {
            return;
        }
        std::size_t const l = index / t.stride, col = index % t.stride / 13, p = index % 13;
        double const z = (2. / 3) * exp2(-double(col) / 16);
        double const y = z * p / 24;
        double const layer = l < 8 ? double(l) / 8 : double(l - 8 + 1);
        double const s = exp2(layer / 16);
        t.inverse[index] = z * z * Axis(m, s).average({z, 1 - z + y, 1 - y});
    } else if (index < t.entries / m.freeBins) {
        Triple const trip = Triple::decode(m.n, index);
        double *row = t.inverse + index * m.freeBins;
        for (int k = 0; k < m.freeBins; ++k) {
            row[k] = 0;
        }
        if (!isotropic(m, m.bands[trip.k].photon / m.rest, m.bands[trip.j].photon / m.rest,
                m.bands[trip.i].photon / m.rest, row)) {
            row[0] = -1.;
        }
    }
}

ThreeData layout(Model const &m, double highest) {
    ThreeData t{};
    for (int i = 0; i < 12; ++i) {
        double const cp = std::cos(pi * (i + .5) / 12);
        t.cosine[i] = cp;
        t.sine[i] = std::sqrt(1 - cp * cp);
    }
    if (m.anisotropicThreePhoton) {
        double const width = 16 * std::log2((2. / 3) / m.cutoff);
        if (!(std::isfinite(width) && std::isfinite(1.5 * highest))) {
            throw std::domain_error("Unresolved three-photon grid");
        }
        t.width = 2 + std::size_t(width);
        t.stride = t.width * 13;
        if (highest > 2. / 3) {
            auto const layers = 2 + std::size_t(coordinate(2 * std::log2(1.5 * highest)));
            t.entries = (layers < limit / t.stride ? layers : limit / t.stride) * t.stride;
        }
    } else if (m.inverseThreePhoton && m.n <= 146) {
        auto const size = std::size_t(m.n) * (m.n + 1) * (m.n + 2) / 6;
        if (size <= limit / m.freeBins) {
            t.entries = size * m.freeBins;
        }
    }
    return t;
}

} // namespace three

struct ThreeTables::Storage {
    grrad::detail::DeviceArray<double> continuum, inverse;
    grrad::detail::DeviceArray<int> state, indices;
    grrad::detail::DeviceArray<ThreeData> data;

    Storage(Model &m, ThreeData t, int tile)
      : continuum(three::rows * three::weights), inverse(t.entries),
        state(three::rows), indices(m.anisotropicThreePhoton ? std::size_t(tile) * m.n * m.m : 0),
        data(1) {
        t.continuum = continuum.get();
        t.inverse = inverse.get();
        t.state = state.get();
        t.indices = indices.get();
        grrad::detail::checkCuda(cudaMemset(t.state, 0, three::rows * sizeof(int)));
        grrad::detail::checkCuda(cudaMemcpy(data.get(), &t, sizeof(t), cudaMemcpyHostToDevice));
        m.three = data.get();
        if (t.entries) {
            std::size_t const tasks = m.anisotropicThreePhoton ? t.entries : t.entries / m.freeBins;
            three::tabulate<<<(tasks + 63) / 64, 64>>>(m);
            grrad::detail::checkCuda(cudaGetLastError());
        }
    }
};

ThreeTables::ThreeTables(Model &m, double highest, int tile) {
    m.three = nullptr;
    if (m.cutoff == 0 || m.chi == 0) {
        return;
    }
    if (!(m.cutoff > 0 && m.cutoff < 2. / 3 && m.n > 0 && m.freeBins > 0 &&
            m.rest > 0 && m.alpha > 0 && m.fields >= 4 && m.fields <= 25)) {
        throw std::invalid_argument("Invalid CUDA three-photon model");
    }
    storage = std::make_unique<Storage>(m, three::layout(m, highest), tile);
}

ThreeTables::~ThreeTables() = default;

namespace three {

// Mark only continuum rows that this iteration requires. The state is
// shared by all zones with this model. 0 absent, 1 needed, 2 ready, -1 bad.
template <bool mark>
__device__ bool emission(Model const &m, Zone &a, int k) {
    RuleNode bath[12];
    double total = 0;
    for (int i = 0; i < 12; ++i) {
        RuleNode const p = m.table->gauss6[i % 6];
        RuleNode const q = i < 6 ? map(p, 0., 2.5) : map(p, 2.5, 7.);
        double const t = a.theta * sqr(q.x);
        double const weight = q.w * sqr(q.x) * (1 + t) * sqrt(2 + t) * exp(-sqr(q.x));
        bath[i] = {1 + t, weight};
        total += weight;
    }
    if (!(total > 0 && isfinite(total))) {
        return false;
    }
    for (int i = 0; i < 12; ++i) {
        bath[i].w /= total;
    }
    ThreeData const &table = *m.three;
    auto const collide = [&](double ga, double gb, double population) {
        double const pa = leptons::momentum(ga), pb = leptons::momentum(gb);
        double const mean = .5 * (ga + gb);
        int const angles = pa * pb == 0 ? 1 : 6;
        for (int i = 0; i < angles; ++i) {
            RuleNode const q = angles == 1 ? RuleNode{0., 2.} : map(m.table->gauss6[i], -1., 1.);
            double const invariant = .5 * (1 + ga * gb - pa * pb * q.x);
            if (!isfinite(invariant)) {
                return false;
            }
            double const s = fmax(1., invariant);
            double const pos = 8 * log2(s);
            int const lo = int(pos);
            if constexpr (mark) {
                atomicCAS(table.state + lo, 0, 1);
                atomicCAS(table.state + lo + 1, 0, 1);
            } else {
                if (table.state[lo] != 2 || table.state[lo + 1] != 2) {
                    return false;
                }
                double const scale = m.chi / a.w * population * (.5 * q.w);
                double const spread = sqrt(fmax(0., mean * mean - s));
                for (int j = 0; j < weights; ++j) {
                    double const *w = table.continuum + lo * weights + j;
                    double const gain = .5 * scale * lerp(w[0], w[weights], pos - lo) / (ga * gb);
                    double const x = m.cutoff + (1 - m.cutoff) * j / (weights - 1);
                    a.extra[k] += gain / 3;
                    quadrature(m.table->gauss4, -1., 1., [&](double u, double f) {
                        leptons::photon(m, a, k, x * (mean + spread * u), .5 * f * gain);
                    });
                }
            }
        }
        return true;
    };
    if (m.gammas) {
        Shell const left = a.shells[k];
        for (int i = 0; i < 12; ++i) {
            if (!collide(left.gamma, bath[i].x, bath[i].w * left.density)) {
                return false;
            }
        }
        for (int j = 0; j < m.freeBins; ++j) {
            Shell const right = a.shells[j];
            if (a.z[j] > 0 && !collide(left.gamma, right.gamma,
                    a.z[j] * left.density * right.density)) {
                return false;
            }
        }
    } else {
        for (int i = 0; i < 12; ++i) {
            for (int j = 0; j <= i; ++j) {
                double const population = (i == j ? 1 : 2) * bath[i].w * bath[j].w * (1 + a.z[0]);
                if (!collide(bath[i].x, bath[j].x, population)) {
                    return false;
                }
            }
        }
    }
    return valid(a.extra[k]);
}

template <bool mark>
__global__ void emit(Model m, Zone *zones) {
    Zone &a = zones[blockIdx.x];
    if (a.status != 0) {
        return;
    }
    bool ok = true;
    for (int k = threadIdx.x; k < m.freeBins; k += blockDim.x) {
        ok &= emission<mark>(m, a, k);
    }
    if (__syncthreads_or(!ok) && threadIdx.x == 0) {
        a.status = -41;
    }
}

// One block integrates the ordered triangle x1<=x2<=x3, including each
// photon once. Split the low-energy pole into logarithmic panels (Lee
// 2020). Sum the 12x10 samples in quadrature order on a single thread.
__global__ void continuum(Model m) {
    int const index = blockIdx.x, tid = threadIdx.x;
    ThreeData const &data = *m.three;
    __shared__ int needed;
    if (tid == 0) {
        needed = data.state[index] == 1;
    }
    __syncthreads();
    if (!needed) {
        return;
    }
    double const s = exp2(index / 8.);
    double const prefactor = 3 * m.alpha * s / (16 * pi);
    Axis const axis(m, s);
    __shared__ Vector x[120];
    __shared__ double weight[120], sums[weights];
    if (tid < weights) {
        sums[tid] = 0;
    }
    bool ok = true;
    double upper = .5;
    for (;;) {
        bool const last = !(m.cutoff < upper);
        double const lower = last ? fmax(m.cutoff, .5) : fmax(m.cutoff, upper / 16);
        RuleNode const q = m.table->gauss12[tid / 10];
        RuleNode a = last ? map(q, lower, 2. / 3) : map(q, log(lower), log(upper));
        if (!last) {
            a.x = exp(a.x);
            a.w *= a.x;
        }
        RuleNode const b = map(m.table->gauss10[tid % 10], fmax(a.x, 1 - a.x), 1 - a.x / 2);
        x[tid] = Vector{a.x, b.x, 1 + ((1 - b.x) - a.x)};
        weight[tid] = prefactor * a.w * b.w * axis.average(x[tid]);
        __syncthreads();
        if (tid == 0) {
            for (int p = 0; p < 120; ++p) {
                ok &= valid(weight[p]);
                for (int i = 0; i < 3; ++i) {
                    double const y = (weights - 1) * (x[p][i] - m.cutoff) / (1 - m.cutoff);
                    int const j = int(clamp(y, 0., weights - 2.));
                    double const f = clamp(y - j, 0., 1.);
                    sums[j] += weight[p] * (1 - f);
                    sums[j + 1] += weight[p] * f;
                }
            }
        }
        __syncthreads();
        if (last) {
            break;
        }
        upper = lower;
    }
    if (tid < weights) {
        data.continuum[index * weights + tid] = sums[tid];
        ok &= valid(sums[tid]);
    }
    int const failed = __syncthreads_or(!ok);
    if (tid == 0) {
        data.state[index] = failed ? -1 : 2;
    }
}

// Project photon *numbers* to the fluid energy grid for isotropic
// collisions. The directional path keeps separate lab counts. Drop zero
// angular weights before enumerating triples, preserving lexicographic order.
__device__ int populations(Model const &m, Zone const &a, double *knots,
    double *counts, int *active) {
    int size = 0;
    for (int g = 0; g < m.n; ++g) {
        knots[g] = m.bands[g].photon / m.rest;
        if (!(knots[g] > 0 && isfinite(knots[g]))) {
            return -1;
        }
        counts[g] = 0;
    }
    for (int g = 0; g < m.n; ++g) {
        double const number = a.state[std::size_t(g) * m.fields] / knots[g];
        for (int j = 0; j < m.m; ++j) {
            int const i = g * m.m + j;
            double const f = a.nodes[i].fraction;
            if (m.anisotropicThreePhoton) {
                counts[i] = f * number;
                if (!valid(counts[i])) {
                    return -1;
                }
                if (counts[i] > 0) {
                    active[size++] = i;
                }
            } else {
                double const d = a.rays[j].doppler;
                double const weight = d * f * number;
                leptons::split(knots, m.n, d * knots[g],
                    [&](int h, double p) { counts[h] += p * weight; });
            }
        }
    }
    if (!m.anisotropicThreePhoton) {
        for (int g = 0; g < m.n; ++g) {
            if (!valid(counts[g])) {
                return -1;
            }
        }
        return m.n;
    }
    return size;
}

struct Event {
    int i, j, k;
    double scale;
};

__device__ bool sample(Model const &m, Zone const &a, Triple trip, std::size_t index,
    int const *active, double const *knots, double const *counts, double scale,
    int channels, double *row, Event &event) {
    int i = trip.i, j = trip.j, k = trip.k;
    double const weight = scale * (i == k ? 1 : i == j || j == k ? 3 : 6);
    for (int l = 0; l < channels; ++l) {
        row[l] = 0;
    }
    if (m.anisotropicThreePhoton) {
        i = active[i];
        j = active[j];
        k = active[k];
        Vector const e{knots[i / m.m], knots[j / m.m], knots[k / m.m]};
        event = {i, j, k, weight / (e[0] * e[1] * e[2])};
        return valid(event.scale) && directional(m, a.rays[i % m.m], a.rays[j % m.m],
            a.rays[k % m.m], e, row, channels);
    }
    if ((counts[i] == 0) + (counts[j] == 0) + (counts[k] == 0) >= 2) {
        return true;
    }
    event = {i, j, k, weight};
    if (!m.three->entries) {
        return isotropic(m, knots[k], knots[j], knots[i], row);
    }
    for (int l = 0; l < m.freeBins; ++l) {
        row[l] = m.three->inverse[index * m.freeBins + l];
    }
    return row[0] >= 0;
}

// Charge two thirds to the lepton source. The remaining one third is an
// actual photon number sink in the donor diagonal. For transported leptons,
// project the same reaction onto all independent angular components.
__device__ bool apply(Model const &m, Zone &a, int g, double const *knots,
    double const *loss, int channels) {
    bool ok = true;
    for (int j = 0; j < m.m; ++j) {
        int const i = g * m.m + j;
        Node &node = a.nodes[i];
        double const d = a.rays[j].doppler;
        auto const update = [&](int h, double f) {
            double const *row = loss + std::size_t(h) * channels;
            double sum = 0;
            for (int l = 0; l < m.freeBins; ++l) {
                double const rate = m.anisotropicThreePhoton ? row[l] : d * f * row[l];
                std::size_t const b = std::size_t(l) * m.n + g;
                a.injection[b] += (2. / 3) * node.fraction * rate;
                if (m.leptonTransport && m.anisotropicThreePhoton) {
                    for (int q = 0; q < m.fields - 1; ++q) {
                        double &value = a.photonFlux[b * (m.fields - 1) + q];
                        value += (2. / 3) * node.fraction * row[m.freeBins + (m.fields - 1) * l + q];
                        ok &= isfinite(value);
                    }
                }
                ok &= valid(rate) && valid(a.injection[b]);
                sum += rate;
            }
            node.loss += sum;
            a.absorption[g] += node.fraction * sum / 3;
            ok &= valid(node.loss) && valid(a.absorption[g]);
        };
        if (m.anisotropicThreePhoton) {
            update(i, 1.);
        } else {
            leptons::split(knots, m.n, d * knots[g], update);
        }
    }
    return ok;
}

constexpr int threads = 64;

struct Scratch {
    double *values;
    std::size_t stride;
    int n, channels;
};

// A block streams one tile of unordered triples at a time. Each thread
// integrates a whole event before the channel owners add all three legs,
// even when two or three of the legs have the same index.
__global__ void inverse(Model m, Zone *zones, Scratch tmp) {
    Zone &a = zones[blockIdx.x];
    if (a.status != 0) {
        return;
    }
    int const tid = threadIdx.x, channels = tmp.channels;
    double *knots = tmp.values + blockIdx.x * tmp.stride;
    double *counts = knots + m.n;
    double *loss = counts + tmp.n;
    double *tile = loss + std::size_t(tmp.n) * channels;
    int *active = m.three->indices ? m.three->indices + std::size_t(blockIdx.x) * tmp.n : nullptr;
    __shared__ int size;
    __shared__ Event events[threads];
    if (tid == 0) {
        size = populations(m, a, knots, counts, active);
    }
    for (std::size_t l = tid; l < std::size_t(tmp.n) * channels; l += threads) {
        loss[l] = 0;
    }
    __syncthreads();
    double const scale = (m.chi * a.w / m.b) * a.density * (pi * m.alpha / 32);
    bool ok = size >= 0 && valid(scale);
    Triple trip{};
    trip.advance(size, tid);
    std::size_t index = tid;
    while (__syncthreads_or(trip.i < size)) {
        Event &event = events[tid];
        event = {};
        if (trip.i < size) {
            ok &= sample(m, a, trip, index, active, knots, counts, scale, channels,
                tile + std::size_t(tid) * channels, event);
        }
        __syncthreads();
        for (int l = tid; l < channels; l += threads) {
            for (int r = 0; r < threads; ++r) {
                Event const e = events[r];
                if (e.scale == 0) {
                    continue;
                }
                double const value = tile[std::size_t(r) * channels + l];
                double const rate = m.anisotropicThreePhoton ? e.scale * value : value * e.scale;
                loss[std::size_t(e.i) * channels + l] += rate * counts[e.j] * counts[e.k];
                loss[std::size_t(e.j) * channels + l] += rate * counts[e.i] * counts[e.k];
                loss[std::size_t(e.k) * channels + l] += rate * counts[e.i] * counts[e.j];
            }
        }
        trip.advance(size, threads);
        index += threads;
    }
    if (__syncthreads_or(!ok)) {
        if (tid == 0) {
            a.status = -42;
        }
        return;
    }
    for (int g = tid; g < m.n; g += threads) {
        ok &= apply(m, a, g, knots, loss, channels);
    }
    if (__syncthreads_or(!ok) && tid == 0) {
        a.status = -42;
    }
}

} // namespace three

void launchThree(Model m, Zone *zones, int count) {
    if (count == 0 || m.cutoff == 0 || m.chi == 0) {
        return;
    }
    if (!m.three || !zones || count < 0) {
        throw std::invalid_argument("Missing CUDA three-photon batch");
    }
    three::emit<true><<<count, 32>>>(m, zones);
    grrad::detail::checkCuda(cudaGetLastError());
    three::continuum<<<three::rows, 120>>>(m);
    grrad::detail::checkCuda(cudaGetLastError());
    three::emit<false><<<count, 32>>>(m, zones);
    grrad::detail::checkCuda(cudaGetLastError());
}

std::size_t inverseStride(Model const &m) {
    if (!m.inverseThreePhoton || m.chi == 0) {
        return 0;
    }
    std::size_t const n = std::size_t(m.n) * (m.anisotropicThreePhoton ? m.m : 1);
    std::size_t const channels = std::size_t(m.freeBins) *
        (m.anisotropicThreePhoton && m.leptonTransport ? m.fields : 1);
    return m.n + n + (n + three::threads) * channels;
}

void launchInverse(Model m, Zone *zones, int count, double *scratch, std::size_t capacity) {
    std::size_t const stride = inverseStride(m);
    if (!m.three || !zones || count < 0 || !stride || capacity < stride || !scratch) {
        throw std::invalid_argument("Invalid inverse three-photon batch");
    }
    int const n = m.n * (m.anisotropicThreePhoton ? m.m : 1);
    int const channels = m.freeBins * (m.anisotropicThreePhoton && m.leptonTransport ? m.fields : 1);
    three::Scratch const tmp{scratch, stride, n, channels};
    for (int first = 0; first < count;) {
        int const size = std::min<std::size_t>(count - first, capacity / stride);
        three::inverse<<<size, three::threads>>>(m, zones + first, tmp);
        grrad::detail::checkCuda(cudaGetLastError());
        first += size;
    }
}

} // namespace grrad::gpu::collisions
