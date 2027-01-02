// Local implicit angular Compton, pair and bound-state exchange. All band,
// lepton and material iterates stay in the local Eulerian frame on device.
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <stdexcept>
#include <string>
#include <vector>

#include <cuda_runtime.h>

#include "grrad_cuda_angular.cuh"
#include "grrad_cuda_kinetics.hpp"
#include "grrad_cuda_material.cuh"
#include "grrad_cuda_ps.hpp"
#include "grrad_cuda_scatter.cuh"
#include "grrad_cuda_shells.cuh"
#include "grrad_cuda_three.hpp"
#include "grrad_device.hpp"

namespace grrad::gpu::collisions {
namespace {

using grrad::detail::DeviceArray;
using grrad::detail::checkCuda;

// Use the same layout calculation to count host-side and carve on device.
struct Workspace {
    double *data;
    std::size_t used = 0;

    __host__ __device__ double *take(std::size_t n) {
        auto *p = data && n ? data + used : nullptr;
        used += n;
        return p;
    }

    __host__ __device__ void assign(Model const &m, Zone &a) {
        std::size_t const n = m.n, b = m.bins, f = m.fields;
        a.initial = take(n * f);
        a.state = take(n * f);
        a.rates = take(n * f);
        a.z = take(b);
        a.trial = take(b);
        a.pairRates = take(m.rate ? b : 0);
        a.decay = take(b);
        a.absorption = take(n);
        a.extra = take(b);
        a.transitions = take(m.ps || m.cooling ? b * b : 0);
        std::size_t const flux = m.packedBins() - b;
        a.flux = take(flux);
        a.trialFlux = take(flux);
        a.fluxRate = take(m.rate ? flux : 0);
        a.photonFlux = take(flux * n);
        a.photoFlux = take(m.photoionization ? flux * (b - m.freeBins) : 0);
        a.moments = take(m.m * f);
        a.gain = take(n * n * f);
        a.annihilation = take(b * (m.m / 2) * n);
        a.injection = take(b * n);
        a.output = take(b * n);
        a.matrix = take((n + b) * (n + b));
        a.energy = take(n + b);
        a.inverse = take(n + b);
        a.pairScratch = take(m.gammas || m.ps || m.cutoff > 0 ? (1 + b) * (m.m / 2) * n : 0);
    }
};

__global__ void start(Model m, Zone *zones, int count, Local *local, double *photons,
    double *pairs, double dt, double *data, std::size_t stride, Ray *rays,
    Node *nodes, Particle *particles, Shell *shells) {
    std::size_t const i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= count) {
        return;
    }
    Zone &a = zones[i];
    a.status = -1;
    Workspace{data + i * stride}.assign(m, a);
    a.local = local + i;
    a.answer = photons + i * m.n * m.fields;
    a.abundance = pairs ? pairs + i * m.packedBins() : nullptr;
    a.shells = shells ? shells + i * m.freeBins : nullptr;
    a.rays = rays + i * m.m;
    a.nodes = nodes + i * m.m * m.n;
    a.particles = particles + i * 96;
    if (
#ifndef NDEBUG
        !isfinite(a.local->lapse) ||
#endif
        !(a.local->lapse > 0)) {
        return;
    }
    a.dt = dt * a.local->lapse;
    a.step = a.dt * m.c;
    a.unit = a.local->density * (m.c * m.c);
    for (int k = 0; k < m.bins; ++k) {
        a.z[k] = a.abundance[k];
    }
    for (int k = 0; k < m.packedBins() - m.bins; ++k) {
        a.flux[k] = a.abundance[m.bins + k];
        a.trialFlux[k] = 0;
        if (m.rate) {
            a.fluxRate[k] = 0;
        }
    }
    if (m.inverseThreePhoton) {
        int e;
        double const d = frexp(a.local->density, &e);
        a.density = ldexp(d * m.quantumMantissa, m.quantumExponent + e);
        if (!(a.density > 0 && isfinite(a.density))) {
            return;
        }
    }
    if (!initMaterial(m, a)) {
        return;
    }
    if (!m.rate && a.dt == 0) {
        a.status = 1;
        return;
    }
    double peak = .8 * .8;
    for (double &v : a.pole) {
        v = 0;
    }
    for (int g = 0; g < m.n; ++g) {
        int const offset = g * m.fields;
        auto *u = a.state + offset;
        for (int k = 0; k < m.fields; ++k) {
            u[k] = a.initial[offset + k] = a.answer[offset + k] / a.unit;
            if (!(isfinite(u[k]) && fabs(u[k]) <= (1 + 1e-12) * u[0])) {
                return;
            }
        }
        if (u[0] > 0) {
            double const f[3]{u[1] / u[0], u[2] / u[0], u[3] / u[0]};
            double const length = angular::dot(f, f);
            if (length > peak) {
                for (int k = 0; k < 3; ++k) {
                    a.pole[k] = f[k];
                }
                peak = length;
            }
        }
    }
    a.pole[0] += copysign(sqrt(angular::dot(a.pole, a.pole)), a.pole[0]);
    a.status = 0;
}

__global__ void prepare(Model m, Zone *zones, int count) {
    int const i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i < count && !zones[i].status) {
        Zone &a = zones[i];
        if (!recoverMaterial(m, a)) {
            a.status = -2;
        } else if (m.chi != 0) {
            scatter::electrons(m, a);
        }
    }
}

// Store the strictly positive residual column sum before conservative
// gains and losses are added. Within-band scattering has zero net count.
__global__ void seed(Model m, Zone *zones) {
    auto &a = zones[blockIdx.y];
    int const g = blockIdx.x * blockDim.x + threadIdx.x;
    if (a.status || g >= m.n) {
        return;
    }
    double thermal = 0, absorption = 0;
    for (int i = 0; i < m.m; ++i) {
        auto const &node = a.nodes[g * m.m + i];
        thermal += node.emission;
        absorption += node.loss * node.fraction;
    }
    a.energy[g] = (a.initial[g * m.fields] + a.step * thermal) / m.bands[g].photon;
    a.absorption[g] = absorption;
}

// Positive donor elimination as in kn::eliminate. Store transfer magnitudes
// separately so adding stiff losses cannot round away the identity.
__device__ bool counts(Model const &m, Zone &a, double unit) {
    int const n = m.n, s = n + m.bins;
    for (int i = 0; i < n; ++i) {
        a.matrix[i * s + i] = 1 + a.step * a.absorption[i];
        for (int j = 0; j < n; ++j) {
            if (i != j) {
                a.matrix[i * s + j] = a.step * a.gain[(i * n + j) * m.fields];
            }
        }
    }
    for (int k = 0; k < m.bins; ++k) {
        int const b = n + k;
        a.energy[b] = unit * a.abundance[k];
        for (int j = n; j < s; ++j) {
            a.matrix[b * s + j] = b == j ? 1 : a.transitions ?
                a.step * a.transitions[k * m.bins + j - n] : 0;
        }
        // Lag only the surplus photon in capture and three-body decay.
        double const extra = a.extra[k] > 0 ? a.extra[k] / (a.decay[k] + a.extra[k]) : 0;
        for (int g = 0; g < n; ++g) {
            a.matrix[g * s + b] = a.step * a.injection[k * n + g];
            double const gain = a.step * a.output[k * n + g];
            a.matrix[b * s + g] = gain * (1 - extra);
            a.energy[g] += gain * extra * unit * a.z[k];
        }
    }
    if (a.step == 0) {
        return true;
    }
    for (int k = 0; k < s; ++k) {
        auto const *out = a.matrix + k * s;
        double pivot = out[k];
        for (int j = k + 1; j < s; ++j) {
            pivot += out[j];
        }
        if (!(pivot > 0 && isfinite(pivot))) {
            return false;
        }
        a.inverse[k] = 1 / pivot;
        for (int i = k + 1; i < s; ++i) {
            a.energy[i] += out[i] * a.inverse[k] * a.energy[k];
            auto *row = a.matrix + i * s;
            double const scale = row[k] * a.inverse[k];
            row[i] += scale * out[k];
            for (int j = k + 1; j < s; ++j) {
                if (j != i) {
                    row[j] += scale * out[j];
                }
            }
        }
    }
    for (int i = s; i-- > 0;) {
        double rhs = a.energy[i];
        for (int j = i + 1; j < s; ++j) {
            rhs += a.matrix[j * s + i] * a.energy[j];
        }
        a.energy[i] = rhs * a.inverse[i];
    }
    return true;
}

// Update each angular shape with its maximum directional loss on the
// diagonal. Preserve the same donor and ordinate order as the CPU solver.
__device__ int advance(Model const &m, Zone &a, int it) {
    double const countUnit = 2 * m.b / m.rest;
    if (!counts(m, a, countUnit)) {
        return -3;
    }
    bool done = true;
    double maxLoss = 0;
    for (int k = 0; k < m.bins; ++k) {
        a.trial[k] = a.energy[m.n + k] / countUnit;
        if (!(a.trial[k] >= 0 && isfinite(a.trial[k]))) {
            return -5;
        }
        done &= fabs(a.trial[k] - a.z[k]) <= 3e-13 * a.trial[k];
        if (m.rate) {
            maxLoss = fmax(maxLoss, a.decay[k]);
            double rate = -a.decay[k] * a.trial[k];
            for (int g = 0; g < m.n; ++g) {
                rate += a.injection[k * m.n + g] * a.energy[g] / countUnit;
            }
            a.pairRates[k] = rate;
        }
    }
    if (m.rate && a.transitions) {
        for (int k = 0; k < m.bins; ++k) {
            double loss = a.decay[k];
            for (int l = 0; l < m.bins; ++l) {
                double const rate = a.transitions[k * m.bins + l];
                loss += rate;
                double const flow = rate * a.trial[k];
                a.pairRates[k] -= flow;
                a.pairRates[l] += flow;
            }
            maxLoss = fmax(maxLoss, loss);
        }
    }
    double shell[4]{};
    if (m.leptonTransport) {
        done &= leptons::updateFlux(m, a, countUnit, maxLoss);
        leptons::stress(m, a.trial, a.trialFlux, shell);
    }
    // Keep the CPU subtraction order for near-cancelling transfers.
    auto const candidate = material::mixture(m, a.trial);
    double next[5];
    for (int d = 0; d < 3; ++d) {
        next[d] = a.initialGas[d] + (a.original[d] - shell[d]);
    }
    next[3] = 1 + candidate.mass;
    next[4] = a.initialGas[4] + (a.original[3] - shell[3]);
    next[4] -= candidate.mass - a.initialMass;
    for (int g = 0; g < m.n; ++g) {
        double const photon = m.bands[g].photon;
        double const energy = a.energy[g] * photon;
        auto *rhs = a.rates + g * m.fields;
        for (int f = 0; f < m.fields; ++f) {
            rhs[f] = 0;
        }
        for (int h = 0; h < m.n; ++h) {
            double const weight = a.energy[h] * photon;
            auto const *gain = a.gain + (h * m.n + g) * m.fields;
            for (int f = 0; f < m.fields; ++f) {
                rhs[f] += weight * gain[f];
            }
        }
        double loss = 0;
        for (int i = 0; i < m.m; ++i) {
            auto const &node = a.nodes[g * m.m + i];
            loss = fmax(loss, node.loss);
            double pairGain = 0;
            if (i % 2) {
                for (int k = 0; k < m.bins; ++k) {
                    auto const index = (k * (m.m / 2) + i / 2) * m.n + g;
                    pairGain += a.annihilation[index] * a.energy[m.n + k] * photon;
                }
            }
            double const source = node.emission + pairGain - node.loss * energy * node.fraction;
            for (int f = 0; f < m.fields; ++f) {
                rhs[f] += source * a.moments[i * m.fields + f];
            }
        }
        maxLoss = fmax(maxLoss, loss);
        if (a.dt == 0) {
            continue;
        }
        auto *state = a.state + g * m.fields;
        auto const *initial = a.initial + g * m.fields;
        bool const nonempty = state[0] > 0;
        double const scale = nonempty ? energy / state[0] : 0;
        double const denominator = 1 + a.step * loss;
        for (int f = 0; f < m.fields; ++f) {
            double const shape = nonempty ? scale * state[f] :
                f == 4 || f == 7 ? energy / 3 : f == 16 || f == 23 ? energy / 5 :
                f == 19 ? energy / 15 : 0;
            double const value = f ?
                (initial[f] + a.step * (rhs[f] + loss * shape)) / denominator : energy;
            if (!isfinite(value)) {
                return -4;
            }
            done &= fabs(value - state[f]) <= 3e-13 * energy;
            state[f] = value;
            if (f < 4) {
                next[f ? f - 1 : 4] -= value - initial[f];
            }
        }
    }
    int const result = updateMaterial(m, a, it, done, next, candidate, shell);
    if (result <= 0) {
        return result ? -5 : 0;
    }
    bool const thin = a.step * maxLoss <= 1;
    for (int f = 0; f < m.n * m.fields; ++f) {
        if (m.rate) {
            a.answer[f] = thin ? a.rates[f] * a.unit * m.c :
                (a.state[f] - a.initial[f]) * a.unit / a.dt;
        } else if (a.state[f] != a.initial[f]) {
            a.answer[f] = a.state[f] * a.unit;
        }
#ifndef NDEBUG
        if (!isfinite(a.answer[f])) {
            return -6;
        }
#endif
    }
    for (int k = 0; k < m.bins; ++k) {
        a.abundance[k] = !m.rate ? a.trial[k] : thin ? a.pairRates[k] * m.c :
            (a.trial[k] - a.abundance[k]) / a.dt;
        if (!isfinite(a.abundance[k])) {
            return -7;
        }
    }
    for (int i = 0; i < m.packedBins() - m.bins; ++i) {
        auto &value = a.abundance[m.bins + i];
        value = !m.rate ? a.trialFlux[i] : thin ? a.fluxRate[i] * m.c :
            (a.trialFlux[i] - value) / a.dt;
        if (!isfinite(value)) {
            return -7;
        }
    }
    return a.dt == 0 ? 1 : it + 2;
}

__global__ void finish(Model m, Zone *zones, int count, int it, int *status) {
    int const i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i < count) {
        auto &a = zones[i];
        if (!a.status) {
            a.status = advance(m, a, it);
        }
        status[i] = a.status;
    }
}

} // namespace

int react(Model m, Local *local, double *photons, double *pairs, int count, double dt) {
    DeviceArray<Band> bands(m.n, m.bands);
    DeviceArray<Table> table(1, m.table);
    DeviceArray<double> gammas(m.gammas ? m.freeBins : 0, m.gammas);
    double const highest = m.bands[m.n - 1].photon / m.rest;
    m.bands = bands.get();
    m.table = table.get();
    m.gammas = gammas.get();

    DeviceArray<PsData> ps(m.ps ? 1 : 0, m.ps);
    m.ps = ps.get();
    if (m.relativisticPositronium) {
        launchPsProjection(m, ps.get());
    }
    Zone layout{};
    Workspace workspace{nullptr};
    workspace.assign(m, layout);
    std::size_t const n = m.n;
    std::size_t const bytes = workspace.used * sizeof(double) + sizeof(Zone) +
        m.m * (sizeof(Ray) + n * sizeof(Node)) + 96 * sizeof(Particle) + m.freeBins * sizeof(Shell);
    std::size_t const budget = 16 * 1024 * 1024;
    int const tile = std::min(count, std::max(1, int(budget / bytes)));
    ThreeTables three(m, highest, tile);
    // Bound the redistribution workspace independently of the number of
    // cells. A single pair of rays still needs two n-by-n histograms.
    std::size_t const block = 2 * n * n * tile;
    int const slots = std::min(m.m * (m.m + 1) / 2,
        std::max(1, int(budget / sizeof(double) / block)));
    // Compton, pair production and cooling run consecutively. Reuse the
    // same bounded scratch, with room for at least one donor in each row.
    std::size_t const row = n * tile * m.freeBins * (m.leptonTransport ? m.fields : 1);
    std::size_t const inverse = inverseStride(m);
    std::size_t const capacity = m.chi ? std::max({block * slots, n * m.m + m.freeBins, row, inverse,
        std::min(budget / sizeof(double), std::max(row * (m.m / 2), inverse * tile))}) : 0;
    DeviceArray<double> scratch(capacity), data(workspace.used * tile);
    DeviceArray<Shell> shells(std::size_t(tile) * m.freeBins);
    DeviceArray<Zone> zones(tile);
    DeviceArray<Node> nodes(tile * m.m * n);
    DeviceArray<Ray> rays(tile * m.m);
    DeviceArray<Particle> particles(tile * 96);
    DeviceArray<int> flags(tile);
    std::vector<int> result(tile);
    int iterations = 0;
    for (int first = 0; first < count;) {
        int const size = std::min(tile, count - first);
        int const blocks = (size + 31) / 32;
        auto *z = zones.get();
        start<<<blocks, 32>>>(m, z, size, local + first, photons + first * n * m.fields,
            pairs ? pairs + std::size_t(first) * m.packedBins() : nullptr, dt, data.get(), workspace.used,
            rays.get(), nodes.get(), particles.get(), shells.get());
        checkCuda(cudaGetLastError());
        for (int it = 0; it < 256; ++it) {
            if (dt != 0 || m.rate) {
                prepare<<<blocks, 32>>>(m, z, size);
                checkCuda(cudaGetLastError());
                angular::directions<<<size, 96>>>(m, z);
                checkCuda(cudaGetLastError());
                dim3 const grid(m.n, size);
                angular::invert<<<grid, 128>>>(m, z);
                checkCuda(cudaGetLastError());
                angular::populate<<<grid, 96>>>(m, z);
                checkCuda(cudaGetLastError());
                seed<<<dim3((m.n + 31) / 32, size), 32>>>(m, z);
                checkCuda(cudaGetLastError());
                scatter::launch(m, z, size, scratch.get(), slots);
                if (m.bins) {
                    launchPairs(m, z, size, scratch.get(), capacity);
                    if (m.cooling && m.chi) {
                        launchCooling(m, z, size, scratch.get(), capacity);
                    }
                }
            }
            finish<<<blocks, 32>>>(m, z, size, it, flags.get());
            checkCuda(cudaGetLastError());
            checkCuda(cudaMemcpy(result.data(), flags.get(), size * sizeof(int), cudaMemcpyDeviceToHost));
            bool active = false;
            for (int i = 0; i < size; ++i) {
                if (result[i] < 0) {
                    throw std::domain_error("Invalid CUDA Compton/pair state in cell " +
                        std::to_string(first + i) + " (status " + std::to_string(result[i]) + ")");
                }
                active |= result[i] == 0;
                iterations = std::max(iterations, result[i] - 1);
            }
            if (!active) {
                break;
            }
            if (it == 255) {
                throw std::runtime_error("CUDA Compton/pair exchange did not converge");
            }
        }
        first += size;
    }
    return iterations;
}

} // namespace grrad::gpu::collisions
