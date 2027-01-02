// Device counterpart of photon_pairs.hpp and kinetic_angles.hpp for 3D
// gamma + gamma <-> e+ + e-. Energies are in units of the electron rest mass.
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <stdexcept>

#include <cuda_runtime.h>

#include "compton_deposition.hpp"
#include "grrad_cuda_kinetics.hpp"
#include "grrad_cuda_ps.hpp"
#include "grrad_cuda_shells.cuh"
#include "grrad_cuda_three.hpp"
#include "grrad_device.hpp"

namespace grrad::gpu::collisions {
namespace {

__device__ double square(double x) {
    return x * x;
}

__device__ bool positive(double x) {
    return x > 0 && isfinite(x);
}

__device__ bool nonnegative(double x) {
    return x >= 0 && isfinite(x);
}

__device__ RuleNode map(RuleNode q, double low, double high) {
    double const half = (high - low) / 2;
    return {low + half * (1 + q.x), half * q.w};
}

// s sigma_BW / sigma_T. Keeping s-1 resolves the cold thermal line.
__device__ double cross(double excess) {
    if (excess <= 0) {
        return 0;
    }
    double const inverse = 1 / (1 + excess);
    double const v = sqrt(excess * inverse);
    return .375 * ((3 - square(square(v))) * (log1p(v) + .5 * log1p(excess))
        - v * (1 + inverse));
}

// Number-conserving linear splitting with open tails on the gamma grid
// (production) or union of Doppler-shifted photon grids (annihilation).
struct Histogram {
    double const *knots;
    std::size_t count;
    double *data;
    std::size_t stride;
    double factor;

    __device__ void add(double x, double weight) const {
        std::size_t lo = 0, hi = count;
        while (lo < hi) {
            std::size_t const mid = lo + (hi - lo) / 2;
            if (knots[mid] < x) {
                lo = mid + 1;
            } else {
                hi = mid;
            }
        }
        if (lo == 0) {
            data[0] += factor * weight;
        } else if (lo == count) {
            data[(lo - 1) * stride] += factor * weight;
        } else {
            double const f = (x - knots[lo - 1]) / (knots[lo] - knots[lo - 1]);
            data[(lo - 1) * stride] += factor * (weight * (1 - f));
            data[lo * stride] += factor * (weight * f);
        }
    }
};

__device__ double binaryAngles(Table const &table, double s, double v, RuleNode *angles) {
    double const limit = asinh(sqrt(s - 1)), inv = 1 / s;
    double norm = 0;
#pragma unroll
    for (int i = 0; i < 6; ++i) {
        RuleNode const q = map(table.gauss6[i], 0., 1.);
        double const t = tanh(limit * q.x);
        double const d = fmax(inv, (1 - t) * (1 + t));
        double const weight = q.w * (1 + t * t + 2 * inv * (1 - inv / d));
        angles[i] = {v > 0 ? fmin(t / v, 1.) : q.x, weight};
        norm += weight;
    }
    return norm;
}

// Vurm & Poutanen (2009), Eq. 2-35. Resolve the outgoing COM angular
// distribution once, normalized separately from the total reaction rate.
__device__ bool spectrum(Table const &table, Histogram out, double rate, double s,
    double v, double mean, double width, double axial, double floorEnergy) {
    if (!nonnegative(rate) || !positive(mean) || !nonnegative(width) || !isfinite(axial)) {
        return false;
    }
    if (width == 0) {
        out.add(mean, rate);
        return true;
    }
    axial = fmin(fabs(axial), width);
    double const side = sqrt((width - axial) * (width + axial));
    int const count = side == 0 ? 1 : axial == 0 ? 2 : 4;
    RuleNode angles[6];
    double const norm = binaryAngles(table, s, v, angles);
    if (!positive(norm) || !nonnegative(side)) {
        return false;
    }
    // The paired azimuths keep the mean energy exact at any width.
#pragma unroll
    for (int i = 0; i < 6; ++i) {
        double const mu = angles[i].x;
        double const parallel = axial * mu;
        double const transverse = side * sqrt((1 - mu) * (1 + mu));
        double const weight = rate * (.5 * (angles[i].w / norm) / count);
        for (int j = 0; j < count; ++j) {
            double const c = j == 0 || j == 3 ? .9238795325112867 : .3826834323650898;
            double const delta = fabs(fma(transverse, j < 2 ? c : -c, parallel));
            double const low = fmax(floorEnergy, mean - delta);
            out.add(low, weight);
            out.add(2 * mean - low, weight);
        }
    }
    return true;
}

// Reconstruct the canonical ordering of a photon pair even when this
// thread owns the second donor. This fixes the axes of the COM quadrature.
__device__ bool directed(Model const &p, Ray const &a, Ray const &d, double eg, double eh,
    double s, double rate, double factor, bool reverse, double *column) {
    double h[3];
    for (int k = 0; k < 3; ++k) {
        h[k] = .5 * (eg * a.lab[k] + eh * d.lab[k]);
    }
    double const root = sqrt(s), v = sqrt((s - 1) / s);
    leptons::PairBoost const boost(h, .5 * (eg + eh), root, reverse ? d.lab : a.lab,
        reverse ? eh : eg, root);
    RuleNode angles[6];
    double const norm = binaryAngles(*p.table, s, v, angles);
    if (!positive(norm)) {
        return false;
    }
    for (auto const &angle : angles) {
        double const mu = angle.x;
        boost.azimuth(v, mu, sqrt((1 - mu) * (1 + mu)), angle.w / norm,
            [&](double gamma, double weight, double const *dir) {
                leptons::split(p.gammas, p.freeBins, gamma, [&](int k, double f) {
                    double const gain = factor * (rate * weight * f);
                    double *row = column + k * p.fields;
                    row[0] += gain;
                    leptons::deposit(row + 1, p.fields, dir, gain);
                });
            });
    }
    return true;
}

// Each thread owns the donor loss and a private injection column. Enumerate
// both orders of a pair so each update has one writer, even within a band.
// The diagonal is exactly zero for coincident 3D directions.
__device__ bool produce(Model const &p, Zone const &z, int g, int i, double *column,
    std::size_t stride) {
    Ray const &a = z.rays[i];
    Node &left = z.nodes[std::size_t(g) * p.m + i];
    double const eg = p.bands[g].photon / p.rest, factor = p.chi * z.w / p.b;
    double loss = left.loss;
    for (int h = 0; h < p.n; ++h) {
        double const eh = p.bands[h].photon / p.rest;
        double const product = eg * eh;
        if (product <= 1) {
            continue;
        }
        double const bRate = factor * z.state[std::size_t(h) * p.fields] / eh;
        double const half = .5 * product;
        if (!nonnegative(bRate) || !positive(half)) {
            return false;
        }
        if (bRate == 0) {
            continue;
        }
        for (int j = 0; j < p.m; ++j) {
            Ray const &d = z.rays[j];
            double const center = .5 * (square(a.lab[0] - d.lab[0]) + square(a.lab[1] - d.lab[1])
                + square(a.lab[2] - d.lab[2]));
            double const s = half * center;
            if (s <= 1) {
                continue;
            }
            double const rate = cross(s - 1) / half;
            Node const &right = z.nodes[std::size_t(h) * p.m + j];
            loss += rate * bRate * right.fraction;
            double const common = left.fraction * right.fraction;
            if (!p.gammas) {
                column[0] += common * bRate * rate;
            } else if (p.leptonTransport && common > 0) {
                if (!directed(p, a, d, eg, eh, s, rate, common * bRate,
                        g > h || (g == h && i > j), column)) {
                    return false;
                }
            } else if (common > 0) {
                double const x1 = eg * a.doppler, x2 = eh * d.doppler;
                double const mean = .5 * (x1 + x2), v = sqrt((s - 1) / s);
                double const width = v * sqrt(fmax(0., mean * mean - s));
                Histogram const out{p.gammas, std::size_t(p.freeBins), column, stride, common * bRate};
                if (!spectrum(*p.table, out, rate, s, v, mean, width, .5 * v * (x1 - x2), 1.)) {
                    return false;
                }
            }
        }
    }
    left.loss = loss;
    return nonnegative(loss);
}

// Project monotonically increasing comoving energies into the lab spectrum.
struct Projection {
    double *row;
    int receiver;

    __device__ bool add(Model const &p, double energy, double weight) {
        if (!positive(energy) || !nonnegative(weight)) {
            return false;
        }
        radiation::angular::depositPhoton(row, 1, p.bands, p.n, energy, weight, receiver);
        return true;
    }
};

__device__ double solidAngle(Ray const &ray) {
    return ray.weight * (1 + 1 / square(ray.doppler));
}

// The two Jüttner rules use the same two radial intervals. A thermal line
// uses 24 radial nodes. Kinetic shells see 12 bath nodes plus the other
// occupied shells. Compute each rule only once per zone.
struct Radial {
    RuleNode nodes[24];
    double normalization;
};

template <int order>
__device__ bool radial(Radial &rule, RuleNode const *points, double theta) {
    double norm = 0;
    for (int i = 0; i < 2 * order; ++i) {
        RuleNode const q = i < order ? map(points[i], 0., 2.5) : map(points[i - order], 2.5, 7.);
        double const u = q.x, u2 = u * u;
        if constexpr (order == 6) {
            double const t = theta * u2;
            double const w = q.w * u2 * (1 + t) * sqrt(2 + t) * exp(-u2);
            rule.nodes[i] = {1 + t, w};
            norm += w;
        } else {
            double const w = q.w * u * exp(-u2), y = theta * u * u;
            norm += w * u * (1 + y) * sqrt(2 + y);
            rule.nodes[i] = {u2, w};
        }
    }
    if constexpr (order == 6) {
        for (int i = 0; i < 12; ++i) {
            rule.nodes[i].w /= norm;
        }
    } else {
        norm *= 2 * sqrt(theta);
    }
    rule.normalization = norm;
    return positive(norm);
}

// Svensson, Larsson & Poutanen (1996), Eq. (1), transformed as in
// pairs::line. Split the four panels again at every moving band boundary.
__device__ bool line(Model const &p, Zone const &z, Radial const &rule, int j, double *row) {
    Ray const &ray = z.rays[j];
    double const d = ray.doppler, theta = z.theta;
    double const scale = .5 * (p.chi / z.w) * (1 + z.z[0]);
    Projection deposit{row, 0};
    double low = -7;
    int g = 0;
    for (int panel = 0; panel < 4; ++panel) {
        double const end = panel == 3 ? 7. : 2.5 * (panel - 1);
        while (low < end) {
            double high = end;
            if (g < p.n) {
                double const x = d * p.bands[g].photon / p.rest;
                double const t = (x - 1) / sqrt(x * theta);
                if (t < end) {
                    ++g;
                    high = t;
                }
            }
            if (low >= high) {
                continue;
            }
            for (int i = 0; i < 12; ++i) {
                RuleNode const q = map(p.table->gauss12[i], low, high);
                double const y = .5 * q.x * sqrt(theta);
                double const root = sqrt(1 + y * y) + fabs(y);
                double const x = y < 0 ? 1 / square(root) : square(root);
                double const dx = 2 * x * sqrt(x * theta) / (1 + x);
                double integral = 0;
                for (int k = 0; k < 24; ++k) {
                    RuleNode const r = rule.nodes[k];
                    integral += r.w * cross(x * theta * r.x);
                }
                double const photons = dx * (4 * x / square(rule.normalization)) *
                    exp(-square(q.x)) * integral;
                if (!deposit.add(p, x * p.rest / d, scale * q.w * photons)) {
                    return false;
                }
            }
            low = high;
        }
    }
    double const omega = solidAngle(ray);
    for (int i = 0; i < p.n; ++i) {
        row[i] *= omega;
    }
    return true;
}

// Parallel rank merge (Satish, Harris & Garland 2009). Each fluid ray
// contributes an already sorted list. Tie-break by ray index so equal knots
// occupy distinct slots. A lower-bound split never interpolates between
// equal neighbors and all copies project to the same lab energy.
__device__ void mergeKnot(Model const &p, Zone const &z, std::size_t slot) {
    int const g = int(slot % p.n), j = int(slot / p.n) * 2 + 1;
    double const value = z.rays[j].doppler * p.bands[g].photon / p.rest;
    std::size_t rank = g;
    for (int i = 1; i < p.m; i += 2) {
        if (i == j) {
            continue;
        }
        double const d = z.rays[i].doppler;
        int lo = 0, hi = p.n;
        while (lo < hi) {
            int const mid = lo + (hi - lo) / 2;
            double const x = d * p.bands[mid].photon / p.rest;
            if (x < value || (x == value && i < j)) {
                lo = mid + 1;
            } else {
                hi = mid;
            }
        }
        rank += lo;
    }
    z.pairScratch[rank] = value;
}

// Isotropic Møller rate times the reverse cross section. Detailed
// balance gives the finite limit 3/8 as the relative speed vanishes.
__device__ bool collide(Table const &table, Histogram out, double scale, double ga,
    double gb, double population) {
    double const pa = sqrt((ga - 1) * (ga + 1)), pb = sqrt((gb - 1) * (gb + 1));
    double const mean = .5 * (ga + gb);
    int const count = pa * pb == 0 ? 1 : 6;
    for (int i = 0; i < count; ++i) {
        RuleNode const q = count == 1 ? RuleNode{0., 2.} : map(table.gauss6[i], -1., 1.);
        double const invariant = .5 * (1 + ga * gb - pa * pb * q.x);
        if (!isfinite(invariant)) {
            return false;
        }
        double const s = fmax(1., invariant);
        double const v = sqrt((s - 1) / s);
        double const rate = (s > 1 ? cross(s - 1) / v : .375) / ga / gb;
        double const norm = scale * population * (.5 * q.w);
        double const width = sqrt(fmax(0., mean * mean - s));
        double const axial = v > 0 ? .5 * (ga - gb) / v : width;
        if (!spectrum(table, out, norm * rate, s, v, mean, width, axial, s / (mean + width))) {
            return false;
        }
    }
    return true;
}

__device__ bool annihilate(Model const &p, Zone const &z, Radial const &bath,
    std::size_t k, std::size_t stride) {
    Histogram const out{z.pairScratch, stride, z.pairScratch + (k + 1) * stride, 1, 1.};
    auto const incident = z.shells[k];
    double const ga = incident.gamma, scale = p.chi / z.w;
    for (int i = 0; i < 12; ++i) {
        RuleNode const q = bath.nodes[i];
        if (!collide(*p.table, out, scale, ga, q.x, q.w * incident.density)) {
            return false;
        }
    }
    for (int j = 0; j < p.freeBins; ++j) {
        auto const target = z.shells[j];
        if (z.z[j] > 0 && !collide(*p.table, out, scale, ga, target.gamma,
                z.z[j] * incident.density * target.density)) {
            return false;
        }
    }
    return true;
}

__device__ bool project(Model const &p, Zone const &z, std::size_t k, int j,
    double *row, std::size_t stride) {
    Ray const &ray = z.rays[j];
    double const *histogram = z.pairScratch + (k + 1) * stride;
    double const omega = solidAngle(ray);
    Projection deposit{row, 0};
    for (std::size_t i = 0; i < stride; ++i) {
        double const energy = z.pairScratch[i] * p.rest / ray.doppler;
        if (!deposit.add(p, energy, omega * histogram[i])) {
            return false;
        }
    }
    return true;
}

__device__ bool invalid(Zone &z, bool localFailure) {
    if (__syncthreads_or(localFailure)) {
        if (threadIdx.x == 0) {
            z.status = -21;
        }
        return true;
    }
    return false;
}

__device__ bool valid(Model const &p, Zone const &z) {
    bool ok = positive(z.theta) && positive(z.w);
    for (int i = threadIdx.x; i < p.m; i += blockDim.x) {
        Ray const &a = z.rays[i];
        ok &= positive(a.doppler) && nonnegative(a.weight);
        for (int d = 0; d < 3; ++d) {
            ok &= isfinite(a.lab[d]);
        }
    }
    for (std::size_t k = threadIdx.x; k < std::size_t(p.bins); k += blockDim.x) {
        ok &= nonnegative(z.z[k]);
        if (p.gammas && k < p.freeBins) {
            double const gamma = p.gammas[k];
            ok &= gamma >= 1 && isfinite(gamma) && (k == 0 || gamma > p.gammas[k - 1]);
        }
    }
    for (std::size_t i = threadIdx.x; i < std::size_t(p.m) * p.n; i += blockDim.x) {
        ok &= nonnegative(z.nodes[i].fraction) && nonnegative(z.nodes[i].loss);
        std::size_t const g = i / p.m;
        if (i % p.m == 0) {
            ok &= positive(p.bands[g].photon) && (g == 0 || p.bands[g - 1].photon < p.bands[g].photon)
                && nonnegative(z.state[g * p.fields]);
        }
        if (i % 2) {
            ok &= positive(z.rays[i % p.m].doppler * p.bands[g].photon / p.rest);
        }
    }
    return ok;
}

__device__ void clear(double *p, int n) {
    for (int i = threadIdx.x; i < n; i += blockDim.x) {
        p[i] = 0;
    }
}

// Prepare the common emission grid once per iteration. All enabled
// channels accumulate into one histogram per donor before projection.
__global__ void initialize(Model p, Zone *zones) {
    Zone &z = zones[blockIdx.x];
    if (z.status || invalid(z, !valid(p, z))) {
        return;
    }
    int const stride = p.m / 2 * p.n, flux = p.packedBins() - p.bins;
    clear(z.extra, p.bins);
    clear(z.injection, p.bins * p.n);
    clear(z.annihilation, stride * p.bins);
    clear(z.photonFlux, flux * p.n);
    if (z.photoFlux) {
        clear(z.photoFlux, flux * (p.bins - p.freeBins));
    }
    if (z.transitions) {
        clear(z.transitions, p.bins * p.bins);
    }
    if (z.pairScratch) {
        for (int i = threadIdx.x; i < stride; i += blockDim.x) {
            mergeKnot(p, z, i);
        }
        clear(z.pairScratch + stride, stride * p.bins);
    }
    for (int k = threadIdx.x; k < p.freeBins; k += blockDim.x) {
        z.shells[k] = leptons::fluidShell(p, z, k);
    }
}

__global__ void emitTwo(Model p, Zone *zones) {
    Zone &z = zones[blockIdx.x];
    if (z.status) {
        return;
    }
    __shared__ Radial rule;
    bool ok = true;
    if (threadIdx.x == 0) {
        ok = p.gammas ? radial<6>(rule, p.table->gauss6, z.theta)
                      : radial<12>(rule, p.table->gauss12, z.theta);
    }
    if (invalid(z, !ok)) {
        return;
    }
    if (p.gammas) {
        for (int k = threadIdx.x; k < p.freeBins; k += blockDim.x) {
            ok &= annihilate(p, z, rule, k, p.m / 2 * p.n);
        }
    } else {
        for (int i = threadIdx.x; i < p.m / 2; i += blockDim.x) {
            ok &= line(p, z, rule, 2 * i + 1, z.annihilation + i * p.n);
        }
    }
    invalid(z, !ok);
}

__global__ void emission(Model p, Zone *zones) {
    Zone &z = zones[blockIdx.x];
    if (z.status) {
        return;
    }
    int const half = p.m / 2, stride = half * p.n;
    bool ok = true;
    if (z.pairScratch) {
        for (int r = threadIdx.x; r < half * p.bins; r += blockDim.x) {
            ok &= project(p, z, r / half, 2 * (r % half) + 1, z.annihilation + r * p.n, stride);
        }
        if (invalid(z, !ok)) {
            return;
        }
    }
    for (int k = threadIdx.x; k < p.bins; k += blockDim.x) {
        double *output = z.output + k * p.n;
        for (int g = 0; g < p.n; ++g) {
            output[g] = 0;
        }
        double decay = 0;
        for (int i = 0; i < stride; ++i) {
            double const value = z.annihilation[k * stride + i];
            output[i % p.n] += value;
            decay += value;
        }
        z.decay[k] = fmax(0., decay - z.extra[k]);
        ok &= nonnegative(decay) && nonnegative(z.extra[k]);
    }
    invalid(z, !ok);
}

// Reuse scattering scratch in strips of adjacent ray pairs. Each lane
// owns two losses and a private spectrum. Reduce in ray order independent
// of tile capacity, preserving any previously assembled inverse sources.
__global__ void production(Model p, Zone *zones, double *scratch, int slots) {
    Zone &z = zones[blockIdx.x];
    if (z.status) {
        return;
    }
    int const fields = p.leptonTransport ? p.fields : 1;
    int const width = p.freeBins * fields, half = p.m / 2;
    double *base = scratch + std::size_t(blockIdx.x) * p.n * slots * width;
    bool ok = true;
    for (int first = 0; first < half; first += slots) {
        int const size = min(slots, half - first);
        for (int i = threadIdx.x; i < p.n * size; i += blockDim.x) {
            int const g = i / size, ray = 2 * (first + i % size);
            double *column = base + std::size_t(i) * width;
            for (int k = 0; k < width; ++k) {
                column[k] = 0;
            }
            ok &= produce(p, z, g, ray, column, 1);
            ok &= produce(p, z, g, ray + 1, column, 1);
        }
        if (invalid(z, !ok)) {
            return;
        }
        for (int i = threadIdx.x; i < width * p.n; i += blockDim.x) {
            int const g = i / width, k = i % width / fields, f = i % fields;
            int const index = k * p.n + g;
            auto &dst = f ? z.photonFlux[index * (fields - 1) + f - 1] : z.injection[index];
            double sum = dst;
            for (int j = 0; j < size; ++j) {
                sum += base[(std::size_t(g) * size + j) * width + i % width];
            }
            dst = sum;
            ok &= f ? isfinite(sum) : nonnegative(sum);
        }
        if (invalid(z, !ok)) {
            return;
        }
    }
}

} // namespace

void launchPairs(Model m, Zone *zones, int count, double *scratch, std::size_t capacity) {
    using grrad::detail::checkCuda;
    initialize<<<count, 64>>>(m, zones);
    checkCuda(cudaGetLastError());
    if (m.ps) {
        launchPs(m, zones, count);
    }
    if (m.chi > 0) {
        emitTwo<<<count, 64>>>(m, zones);
        checkCuda(cudaGetLastError());
        if (m.cutoff > 0) {
            launchThree(m, zones, count);
        }
    }
    emission<<<count, 64>>>(m, zones);
    checkCuda(cudaGetLastError());
    if (m.chi == 0) {
        return;
    }
    if (m.photoionization) {
        launchPhoto(m, zones, count);
    }
    if (m.inverseThreePhoton) {
        launchInverse(m, zones, count, scratch, capacity);
    }
    std::size_t const row = std::size_t(count) * m.n * m.freeBins * (m.leptonTransport ? m.fields : 1);
    if (!row || capacity < row || !scratch) {
        throw std::invalid_argument("Insufficient GR CUDA pair production scratch space");
    }
    int const slots = std::min<std::size_t>(m.m / 2, capacity / row);
    production<<<count, 128>>>(m, zones, scratch, slots);
    checkCuda(cudaGetLastError());
}

} // namespace grrad::gpu::collisions
