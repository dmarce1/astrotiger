#pragma once

#include <cfloat>
#include <cmath>

#include <cuda_runtime.h>

#include "grrad_cuda_kinetics.hpp"
#include "grrad_cuda_ps.hpp"
#include "grrad_cuda_shells.cuh"

namespace grrad::gpu::collisions {
namespace material {

struct Mixture {
    double mass, pressure, thermal;
};

// Comoving, isotropic free leptons. Subtract P_pair / (gamma-1) so
// SRHD pressure recovery returns total pressure (compton_gas.hpp).
__device__ inline Mixture mixture(Model const &p, double const *z) {
    if (p.bins == 0) {
        return {};
    }
    double bound = 0;
    for (int i = p.freeBins; i < p.bins; ++i) {
        bound += z[i] * p.ps->mass[i - p.freeBins];
    }
    if (p.leptonTransport) {
        return {p.b * bound, 0, 0};
    }
    if (!p.gammas) {
        return {2 * p.b * (.5 * bound + z[0]), 0, z[0]};
    }
    Mixture result{.5 * bound, 0, 0};
    for (int i = 0; i < p.freeBins; ++i) {
        double const g = p.gammas[i];
        double const pressure = (g - 1 / g) / 3;
        result.pressure += z[i] * pressure;
        result.mass += z[i] * (g - pressure / (p.gamma - 1));
    }
    result.mass *= 2 * p.b;
    result.pressure *= 2 * p.b;
    return result;
}

// Same power-of-two normalization as hydro_detail::withSafeScale.
__device__ inline double scaling(double const *u) {
    double const energy = fabs(u[4]);
    double const magnitude = fmax(fabs(u[3]), energy);
    if (energy < 0x1p-504 && magnitude < .0625 &&
        fabs(u[0]) < .0625 && fabs(u[1]) < .0625 && fabs(u[2]) < .0625) {
        return 0x1p512;
    }
    if (magnitude >= 0x1p508) {
        int const shift = 507 - ilogb(magnitude);
        return ldexp(1., shift - (shift & 1));
    }
    return 1;
}

// Wu & Tang (2015), arXiv:1504.07707. The physical cone uses
// E-sqrt(D^2+S^2)>0. Evaluate the discriminant without subtracting D^2.
struct Cone {
    double scale, d, originalDensity, energy, delta, momentum2;

    __device__ bool load(double const *u) {
        if (!(u[3] > 0 && isfinite(u[3]) && u[4] > 0 && isfinite(u[4]))) {
            return false;
        }
        scale = scaling(u);
        originalDensity = u[3];
        d = u[3] * scale;
        double const excess = u[4] * scale;
        energy = d + excess;
        delta = excess * (2 * d + excess);
        momentum2 = 0;
        for (int i = 0; i < 3; ++i) {
            double const v = u[i] * scale;
            momentum2 += v * v;
            delta -= v * v;
        }
#ifndef NDEBUG
    if (!isfinite(delta)) return false;
#endif
    return delta > 0;
    }

    __device__ double margin() const {
        return delta / (energy + sqrt(d * d + momentum2)) / scale;
    }

    // Cai, Qiu & Wu, arXiv:2305.14805, NR-II, Algorithm 2.3, using the
    // rationalized cold-gas residual from SRHDState::recoverPrimitive.
    __device__ bool recover(double gamma, double &rho, double &pressure, double &inverse) const {
        double const gm1 = gamma - 1;
        double const a = d * d + delta, root = sqrt(a);
        double const b = (1 - gm1) * energy;
        double const c = gm1 * delta * (root / (root + d));
        double p = d * energy < a ? 2 * c / (b + sqrt(b * b + 4 * c)) : 0;
        for (int it = 0; it < 64; ++it) {
            double const z = sqrt(a + p * (2 * energy + p));
            double const residual = p * (p + b + gm1 * d * ((2 * energy + p) / (z + root))) - c;
            if (fabs(residual) <= (16 * DBL_EPSILON) * c) {
                inverse = 1 / (energy + p);
                pressure = p / scale;
                rho = originalDensity * (z * inverse);
                return rho > 0 && isfinite(rho) && pressure > 0 && isfinite(pressure);
            }
            double const derivative = 2 * p + b + gm1 * d * ((energy + p) / z);
            p -= residual / derivative;
        }
        return false;
    }
};

__device__ inline bool physicalTrial(Model const &m, double const *next, double pairPressure,
    double minMargin) {
    Cone cone;
    if (!cone.load(next) || cone.margin() < minMargin) {
        return false;
    }
    if (!m.gammas || m.leptonTransport) {
        return true;
    }
    // Kinetic lepton pressure is already included in the recovered pressure.
    // The remaining gas must have a strictly positive temperature.
    double rho, pressure, inverse;
    return cone.recover(m.gamma, rho, pressure, inverse) &&
        pressure * (next[3] / rho) > pairPressure;
}

} // namespace material

__device__ inline bool initMaterial(Model const &m, Zone &a) {
    auto const &local = *a.local;
    if (!(m.gamma > 1 && m.gamma <= 2 && m.c > 0 && local.density > 0 &&
            a.unit > 0 && isfinite(a.unit) && a.dt >= 0 && isfinite(a.dt))) {
        return false;
    }
    for (int i = 0; i < m.bins; ++i) {
        if (!(a.z[i] >= 0 && isfinite(a.z[i]))) {
            return false;
        }
    }

    // comptonGas uses D c and (D c) c. Keep the association even when
    // the chosen length scale leaves c one ulp from unity.
    double const momentumUnit = local.density * m.c;
    a.initialMass = material::mixture(m, a.z).mass;
    for (int i = 0; i < 3; ++i) {
        a.initialGas[i] = local.gas[i] / momentumUnit;
    }
    a.initialGas[3] = 1 + a.initialMass;
    a.initialGas[4] = local.gas[3] / (momentumUnit * m.c) - a.initialMass;
    for (double &value : a.original) {
        value = 0;
    }
    if (m.leptonTransport) {
        leptons::stress(m, a.z, a.flux, a.original);
        for (int d = 0; d < 3; ++d) {
            a.initialGas[d] -= a.original[d];
        }
        a.initialGas[4] -= a.original[3];
    }
    for (int i = 0; i < 5; ++i) {
        a.gas[i] = a.initialGas[i];
    }
    a.previousEnergy = 0;
    a.previousResidual = 0;
    return true;
}

__device__ inline bool recoverMaterial(Model const &m, Zone &a) {
    material::Cone cone;
    double rho, pressure, inverse;
    if (!cone.load(a.gas) || !cone.recover(m.gamma, rho, pressure, inverse)) {
        return false;
    }
    double speed2 = 0;
    for (int i = 0; i < 3; ++i) {
        a.beta[i] = (a.gas[i] * cone.scale) * inverse;
        speed2 += a.beta[i] * a.beta[i];
    }
    auto const mix = material::mixture(m, a.z);
    a.w = a.gas[3] / rho;
    a.thermal = mix.thermal;
    a.temperature = (m.mu * m.amu * (m.c * m.c) / m.kB) *
        (pressure * a.w - mix.pressure) / (1 + mix.thermal);
    a.theta = a.temperature / m.rest;
    double const t = a.temperature;
    a.bb = (m.aR / a.unit) * t * t * t * t;
    if (!(speed2 < 1 && t > 0 && a.theta > 0 && isfinite(a.theta) &&
            a.bb > 0 && isfinite(a.bb) && isfinite(a.w))) {
        return false;
    }
    a.logBB = log(a.bb);
    return true;
}

// Same secant and physical backtracking as angular::exchange. The caller
// has applied the mass and radiation changes in the CPU solver's order.
__device__ inline int updateMaterial(Model const &m, Zone &a, int it, bool done,
    double (&next)[5], material::Mixture candidate, double const *shell) {
    if (a.dt == 0) {
        return 1;
    }
    double const mass = candidate.mass;
    material::Cone current;
    if (!current.load(a.gas)) {
        return -1;
    }
    double const margin = current.margin();
    double const residual = a.gas[4] - next[4];
    if (done && fabs(residual) <= 2.e-12 * margin &&
        material::physicalTrial(m, next, candidate.pressure, 0)) {
        // Only a conservative endpoint can commit. Preserve a.trial for
        // the caller's accepted abundance and IMEX rate calculation.
        for (int i = 0; i < 5; ++i) {
            a.gas[i] = next[i];
        }
        if (!m.rate) {
            auto &local = *a.local;
            double const momentumUnit = local.density * m.c;
            for (int i = 0; i < 3; ++i) {
                local.gas[i] = (next[i] + shell[i]) * momentumUnit;
            }
            local.gas[3] = (next[4] + mass + shell[3]) * a.unit;
#ifndef NDEBUG
            for (double component : local.gas) {
                if (!isfinite(component)) {
                    return -1;
                }
            }
#endif
        }
        return 1;
    }

    double const change = a.gas[4] - a.previousEnergy;
    double const slope = it && change != 0 ? (residual - a.previousResidual) / change : 1;
    a.previousEnergy = a.gas[4];
    a.previousResidual = residual;
    if (slope > 1) {
        next[4] = a.gas[4] - residual / slope;
    }
    for (int cut = 0; !material::physicalTrial(m, next, candidate.pressure, .2 * margin); ++cut) {
        if (cut == 64) {
            return -1;
        }
        for (int i = 0; i < m.bins; ++i) {
            a.trial[i] = .5 * (a.z[i] + a.trial[i]);
        }
        for (int i = 0; i < m.packedBins() - m.bins; ++i) {
            a.trialFlux[i] = .5 * (a.flux[i] + a.trialFlux[i]);
        }
        if (m.gammas && !m.leptonTransport) {
            candidate = material::mixture(m, a.trial);
        }
        for (int i = 0; i < 5; ++i) {
            next[i] = .5 * (a.gas[i] + next[i]);
        }
    }
    for (int i = 0; i < 5; ++i) {
        a.gas[i] = next[i];
    }
    auto *old = a.z;
    a.z = a.trial;
    a.trial = old;
    old = a.flux;
    a.flux = a.trialFlux;
    a.trialFlux = old;
    return 0;
}

} // namespace grrad::gpu::collisions
