#pragma once

#include <cmath>

#include <cuda_runtime.h>

#include "grrad_cuda_leptons.cuh"

namespace grrad::gpu::collisions::leptons {

// Dipoles follow the counts as contiguous triples. Higher moments use
// field-major order, preserving the M1 prefix of a packed spectrum.
__device__ inline int index(Model const &m, int k, int field) {
    return field < 4 ? 3 * k + field - 1 : (field - 1) * m.freeBins + k;
}

__device__ inline void stress(Model const &m, double const *z, double const *h, double *u) {
    for (int k = 0; k < m.freeBins; ++k) {
        double const g = m.gammas[k], p = momentum(g);
        u[3] += g * z[k];
        for (int d = 0; d < 3; ++d) {
            u[d] += p * h[3 * k + d];
        }
    }
    for (int d = 0; d < 4; ++d) {
        u[d] *= 2 * m.b;
    }
}

// N'^0 and T'^00 / N'^0 for each shell. Use the evolved lab pressure at
// M2 and higher, retaining the near-light-speed shift floor of fluidShell.
__device__ inline Shell fluidShell(Model const &m, Zone const &a, int k) {
    if (!m.gammas) {
        return {0., 1.};
    }
    double const g = m.gammas[k];
    if (!m.leptonTransport) {
        return {g, 1.};
    }
    double const speed = momentum(g) / g, z = a.z[k];
    double bf = 0, b2 = 0, f2 = 0;
    for (int d = 0; d < 3; ++d) {
        double const f = z > 0 ? a.flux[3 * k + d] / z : 0.;
        bf += a.beta[d] * f;
        f2 += f * f;
        b2 += a.beta[d] * a.beta[d];
    }
    double variance;
    if (m.fields > 4 && z > 0 && k != 0) {
        auto const pressure = [&](int f) { return a.flux[index(m, k, f)] / z; };
        double const x = a.beta[0], y = a.beta[1], t = a.beta[2];
        double const xx = pressure(4), yy = pressure(7);
        double const second = x*x*xx + y*y*yy + t*t*(1 - xx - yy) +
            2 * (x*y*pressure(5) + x*t*pressure(6) + y*t*pressure(8));
        variance = fmax(0., fma(-bf, bf, second));
    } else {
        double const root = sqrt(fmax(1., 4 - 3 * f2));
        variance = (root - 1) * fmax(0., b2 / 3 - bf * bf / (2 + root));
    }
    double const w2 = a.w * a.w;
    double const shift = fmax(fma(-speed, bf, 1.), .5 * (1 / w2 + b2 / (g * g)));
    return {fmax(1., a.w * g * (shift + speed * speed * variance / shift)), w2 * shift};
}

__device__ inline double isotropic(int f) {
    return f == 4 || f == 7 ? 1. / 3 : f == 16 || f == 23 ? 1. / 5 : f == 19 ? 1. / 15 : 0.;
}

// Implicit loss at each angular order, using the converged count iterate
// for isotropic donors and the previous angular iterate for moving donors.
__device__ inline bool updateFlux(Model const &m, Zone &a, double unit, double &maxLoss) {
    int const width = m.fields - 1;
    bool done = true;
    for (int k = 1; k < m.freeBins; ++k) {
        double loss = a.decay[k] + m.leptonScattering;
        double iso = m.leptonScattering * a.trial[k];
        if (a.transitions) {
            for (int i = 0; i < m.bins; ++i) {
                loss += a.transitions[k * m.bins + i];
            }
            iso += a.trial[0] * a.transitions[k];
        }
        maxLoss = fmax(maxLoss, loss);
        double const denominator = 1 + a.step * loss;
        for (int j = 0; j < width; ++j) {
            double gain = 0;
            for (int g = 0; g < m.n; ++g) {
                gain += (a.energy[g] / unit) * a.photonFlux[(k * m.n + g) * width + j];
            }
            if (a.transitions) {
                for (int i = 1; i < m.freeBins; ++i) {
                    gain += a.transitions[i * m.bins + k] * a.flux[index(m, i, j + 1)];
                }
                if (a.photoFlux) {
                    for (int i = m.freeBins; i < m.bins; ++i) {
                        int const row = (i - m.freeBins) * m.freeBins + k;
                        gain += a.trial[i] * a.photoFlux[row * width + j];
                    }
                }
            }
            int const i = index(m, k, j + 1);
            double const source = gain + iso * isotropic(j + 1);
            double const target = (a.abundance[m.bins + i] + a.step * source) / denominator;
            a.trialFlux[i] = target;
            if (m.rate) {
                a.fluxRate[i] = source - loss * target;
            }
            done &= fabs(target - a.flux[i]) <= 3.e-13 * a.trial[k];
        }
    }
    return done;
}

} // namespace grrad::gpu::collisions::leptons
