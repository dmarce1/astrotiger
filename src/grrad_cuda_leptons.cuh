// Full 3D counterpart of lepton_sources.hpp. Directional gains use the
// same trace-reduced moments as the photons. A single owner updates each bin.
#pragma once

#include <cmath>

#include <cuda_runtime.h>

#include "grrad_cuda_kinetics.hpp"

namespace grrad::gpu::collisions::leptons {

template <class Add>
__device__ inline void split(double const *knots, int n, double x, Add add) {
    int lo = 0, hi = n;
    while (lo < hi) {
        int const mid = lo + (hi - lo) / 2;
        if (knots[mid] < x) {
            lo = mid + 1;
        } else {
            hi = mid;
        }
    }
    if (lo == 0 || lo == n) {
        add(lo ? n - 1 : 0, 1.);
    } else {
        double const f = (x - knots[lo - 1]) / (knots[lo] - knots[lo - 1]);
        add(lo - 1, 1 - f);
        add(lo, f);
    }
}

__device__ inline void photon(Model const &m, Zone &a, int k, double energy, double wt) {
    int const n = (m.m / 2) * m.n;
    auto *spectrum = a.pairScratch + (k + 1) * n;
    split(a.pairScratch, n, energy, [&](int i, double f) { spectrum[i] += wt * f; });
}

__device__ inline void completeFrame(double const *u, double *v, double *n, bool collinear) {
    if (collinear) {
        bool const x = fabs(u[0]) < .8;
        v[0] = x ? 0. : -u[2];
        v[1] = x ? u[2] : 0.;
        v[2] = x ? -u[1] : u[0];
        double const length = norm3d(v[0], v[1], v[2]);
        for (int d = 0; d < 3; ++d) {
            v[d] /= length;
        }
    }
    if (n[0] == 0 && n[1] == 0 && n[2] == 0) {
        n[0] = u[1]*v[2] - u[2]*v[1];
        n[1] = u[2]*v[0] - u[0]*v[2];
        n[2] = u[0]*v[1] - u[1]*v[0];
    }
}

__device__ inline double momentum(double g) {
    return sqrt((g - 1) * (g + 1));
}

// Boost paired COM samples into the lab. Keep both signs of the
// out-of-plane component even when their first moments cancel.
struct PairBoost {
    double h[3], axis[3], across[3], normal[3]{};
    double mean, root, along, transverse;

    __device__ PairBoost(double const *half, double energy, double r, double const *ray,
        double photon, double com) : mean(energy), root(r) {
        along = root * photon / com - mean;
        transverse = sqrt(fmax(0., (mean - root) * (mean + root) - along * along));
        if (transverse < 0x1p-23 * mean) {
            transverse = 0;
        }
        for (int d = 0; d < 3; ++d) {
            h[d] = half[d];
            axis[d] = (photon * ray[d] - (photon + com) * h[d] / (mean + root)) / com;
            across[d] = transverse > 0 ? (h[d] - along * axis[d]) / transverse : 0.;
        }
        completeFrame(axis, across, normal, transverse == 0);
    }

    template <class Add>
    __device__ void azimuth(double speed, double mu, double sine, double wt, Add add) const {
        constexpr double cosine[]{.9238795325112867, .3826834323650898,
            -.3826834323650898, -.9238795325112867};
        double const parallel = speed * mu, radius = speed * sine;
        for (int i = 0; i < 4; ++i) {
            double const side = radius * cosine[i];
            double const shift = parallel * along + side * transverse;
            for (int reflect = 1; reflect >= -1; reflect -= 2) {
                double const out = reflect * radius * cosine[(i + 2) % 4];
                for (int sign = -1; sign <= 1; sign += 2) {
                    double const gamma = fmax(1., mean + sign * shift);
                    double const p = momentum(gamma);
                    double dir[3]{};
                    if (p > 0) {
                        double const scale = 1 + sign * shift / (mean + root);
                        for (int d = 0; d < 3; ++d) {
                            dir[d] = (h[d] * scale + sign * root *
                                (parallel * axis[d] + side * across[d] + out * normal[d])) / p;
                        }
                    }
                    add(gamma, .0625 * wt, dir);
                }
            }
        }
    }
};

__device__ inline void deposit(double *target, int fields, double const *dir, double gain) {
    double x = dir[0], y = dir[1], z = dir[2];
    double const r2 = x*x + y*y + z*z;
    if (r2 > 0 && fabs(r2 - 1) > 1.e-14) {
        double const scale = 1 / sqrt(r2);
        x *= scale;
        y *= scale;
        z *= scale;
    }
    double const gx = gain * x;
    target[0] += gx;
    target[1] += gain * y;
    target[2] += gain * z;
    if (fields >= 9) {
        double const yy = y*y, gxx = gx*x, gyy = gain*yy;
        target[3] += gxx;
        target[4] += gx*y;
        target[5] += gx*z;
        target[6] += gyy;
        target[7] += gain*y*z;
        if (fields >= 16) {
            double const gxxx = gxx*x, gxyy = gx*yy;
            target[8] += gxxx;
            target[9] += gxx*y;
            target[10] += gxx*z;
            target[11] += gxyy;
            target[12] += gx*y*z;
            target[13] += gyy*y;
            target[14] += gyy*z;
            if (fields == 25) {
                target[15] += gxxx*x;
                target[16] += gxxx*y;
                target[17] += gxxx*z;
                target[18] += gxx*yy;
                target[19] += gxx*y*z;
                target[20] += gxyy*y;
                target[21] += gxyy*z;
                target[22] += gyy*yy;
                target[23] += gyy*y*z;
            }
        }
    }
}

} // namespace grrad::gpu::collisions::leptons
