// Unpolarized crossed double Compton kernel, shared by both directions.
#pragma once

#include <cmath>
#include <cstddef>

#include <cuda_runtime.h>

#include "physical_constants.hpp"
#include "grrad_cuda_kinetics.hpp"
#include "grrad_cuda_leptons.cuh"

namespace grrad::gpu::collisions {

struct ThreeData {
    double *continuum, *inverse;
    int *state, *indices;
    std::size_t width, stride, entries;
    double cosine[12], sine[12];
};

namespace three {

constexpr double pi = PhysicalConstants::pi<double>();
constexpr int weights = 32;
// Two bracketing samples for 8 log2(s), including every binary64 exponent.
constexpr int rows = 8 * 1024 + 2;
constexpr std::size_t limit = 524288;

struct Vector {
    double q[3];
    __device__ double operator[](int i) const { return q[i]; }
    __device__ double &operator[](int i) { return q[i]; }
};

__device__ inline double sqr(double x) {
    return x * x;
}

__device__ inline double clamp(double x, double lo, double hi) {
    return x < lo ? lo : x > hi ? hi : x;
}

__device__ inline bool valid(double w) {
    return w >= 0 && isfinite(w);
}

__device__ inline RuleNode map(RuleNode p, double lo, double hi) {
    double const h = (hi - lo) / 2;
    return {lo + h * (1 + p.x), h * p.w};
}

__device__ inline double lerp(double a, double b, double t) {
    if ((a <= 0 && b >= 0) || (a >= 0 && b <= 0)) {
        return t * b + (1 - t) * a;
    }
    if (t == 1) {
        return b;
    }
    double const x = a + t * (b - a);
    return (t > 1) == (b > a) ? fmax(b, x) : fmin(b, x);
}

// The crossed double Compton matrix element, summed over photon polarizations
// and averaged over spins. Ravenni & Chluba (2020), A.1, with the crossing
// of Prakapenia et al. (2020), Eq. 9. Both kappa sets are positive now.
// Crossing one fermion reverses the overall sign of X. Return -X divided by
// sum_i 1/(1-t_i²), the unnormalized density of the three angular rules.
__device__ inline double weightedMatrix(double s, Vector const &energy,
    Vector const &t, double minimum) {
    double a = 0, b = 0, c = 0, z = 0, A = 1, B = 1, density = 0, off = 0;
    for (int i = 0; i < 3; ++i) {
        // t = beta_cm cos(theta). Guard very narrow collinear cones where
        // 1 - beta rounds to zero using 1/(s (1 + beta)) instead.
        double const minus = fmax(minimum, 1 - t[i]);
        double const plus = fmax(minimum, 1 + t[i]);
        double const k = energy[i] * minus, l = energy[i] * plus;
        double const inv = 1 / (k * l);
        // Form ab - c without subtracting the soft photon's diagonal pole.
        off += (a * k + b * l) * inv;
        a += l * inv;
        b += k * inv;
        c += inv;
        z += k * l;
        A *= k;
        B *= l;
        density += sqr(energy[i]) * inv;
    }
    double const x = 2 * s;
    double const rho = 4 * density - 6;
    double const tail = (A + B) * (1 + x) + x * x * (1 - z) + 2 * z -
        (a * A + b * B) * (2 + (1 - x) * z / x);
    return (2 * off * (off + 8 - (a + b) * (2 + x)) + 2 * x * (a * a + b * b) +
        2 * (off + c * (2 - x)) * rho + 8 * c - 4 * x * tail / (A * B)) / density;
}

__device__ inline double area(Vector const &x) {
    return 2 * sqrt((1 - x[0]) * (1 - x[1]) * (1 - x[2]));
}

// Each photon serves once as the polar axis. Fold charge conjugation and
// reflection in the photon triangle, then restore both for angular moments.
struct Axis {
    struct Polar {
        double parallel, transverse, weight;
    };
    Polar polar[10];
    double s, minimum;
    ThreeData const *data;

    __device__ Axis(Model const &m, double invariant) : s(invariant), data(m.three) {
        double const beta = sqrt((s - 1) / s), rapidity = asinh(sqrt(s - 1));
        minimum = 1 / (s * (1 + beta));
        for (int i = 0; i < 10; ++i) {
            RuleNode const q = map(m.table->gauss10[i], 0., 1.);
            double const t = tanh(q.x * rapidity);
            polar[i] = {t, sqrt(fmax(0., (beta - t) * (beta + t))),
                q.w * (beta > 0 ? rapidity / beta : 1.) / 12};
        }
    }

    template <bool resolve, class Add>
    __device__ double integrate(Vector const &x, Add add) const {
        if (s == 1) {
            double const norm = 16 * (sqr(x[0] * (1 - x[0])) + sqr(x[1] * (1 - x[1])) +
                sqr(x[2] * (1 - x[2]))) / sqr(x[0] * x[1] * x[2]);
            if constexpr (resolve) {
                add(Vector{}, norm);
            }
            return norm;
        }
        double const area2 = area(x);
        double result = 0;
        for (int i = 0; i < 3; ++i) {
            int const j = (i + 1) % 3, k = (i + 2) % 3;
            double const cij = 1 - 2 * (1 - x[k]) / (x[i] * x[j]);
            double const cik = 1 - 2 * (1 - x[j]) / (x[i] * x[k]);
            double const sij = area2 / (x[i] * x[j]), sik = area2 / (x[i] * x[k]);
            Vector const energy{s * x[i], s * x[j], s * x[k]};
            double const c = i == 0 ? 1. :
                clamp(1 - 2 * (1 - x[3 - i]) / (x[0] * x[i]), -1., 1.);
            double const sn = i == 0 ? 0. : (i == 2 ? -area2 : area2) / (x[0] * x[i]);
            for (int h = 0; h < 10; ++h) {
                Polar const &p = polar[h];
                double sum = 0;
                for (int l = 0; l < 12; ++l) {
                    double const v = p.transverse * data->cosine[l];
                    Vector const t{p.parallel, p.parallel * cij + v * sij,
                        p.parallel * cik - v * sik};
                    double const value = weightedMatrix(s, energy, t, minimum);
                    if constexpr (resolve) {
                        double const a = c * p.parallel - sn * v;
                        double const b = sn * p.parallel + c * v;
                        double const z = p.transverse * data->sine[l];
                        double const w = .25 * (p.weight * value);
                        add(Vector{a, b, z}, w);
                        add(Vector{-a, -b, -z}, w);
                        add(Vector{a, b, -z}, w);
                        add(Vector{-a, -b, z}, w);
                    }
                    sum += value;
                }
                result += p.weight * sum;
            }
        }
        return result;
    }

    __device__ double average(Vector const &x) const {
        return integrate<false>(x, [](Vector const &, double) {});
    }
};

} // namespace three
} // namespace grrad::gpu::collisions
