// Matched differential rates from ps_matching.hpp and positronium.hpp.
// The same continuum sample supplies capture and the inverse reaction.
#pragma once

#include <cmath>

#include "grrad_cuda_kinetics.hpp"
#include "grrad_cuda_ps.hpp"
#include "grrad_cuda_ps_density.cuh"
#include "grrad_cuda_ps_radial.cuh"

namespace grrad::gpu::collisions::ps {

struct Channel {
    int index;
    bool rel;
    PsData::Level const &level;
    __device__ Channel(Model const &m, int i)
      : index(i), rel(m.relativisticPositronium), level(m.ps->levels[i / 2]) {}
    __device__ int orbital() const { return index / 2; }
    __device__ bool ortho() const { return index % 2; }
};

template <int order, typename Add>
__device__ inline void integrate(RuleNode const (&nodes)[order], double lo, double hi, Add add) {
    double const scale = (hi - lo) / 2;
    for (int i = 0; i < order; ++i) {
        add(lo + scale * (1 + nodes[i].x), scale * nodes[i].w);
    }
}

constexpr double qMax = .1;

__device__ inline double dipole(Channel state, double x) {
    double const n = state.level.n;
    double const w = n * x;
    double const d = 1 / (1 + w * w);
    double const coulomb = x > 0 ?
        exp(-4 * atan(w) / x) / -expm1(-2 * pi / x) :
        exp(-4 * n);
    // Coulomb continuum against the bound radial Laguerre polynomial,
    // Biondini et al., Appendix A.1. d = 1/(1+n² x²).
    double factor = 1;
    switch (state.orbital()) {
    case 0: break;
    case 1: factor = 32 * (1 + 3 * d); break;
    case 2: factor = 32 * d * (1 + (8. / 3) * d); break;
    case 3: factor = 27 * (1 + 8 * d) * (3 + 4 * d) * (3 + 4 * d); break;
    case 4: factor = 216 * d * (3 + d * (26 + 28 * d)); break;
    case 5: factor = (432. / 5) * d * d * (1 + 8 * d) * (5 + 6 * d); break;
    }
    return d * d * coulomb * factor;
}

__device__ inline double polarWeight(Channel state, double q, double root, double axial) {
    int const level = state.orbital();
    double const w = 2 * state.level.n * q / (alpha * (state.rel ? 1. : root));
    double const d = 1 / (1 + w * w);
    // Cooper-Zare E1 asymmetry from the two Coulomb partial waves.
    double const beta = level == 2 ? 16 / (11 + 3 * w * w) :
        level == 4 ? 2 * d * (17 + 28 * d) / (3 + d * (26 + 28 * d)) :
        level == 5 ? (1 + 12 * d) / (5 + 6 * d) : 2.;
    return .5 * (1 - .25 * beta * (3 * axial - 1));
}

// Corrected hard cross section on the overlap with the radial model.
__device__ inline double hardRate(Channel state, double q, double root) {
    int const n = state.level.n, l = state.level.l;
    double const v = alpha / (n*q);
    double const d = .25 * v*v;
    double const orbital = l == 0 ? 1. : l == 1 ? (n*n-1)*d : (80./9)*d*d;
    double const y = 2*pi*alpha * ((root - .5/root) / q);
    double const stobbe = y / expm1(y);
    return 4*alpha*v*v*v * orbital * state.level.contact * stobbe *
        continuumRatio(q, root, state.ortho(), l);
}

struct Sample {
    double q, root, soft{}, hard{}, beta{}, fraction{};
    int left{};

    __device__ double total() const { return soft + hard; }
    __device__ double interpolate(double a, double b) const {
        return fraction == 1 ? b : a + fraction * (b-a);
    }
};

// q times the COM capture rate in Thomson units, finite also at q=0.
__device__ __noinline__ Sample sample(PsData const &data, Channel state, double q, double root) {
    Sample v{q, root};
    if (!state.rel) {
        double const n = state.level.n;
        double const ratio = (2 * state.level.l + 1) / (n*n*n*n);
        v.soft = 64*pi*alpha*root*ratio * dipole(state, 2*q / (alpha*root));
        return v;
    }
    double const k = state.level.k;
    double const x = (q*q + k*k) / (root*k);
    double const t = fmin(1., fmax(0., (x-1)/3));
    double const f = fmin(1., fmax(0., t*t*t * fma(t, 6*t-15, 10.)));
    if (f < 1) {
        auto const e1 = radial::dipole(data, state.level, q, root);
        v.soft = (1-f) * e1.rate;
        v.beta = e1.beta;
    }
    if (f > 0) {
        double const pos = fmin(90., fmax(0., 6 * log2(32*q)));
        v.left = pos >= 90 ? 89 : int(pos);
        v.fraction = pos - v.left;
        auto const *row = data.projection[state.index] + v.left;
        v.hard = f * hardRate(state, q, root) * v.interpolate(row[0].total, row[1].total);
    }
    return v;
}

struct Angle {
    double mu, sine, weight;
};

// The leading hard and soft densities use the same rapidity nodes.
// Normalize each separately before mixing to preserve the integrated rate.
template <typename Density>
__device__ inline void angles(Model const &m, Channel state, Sample const &v, Angle *nodes,
    Density density) {
    double const q = v.q, root = v.root;
    double const limit = asinh(q);
    double soft[12], softNorm = 0, hardNorm = 0;
    auto const *row = m.ps->projection[state.index] + v.left;
    for (int i = 0; i < 12; ++i) {
        auto const point = m.table->gauss12[i];
        double const u = .5 * (1 + point.x), w = .5 * point.w;
        double const y = limit * u;
        double const mu = q > 0 ? fmin(1., tanh(y) * root / q) : u;
        double const t = q > 1.e4 ?
            (sinh(limit - y) / q) * (sinh(limit + y) / q) / (cosh(y)*cosh(y)) :
            (1 - mu) * (1 + mu);
        double const jac = (1 + q*q*t) / (root*root);
        soft[i] = w * (jac * (1 - .25 * v.beta * (2 - 3*t)));
        softNorm += soft[i];
        double const hard = v.hard > 0 ? w * (density(t) *
            v.interpolate(row[0].angular[i], row[1].angular[i])) : 0.;
        nodes[i] = {mu, sqrt(t), hard};
        hardNorm += hard;
    }
    for (int i = 0; i < 12; ++i) {
        double const a = v.soft > 0 ? soft[i] / softNorm : 0.;
        double const b = v.hard > 0 ? nodes[i].weight / hardNorm : 0.;
        nodes[i].weight = v.soft == 0 ? b : v.hard == 0 ? a : a + v.hard / v.total() * (b-a);
    }
}

__device__ __noinline__ void continuumAngles(Model const &m, Channel state, Sample const &v,
    Angle *nodes) {
    if (v.hard == 0) {
        angles(m, state, v, nodes, [](double) { return 0.; });
    } else if (state.level.l == 0) {
        AngularDensity const density(v.q, v.root, state.ortho());
        angles(m, state, v, nodes, [&](double t) {
            return (density.z + density.x * t) * density(t);
        });
    } else {
        OrbitalDensity const density(v.q, v.root, state.ortho(), state.level.l);
        angles(m, state, v, nodes, density);
    }
}

} // namespace grrad::gpu::collisions::ps
