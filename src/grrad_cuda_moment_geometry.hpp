#pragma once

#include <cmath>

#include <cuda_runtime.h>

#include "grrad_cuda_moment_data.hpp"

namespace grrad::gpu::moments {

struct Radiation {
    double energy;
    Vector flux, pressure[3];
};

__device__ inline double inner(Vector const& x, Vector const& y) {
    return x[0] * y[0] + x[1] * y[1] + x[2] * y[2];
}

__device__ inline Vector product(Vector const* a, Vector const& x) {
    return {{inner(a[0], x), inner(a[1], x), inner(a[2], x)}};
}

__device__ inline Vector coordinate(Metric const& g, Vector const& x) {
    Vector l{};
    for (int i = 0; i < 3; ++i) {
        for (int j = 0; j <= i; ++j) {
            l[j] += g.inverse[i][j] * x[i];
        }
    }
    return l;
}

__device__ inline int sym(int i, int j) {
    int const row = i < j ? i : j, col = i < j ? j : i;
    return (row == 2 ? 3 : 2 * row) + col;
}

__device__ inline double magnitude(Vector const& a) {
    return hypot(hypot(a[0], a[1]), a[2]);
}

__device__ inline Radiation close(Layout const& layout, Medium const& gas, double const* u) {
    Radiation m{};
    m.energy = u[0];
    if (layout.degree) {
        constexpr double sqrt3 = 1.73205080756887729353;
        for (int i = 0; i < 3; ++i)
            m.flux[i] = layout.pn ? u[1 + (i + 2) % 3] / sqrt3 : u[1 + i];
    }
    if (layout.pn) {
        if (layout.degree < 2) {
            for (int i = 0; i < 3; ++i)
                m.pressure[i][i] = m.energy / 3;
        }
        return m;
    }
    if (!layout.degree) {
        // Trapped M0. Boost a rest-frame tensor with diagonal (J,J/3,J/3,J/3).
        double const w = gas.lorentz, j = 3 * u[0] / (4 * w * w - 1);
        double const factor = 4 * w * w * (j / 3);
        Vector const& v = gas.velocity;
        m.energy = w * w * (j + (j / 3) * inner(v, v));
        for (int i = 0; i < 3; ++i) {
            m.flux[i] = factor * v[i];
            for (int k = 0; k < 3; ++k)
                m.pressure[i][k] = factor * v[i] * v[k];
            m.pressure[i][i] += j / 3;
        }
    } else if (layout.degree == 1) {
        if (m.energy > 0) {
            double const f = fmin(1., magnitude(m.flux) / m.energy);
            double const root = sqrt(4 - 3 * f * f);
            for (int i = 0; i < 3; ++i) {
                for (int j = 0; j < 3; ++j) {
                    m.pressure[i][j] = (3 / (2 + root)) * (m.flux[i] / m.energy) * m.flux[j];
                }
                m.pressure[i][i] += m.energy * (root - 1) / 3;
            }
        }
    } else {
        m.pressure[0] = {{u[4], u[5], u[6]}};
        m.pressure[1] = {{u[5], u[7], u[8]}};
        m.pressure[2] = {{u[6], u[8], u[0] - u[4] - u[7]}};
    }
    return m;
}

// Transform a null four-vector (1,n) to the Eulerian frame. Return its
// direction and its frequency ratio separately.
__device__ inline Vector aberrate(Vector const& n, Vector const& v, double w, double& ratio) {
    double const vf = inner(v, n), scale = w * (1 + w / (1 + w) * vf);
    ratio = w * (1 + vf);
    Vector out;
    for (int i = 0; i < 3; ++i)
        out[i] = (n[i] + scale * v[i]) / ratio;
    return out;
}

struct Motion {
    Vector n, velocity;
    double mass, drift, net, emission;
};

// Hamiltonian ray equations and Eulerian tetrad derivative. The co-triad
// derivative follows by differentiating gamma = L L^T in triangle order.
// See Zhu et al. (arXiv:2608.22020), Eqs. 19-20 and 33-41.
__device__ inline Vector trajectory(Metric const& g, Motion& ray, bool gradients) {
    auto const l = coordinate(g, ray.n);
    Vector stream{};
    ray.drift = 0;
    for (int i = 0; i < 3; ++i) {
        stream[i] = g.alpha * l[i];
        ray.velocity[i] = stream[i] - g.shift[i];
        ray.drift -= l[i] * g.dLapse[i];
    }
    for (int i = 0; i < 3; ++i) {
        for (int j = 0; j < 3; ++j)
            ray.drift += stream[i] * l[j] * g.curvature[sym(i, j)];
    }
    if (!gradients)
        return {};
    auto const p = product(g.lower, ray.n);
    Vector dp{};
    for (int i = 0; i < 3; ++i)
        dp[i] = -g.dLapse[i] + inner(p, g.dShift[i]);
    Vector dl[3]{};
    for (int i = 0; i < 3; ++i) {
        for (int j = 0; j <= i; ++j) {
            int const ij = sym(i, j);
            double entry = -2 * g.alpha * g.curvature[ij];
            for (int k = 0; k < 3; ++k) {
                entry += g.spatial[sym(i, k)] * g.dShift[j][k] +
                    g.spatial[sym(j, k)] * g.dShift[i][k] + stream[k] * g.dSpatial[k][ij];
                dp[k] += (i == j ? .5 : 1.) * stream[i] * l[j] * g.dSpatial[k][ij];
            }
            for (int k = 0; k < j; ++k) {
                entry -= dl[i][k] * g.lower[j][k] + g.lower[i][k] * dl[j][k];
            }
            dl[i][j] = i == j ? entry / (2 * g.lower[i][i]) :
                                (entry - g.lower[i][j] * dl[j][j]) / g.lower[j][j];
        }
    }
    for (int i = 0; i < 3; ++i)
        dp[i] -= inner(dl[i], ray.n) + ray.drift * p[i];
    return product(g.inverse, dp);
}

// Gray four-force in the Eulerian frame, densitized and multiplied by
// lapse. Only the comoving energy and flux enter the collision law.
__device__ inline double collision(
    Metric const& g, Medium const& gas, Radiation const& m, double* source) {
    double const chi = gas.absorption + gas.scattering;
    if (chi == 0)
        return 0;
    Vector const& v = gas.velocity;
    double const w = gas.lorentz, a = w * (w / (w + 1));
    auto const pv = product(m.pressure, v);
    double const vpv = inner(v, pv), vf = inner(v, m.flux);
    double const j = w * w * (m.energy - 2 * vf + vpv);
    double const b = w * (m.energy - vf) + a * (vpv - vf);
    double const power = gas.absorption * (gas.equilibrium - j);
    Vector force{};
    for (int i = 0; i < 3; ++i)
        force[i] = -chi * (w * (m.flux[i] - pv[i] - v[i] * b));
    double const work = inner(v, force), scale = w * (power + w / (1 + w) * work);
    for (int i = 0; i < 3; ++i)
        force[i] += scale * v[i];
    auto const momentum = product(g.lower, force);
    source[0] = g.alpha * (g.volume * (w * (power + work)));
    for (int i = 0; i < 3; ++i)
        source[1 + i] = g.alpha * (g.volume * momentum[i]);
    return g.alpha * g.volume * (gas.absorption * gas.equilibrium + gas.scattering * j);
}

__device__ inline double balance(Layout const& layout, Metric const& g, Medium const& gas,
    Radiation const& m, Output out, std::size_t cell, std::size_t point) {
    auto const p = product(g.lower, m.flux), f = coordinate(g, m.flux);
    Vector mixed[3];
    double gravity[4]{-inner(f, g.dLapse)};
    for (int i = 0; i < 3; ++i) {
        mixed[i] = coordinate(g, m.pressure[i]);
        gravity[i + 1] = inner(p, g.dShift[i]) - m.energy * g.dLapse[i];
    }
    for (int i = 0; i < 3; ++i) {
        Vector const row = coordinate(g, {{mixed[0][i], mixed[1][i], mixed[2][i]}});
        for (int j = 0; j <= i; ++j) {
            int const ij = sym(i, j);
            double const a = (i == j ? 1. : 2.) * g.alpha * row[j];
            gravity[0] += a * g.curvature[ij];
            for (int k = 0; k < 3; ++k)
                gravity[1 + k] += .5 * a * g.dSpatial[k][ij];
        }
    }
    double source[4]{};
    double const emission = collision(g, gas, m, source);
    int const count = layout.degree ? 4 : 1;
    auto const base = point * layout.fields;
    auto const sum = cell * layout.totals;
    for (int k = 0; k < count; ++k) {
        out.rhs[base + k] = g.volume * gravity[k] + source[k];
        if (layout.gain)
            out.totals[sum + k] -= source[k];
    }
    if (layout.stress) {
        double* s = out.totals + sum + (layout.gain ? 4 : 0);
        s[0] += m.energy;
        for (int i = 0; i < 3; ++i) {
            s[i + 1] += m.flux[i];
            for (int j = 0; j < 3; ++j)
                s[4 + 3 * i + j] += m.pressure[i][j];
        }
    }
    if (out.flux) {
        for (int d = 0; d < 3; ++d) {
            auto* row = out.flux + 3 * base + d * layout.fields;
            row[0] = g.volume * (g.alpha * f[d] - g.shift[d] * m.energy);
            if (layout.degree) {
                Vector local{};
                for (int i = 0; i < 3; ++i)
                    local[i] = g.alpha * mixed[i][d] - g.shift[d] * m.flux[i];
                auto const lowered = product(g.lower, local);
                for (int i = 0; i < 3; ++i)
                    row[i + 1] = g.volume * lowered[i];
            }
        }
    }
    return emission;
}

}    // namespace grrad::gpu::moments
