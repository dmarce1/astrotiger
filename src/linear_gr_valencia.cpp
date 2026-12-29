#include <algorithm>
#include <cmath>
#include <numbers>
#include <stdexcept>

#include "linear_gr_valencia.hpp"

namespace linear_gr::hydro {
namespace {

    // Algebraic 3+1 split of eta + h. The shift in the perturbation is covariant.
    fo_ccz4::Metric split(Tensor const &h, fo_ccz4::State &g, double &alpha2) {
        for (int f = 0; f < 6; ++f) {
            g[f] += h[4 + f];
        }
        fo_ccz4::Metric const spatial(g);
        alpha2 = 1 - h[0];
        for (int i = 0; i < 3; ++i) {
            double &b = g[fo_ccz4::beta + i];
            for (int j = 0; j < 3; ++j) {
                b += spatial.inv[i][j] * h[j + 1];
            }
            alpha2 = std::fma(b, h[i + 1], alpha2);
        }
        if (!(alpha2 > 0 && std::isfinite(alpha2))) {
            throw std::domain_error("Harmonic GRHD requires positive finite lapse squared");
        }
        return spatial;
    }

}    // namespace

void Parameters::validate() const {
    valencia::Parameters{.gamma = gamma, .limiter = limiter, .shockThreshold = shockThreshold,
        .atmosphere = atmosphere}.validate();
    for (double t : background) {
        if (!std::isfinite(t)) {
            throw std::invalid_argument("Harmonic GRHD requires finite reference stress");
        }
    }
}

fo_ccz4::State Coupled::MetricOnly::operator()(linear_gr::State const &u) const {
    auto g = fo_ccz4::minkowski();
    double alpha2;
    split(reverseTrace(u.h), g, alpha2);
    g[fo_ccz4::logAlpha] = 0.5 * std::log(alpha2);
    return g;
}

fo_ccz4::State slice(linear_gr::State const &u, bool stationary) {
    using namespace fo_ccz4;
    auto g = minkowski();
    double alpha2;
    auto const h = reverseTrace(u.h);
    auto const spatial = split(h, g, alpha2);
    g[logAlpha] = 0.5 * std::log(alpha2);
    for (int k = 0; k < 3; ++k) {
        auto const dh = reverseTrace(u.phi[k]);
        double da2 = -dh[0];
        for (int i = 0; i < 3; ++i) {
            // Differentiate gamma_ij beta^j = h_0i before raising the index.
            double db = dh[i + 1];
            for (int j = 0; j < 3; ++j) {
                db -= dh[index(i + 1, j + 1)] * g[beta + j];
            }
            da2 = std::fma(dh[i + 1] + db, g[beta + i], da2);
            for (int j = 0; j < 3; ++j) {
                g[B(k, j)] += spatial.inv[j][i] * db;
            }
            for (int j = i; j < 3; ++j) {
                g[D(k, i, j)] = 0.5 * dh[index(i + 1, j + 1)];
            }
        }
        g[A + k] = 0.5 * da2 / alpha2;
    }

    // 2 alpha K_ij = (Lie_beta gamma)_ij - dt gamma_ij. Valencia uses
    // the trace and trace-free parts separately, with unit conformal factor.
    auto const dt = stationary ? Tensor{} : reverseTrace(u.pi);
    double const scale = 0.5 / std::sqrt(alpha2);
    for (int i = 0; i < 3; ++i) {
        for (int j = i; j < 3; ++j) {
            double kij = -dt[index(i + 1, j + 1)];
            for (int k = 0; k < 3; ++k) {
                kij += 2 * g[beta + k] * g[D(k, i, j)] +
                    spatial.g[k][j] * g[B(i, k)] + spatial.g[i][k] * g[B(j, k)];
            }
            g[at(i, j)] = scale * kij;
        }
    }
    g[K] = spatial.trace(g, at(0, 0));
    double const third = g[K] / 3;
    for (int f = 0; f < 6; ++f) {
        g[at(0, 0) + f] -= g[f] * third;
    }
    return g;
}

State fromPrimitive(linear_gr::State const &u, valencia::Primitive const &v, double gamma) {
    return {u, valencia::fromPrimitive(Coupled::MetricOnly{}(u), v, gamma)};
}

// Work in binary units for very hot gas. Even in a weak metric E+p,
// alpha^2 E and -alpha S_i + T_ti can overflow before cancellation.
template <int unit = 1>
static Tensor project(fo_ccz4::State const &g, valencia::Point const &gas, Tensor const *background) {
    if constexpr (unit == 1) {
        if (gas.energy >= 0x1p1016) [[unlikely]] {
            return project<256>(g, gas, background);
        }
    }
    Tensor t{};
    if (gas.energy == 0) {
        if (background) {
            for (std::size_t f = 0; f < t.size(); ++f) {
                t[f] -= (*background)[f];
            }
        }
        return t;
    }
    double const p = gas.primitive.pressure / unit, energy = gas.energy / unit;
    double const inv = 1 / (energy + p);
    double const isotropic = p / gas.phi2;
    for (int i = 0; i < 3; ++i) {
        double const vi = (gas.momentum[i] / unit) * inv;
        for (int j = i; j < 3; ++j) {
            t[index(i + 1, j + 1)] = vi * (gas.momentum[j] / unit) + isotropic * gas.metric.g[i][j];
        }
    }
    // Coordinate time vector = alpha n + beta. S_i = -T(n,partial_i).
    t[0] = gas.lapse * gas.lapse * energy;
    for (int i = 0; i < 3; ++i) {
        double const normal = -gas.lapse * (gas.momentum[i] / unit);
        t[i + 1] = normal;
        for (int j = 0; j < 3; ++j) {
            t[i + 1] += t[index(i + 1, j + 1)] * g[fo_ccz4::beta + j];
        }
        t[0] = std::fma(g[fo_ccz4::beta + i], normal + t[i + 1], t[0]);
    }
    // Subtract first. The periodic perturbation may fit even if T_tt does not.
    for (std::size_t f = 0; f < t.size(); ++f) {
        if (background) {
            t[f] -= (*background)[f] / unit;
        }
        t[f] *= unit;
    }
    return t;
}

Tensor stress(fo_ccz4::State const &g, valencia::Point const &gas) {
    return project(g, gas, nullptr);
}

Tensor source(fo_ccz4::State const &g, valencia::Point const &gas, Parameters const &p) {
    return project(g, gas, &p.background);
}

double Coupled::maxSpeed(State const &u, int axis, Parameters const &) {
    if (axis < 0 || axis >= 3) {
        throw std::invalid_argument("Harmonic GRHD requires a spatial axis in [0,2]");
    }
    auto g = fo_ccz4::minkowski();
    double alpha2;
    auto const spatial = split(reverseTrace(u.geometry.h), g, alpha2);
    // Flat wave characteristics and the curved light cone bounding the gas.
    return std::max(1.0, std::abs(g[fo_ccz4::beta + axis]) +
        std::sqrt(alpha2 * spatial.inv[axis][axis]));
}

Coupled::Fluctuations Coupled::fluctuations(State const &l, State const &r, int axis,
    Parameters const &p) {
    Fluctuations result{};
    if (!p.fixedMetric) {
        auto const jump = linear_gr::fluctuations(l.geometry, r.geometry, axis);
        result.left.geometry = jump.left;
        result.right.geometry = jump.right;
    }
    auto const gl = MetricOnly{}(l.geometry), gr = MetricOnly{}(r.geometry);
    valencia::Point const left(gl, l.fluid, p.gamma), right(gr, r.fluid, p.gamma);
    auto const fl = left.flux(gl, l.fluid, axis), fr = right.flux(gr, r.fluid, axis);
    auto const a = valencia::Coupled::bounds(gl, left, axis);
    auto const b = valencia::Coupled::bounds(gr, right, axis);
    auto const shared = valencia::hll(l.fluid, r.fluid, fl, fr,
        std::min(a.lower, b.lower), std::max(a.upper, b.upper));
    for (std::size_t i = 0; i < shared.size(); ++i) {
        result.left.fluid[i] = shared[i] - fl[i];
        result.right.fluid[i] = fr[i] - shared[i];
    }
    return result;
}

Tensor periodicBackground(double gamma, double density) {
    double const thermal = 0.05 * density;
    double const p = (gamma - 1) * thermal;
    return stressEnergy(density + thermal, {}, {p, 0, 0, p, 0, p});
}

State periodicGas(double x, double gamma, double density) {
    constexpr double k = 2 * std::numbers::pi;
    double const thermal = 0.05 * density, contrast = 0.1 * density;
    double const delta = contrast * std::cos(k * x);
    linear_gr::State g;
    g.h[0] = coupling * delta / (k * k);
    g.phi[0][0] = -(coupling * contrast / k) * std::sin(k * x);
    // At rest T_tt = alpha^2 E. Choose E so d_x phi_x,tt + 16 pi delta T_tt
    // vanishes on the initial slice, including the lapse correction.
    double const energy = (density + thermal + delta) / (1 - 0.5 * g.h[0]);
    return fromPrimitive(g, {energy - thermal, {}, (gamma - 1) * thermal}, gamma);
}

}    // namespace linear_gr::hydro
