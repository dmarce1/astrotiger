#include <algorithm>
#include <array>
#include <cmath>
#include <memory>
#include <numbers>
#include <stdexcept>

#include "tov.hpp"

namespace tov {
namespace {

constexpr double fourPi = 4 * std::numbers::pi;
constexpr int intervals = 1024;

struct Matter {
    double rho, pressure, energy; // total rest-frame energy density, including rest mass
};

Matter matter(double logH, bool hybrid) {
    if (hybrid) {
        if (logH <= 0) {
            return {};
        }
        double const rho = valencia::densityFromLogH(logH);
        auto const gas = valencia::cold(rho);
        return {rho, gas.pressure, rho * (1 + gas.epsilon)};
    }
    // h = 1 + 2 K rho for the polytrope. Preserve the small surface density.
    double const rho = std::expm1(logH) / (2 * kappa);
    double const p = kappa * rho * rho;
    return {rho, p, rho + p};
}

struct Center {
    double logH;
    Matter core;
    bool hybrid;
};

Center center(double rho, bool hybrid) {
    if (hybrid) {
        auto const gas = valencia::cold(rho);
        return {std::log1p(gas.epsilon + gas.pressure / rho),
            {rho, gas.pressure, rho * (1 + gas.epsilon)}, true};
    }
    return {std::log1p(2 * kappa * rho), {rho, kappa * rho * rho, rho * (1 + kappa * rho)}, false};
}

struct ODE {
    double u, v, logPhi; // R^2, m/R, log(r/R) up to an additive constant

    ODE advance(ODE const &rate, double step) const {
        return {std::fma(step, rate.u, u), std::fma(step, rate.v, v),
            std::fma(step, rate.logPhi, logPhi)};
    }
};

// Lindblom's enthalpy equations (see SpECTRE TovSolution) and the isotropic
// radius equation in Einstein Toolkit TOVSolver, Sec. 2. R is areal, r isotropic.
// log h = (1-t^2) log h_c regularizes the center and locates the surface at t=1.
ODE rate(double t, ODE const &state, Center const &c, Matter const &gas) {
    double const mOverR3 = state.u > 0 ? state.v / state.u : fourPi * c.core.energy / 3;
    double const s2 = 1 - 2 * state.v;
    double const s = std::sqrt(s2);
    double const factor = 2 * c.logH * t / (fourPi * gas.pressure + mOverR3);
    return {2 * factor * s2, factor * s2 * (fourPi * gas.energy - mOverR3),
        2 * factor * s * mOverR3 / (1 + s)};
}

struct Field {
    double value, slope;
};

struct Node {
    double radius;
    Field logH, logPhi, compactness;
};

struct Interval {
    Node const &left, &right;
    double t, width;

    double interpolate(Field Node::*field) const {
        auto const &a = left.*field;
        auto const &b = right.*field;
        double const s = 1 - t;
        double const leftValue = s * s * (1 + 2 * t) * a.value;
        double const value = std::fma(t * t * (1 + 2 * s), b.value, leftValue);
        return std::fma(width * t * s, s * a.slope - t * b.slope, value);
    }
};

} // namespace

struct Profile::Table {
    std::array<Node, intervals + 1> nodes{};
    double areal, mass, surfaceLogAlpha;

    explicit Table(Center const &c) {
        constexpr double dt = 1. / intervals;
        ODE state{};
        nodes.front().logH.value = c.logH;
        // The matter state depends only on t. Reuse the RK midpoint and the
        // previous endpoint so a step needs only two cold EOS inversions.
        auto gas = c.core;
        auto logH = [&](double t) { return c.logH * (1 - t * t); };
        for (int i = 0; i < intervals; ++i) {
            double const t = i * dt;
            double const mid = t + dt / 2;
            auto const k1 = rate(t, state, c, gas);
            auto const half = matter(logH(mid), c.hybrid);
            auto const k2 = rate(mid, state.advance(k1, dt / 2), c, half);
            auto const k3 = rate(mid, state.advance(k2, dt / 2), c, half);
            auto &node = nodes[i + 1];
            node.logH.value = logH(t + dt);
            gas = matter(node.logH.value, c.hybrid);
            auto const k4 = rate(t + dt, state.advance(k3, dt), c, gas);
            state = state.advance(k1, dt / 6).advance(k2, dt / 3).advance(k3, dt / 3)
                        .advance(k4, dt / 6);
            node.radius = std::sqrt(state.u); // still areal until surface matching
            node.logPhi.value = state.logPhi;
            node.compactness.value = state.v;
            // Store d/d(log r) before the surface fixes the scale of r.
            double const v = state.v;
            double const s = std::sqrt(1 - 2 * v);
            double const area = fourPi * state.u;
            node.logH.slope = -(area * gas.pressure + v) / s;
            node.logPhi.slope = 2 * v / (1 + s);
            node.compactness.slope = (area * gas.energy - v) * s;
        }
        areal = nodes.back().radius;
        mass = state.v * areal;
        if (!(mass > 0 && 2 * mass < areal && std::isfinite(areal))) {
            throw std::domain_error("Invalid TOV surface");
        }
        double const alpha = std::sqrt(1 - 2 * state.v);
        surfaceLogAlpha = std::log(alpha);
        // r_s / R_s from the asymptotically flat Schwarzschild branch.
        double const offset = std::log(0.5 * (1 - state.v + alpha)) - state.logPhi;
        for (auto &node : nodes) {
            node.logPhi.value += offset;
            double const R = node.radius;
            if (R == 0) {
                continue; // all first derivatives vanish at the center
            }
            double const r = R * std::exp(node.logPhi.value);
            node.radius = r;
            double const inverseRadius = 1 / r;
            node.logH.slope *= inverseRadius;
            node.logPhi.slope *= inverseRadius;
            node.compactness.slope *= inverseRadius;
        }
    }

    Interval interior(double r) const {
        auto const right = std::upper_bound(nodes.begin(), nodes.end(), r,
            [](double x, Node const &node) { return x < node.radius; });
        auto const left = right - 1;
        double const width = right->radius - left->radius;
        return {*left, *right, (r - left->radius) / width, width};
    }
};

Profile::Profile(valencia::Eos eos)
  : Profile(eos, eos.hybrid ? valencia::bsk24CentralDensity : centralDensity) {
}

Profile::Profile(valencia::Eos eos, double rhoC)
  : eos_(eos) {
    if (eos.hybrid ? !(eos.gamma > 1 && eos.gamma <= 2) : eos.gamma != gamma) {
        throw std::invalid_argument(eos.hybrid ? "BSk24 requires 1 < hydro.gamma <= 2"
                                               : "The TOV polytrope requires hydro.gamma=2");
    }
    if (!(rhoC > 0 && std::isfinite(rhoC)) || (eos.hybrid && rhoC > valencia::maxDensity())) {
        throw std::invalid_argument("TOV central density outside EOS domain");
    }
    // The cold structure is independent of the thermal index.
    if (eos.hybrid && rhoC == valencia::bsk24CentralDensity) {
        static auto const table = std::make_shared<Table const>(center(rhoC, true));
        table_ = table;
    } else if (!eos.hybrid && rhoC == centralDensity) {
        static auto const table = std::make_shared<Table const>(center(rhoC, false));
        table_ = table;
    } else {
        table_ = std::make_shared<Table const>(center(rhoC, eos.hybrid));
    }
}

double Profile::mass() const {
    return table_->mass;
}

double Profile::arealRadius() const {
    return table_->areal;
}

double Profile::radius() const {
    return table_->nodes.back().radius;
}

Sample Profile::sample(std::array<double, 3> const &x) const {
    double const r = std::hypot(x[0], x[1], x[2]);
    if (!std::isfinite(r)) {
        throw std::invalid_argument("Invalid TOV coordinates");
    }
    // Conformally flat, time symmetric, zero shift, Theta and Z_i all zero.
    Sample result{fo_ccz4::minkowski(), 0, 0, 0};
    auto &g = result.geometry;
    double a, p;
    if (r >= radius()) {
        double const z = 0.5 * mass() / r;
        g[fo_ccz4::logAlpha] = std::log1p(-z) - std::log1p(z);
        g[fo_ccz4::logPhi] = -2 * std::log1p(z);
        a = 2 * z / (1 - z * z);
        p = 2 * z / (1 + z);
    } else {
        auto const segment = table_->interior(r);
        double const logH = segment.interpolate(&Node::logH);
        auto const gas = matter(logH, eos_.hybrid);
        result.rho = gas.rho;
        result.pressure = gas.pressure;
        result.energy = gas.energy;
        g[fo_ccz4::logAlpha] = table_->surfaceLogAlpha - logH;
        g[fo_ccz4::logPhi] = segment.interpolate(&Node::logPhi);
        if (r == 0) {
            return result;
        }
        double const R = r * std::exp(-g[fo_ccz4::logPhi]);
        double const v = segment.interpolate(&Node::compactness);
        double const s = std::sqrt(1 - 2 * v);
        // Analytic logarithmic derivatives from dR/dr = (R/r) sqrt(1-2m/R).
        a = (v + fourPi * R * R * result.pressure) / s;
        p = 2 * v / (1 + s);
    }
    double const ar = a / r, pr = p / r;
    for (int i = 0; i < 3; ++i) {
        double const n = x[i] / r;
        g[fo_ccz4::A + i] = ar * n;
        g[fo_ccz4::P + i] = pr * n;
    }
    return result;
}

PoloidalSeed::PoloidalSeed(Profile const &star) {
    auto const core = star.sample({});
    double const phi = std::exp(core.geometry[fo_ccz4::logPhi]);
    cutoff_ = 0.04 * core.pressure;
    double const excess = core.pressure - cutoff_;
    scale_ = centralField / (2 * phi * phi * excess * excess);
}

std::array<double, 3> PoloidalSeed::field(std::array<double, 3> const &x, Sample const &s) const {
    double const q = s.pressure - cutoff_;
    if (q <= 0) {
        return {};
    }
    // As in SpECTRE InitialMagneticFields::Poloidal, take the curl of
    // C q^2 w(q) (-y,x,0) analytically. Hydrostatic balance gives
    // d_i p = -(e+p) d_i log(alpha), and 1/sqrt(gamma) = phi^3.
    auto const &g = s.geometry;
    double const phi = std::exp(g[fo_ccz4::logPhi]);
    double const factor = 2 * scale_ * q * phi * phi * phi;
    double weight = 1, slope = 1;
    if (q < cutoff_) {
        // Planck taper from 4% to 8% of central pressure. With t = q/cutoff_,
        // w = logistic(1/(1-t) - 1/t) joins both constants with all derivatives zero.
        // Evaluate the smaller exponential to avoid overflow and cancellation.
        double const r = q / (cutoff_ - q);
        double const z = r - 1 / r;
        double const tail = std::exp(-std::abs(z));
        double const inv = 1 / (1 + tail);
        weight = z < 0 ? tail * inv : inv;
        // slope = d(q^2 w)/dp / (2 q). Compute w(1-w) as tail * inv^2.
        slope = weight + (0.5 * cutoff_ / q) * (1 + r * r) * tail * inv * inv;
    }
    double const h = (s.energy + s.pressure) * slope;
    double const tilt = h * g[fo_ccz4::A + 2];
    return {factor * x[0] * tilt, factor * x[1] * tilt,
        factor * (q * weight - h * (x[0] * g[fo_ccz4::A] + x[1] * g[fo_ccz4::A + 1]))};
}

} // namespace tov
