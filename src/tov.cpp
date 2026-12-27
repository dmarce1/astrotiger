#include <algorithm>
#include <array>
#include <cmath>
#include <numbers>
#include <stdexcept>

#include "tov.hpp"

namespace tov {
namespace {

constexpr double fourPi = 4 * std::numbers::pi;
constexpr int intervals = 1024;

// h = 1 + 2 K rho for this polytrope. expm1 retains the small surface density.
double restDensity(double logH) {
    return std::expm1(logH) / (2 * kappa);
}

struct ODE {
    double u, v, logPhi; // R^2, m/R, log(r/R) up to an additive constant

    ODE advance(ODE const &rate, double step) const {
        return {u + step * rate.u, v + step * rate.v, logPhi + step * rate.logPhi};
    }
};

// Lindblom's enthalpy equations (see SpECTRE TovSolution) and the isotropic
// radius equation in Einstein Toolkit TOVSolver, Sec. 2. R is areal, r isotropic.
// log h = (1-t^2) log h_c regularizes the center and locates the surface at t=1.
ODE rate(double t, ODE const &state, double logHc) {
    double const rho = restDensity(logHc * (1 - t * t));
    double const p = kappa * rho * rho;
    double const centerEnergy = centralDensity * (1 + kappa * centralDensity);
    double const mOverR3 = state.u > 0 ? state.v / state.u : fourPi * centerEnergy / 3;
    double const s2 = 1 - 2 * state.v;
    double const s = std::sqrt(s2);
    double const factor = 2 * logHc * t / (fourPi * p + mOverR3);
    return {2 * factor * s2, factor * s2 * (fourPi * (rho + p) - mOverR3),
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
        return s * s * (1 + 2 * t) * a.value + t * t * (1 + 2 * s) * b.value
            + width * t * s * (s * a.slope - t * b.slope);
    }
};

} // namespace

struct Profile::Table {
    std::array<Node, intervals + 1> nodes{};
    double areal, mass, surfaceLogAlpha;

    Table() {
        double const logHc = std::log1p(2 * kappa * centralDensity);
        constexpr double dt = 1. / intervals;
        ODE state{};
        nodes.front().logH.value = logHc;
        for (int i = 0; i < intervals; ++i) {
            double const t = i * dt;
            auto const k1 = rate(t, state, logHc);
            auto const k2 = rate(t + dt / 2, state.advance(k1, dt / 2), logHc);
            auto const k3 = rate(t + dt / 2, state.advance(k2, dt / 2), logHc);
            auto const k4 = rate(t + dt, state.advance(k3, dt), logHc);
            state = state.advance(k1, dt / 6).advance(k2, dt / 3).advance(k3, dt / 3)
                        .advance(k4, dt / 6);
            auto &node = nodes[i + 1];
            node.radius = std::sqrt(state.u); // still areal until surface matching
            node.logH.value = logHc * (1 - (t + dt) * (t + dt));
            node.logPhi.value = state.logPhi;
            node.compactness.value = state.v;
        }
        areal = nodes.back().radius;
        mass = state.v * areal;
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
            double const v = node.compactness.value;
            double const s = std::sqrt(1 - 2 * v);
            double const rho = restDensity(node.logH.value);
            double const p = kappa * rho * rho;
            node.logH.slope = -(fourPi * R * R * p + v) / (r * s);
            node.logPhi.slope = 2 * v / (r * (1 + s));
            node.compactness.slope = (fourPi * R * R * (rho + p) - v) * s / r;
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

Profile::Profile() {
    static Table const table;
    table_ = &table;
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

double Profile::pressureAt(double r) const {
    if (!(r >= 0 && std::isfinite(r))) {
        throw std::invalid_argument("Invalid TOV radius");
    }
    if (r >= radius()) {
        return 0;
    }
    double const rho = restDensity(table_->interior(r).interpolate(&Node::logH));
    return kappa * rho * rho;
}

Sample Profile::sample(std::array<double, 3> const &x) const {
    double const r = std::hypot(x[0], x[1], x[2]);
    if (!std::isfinite(r)) {
        throw std::invalid_argument("Invalid TOV coordinates");
    }
    // Conformally flat, time symmetric, zero shift, Theta and Z_i all zero.
    Sample result{fo_ccz4::minkowski(), 0, 0};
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
        result.rho = restDensity(logH);
        result.pressure = kappa * result.rho * result.rho;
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
    for (int i = 0; i < 3; ++i) {
        double const n = x[i] / r;
        g[fo_ccz4::A + i] = (a / r) * n;
        g[fo_ccz4::P + i] = (p / r) * n;
    }
    return result;
}

} // namespace tov
