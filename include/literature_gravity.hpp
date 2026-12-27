// Analytic fields and fluid data for Cartesian Euler-Poisson comparisons.
// Unit gravitational constant except for the periodic dispersion tests.
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <numbers>

#include "dg/dg_matrices.hpp"

namespace problems::self_gravity {

using Vec = std::array<double, 3>;
using std::numbers::pi;

inline double norm2(Vec const& v) {
    return v[0] * v[0] + v[1] * v[1] + v[2] * v[2];
}

struct Mesh3 {
    int n;
    double h;
    std::size_t size() const {
        return std::size_t(n) * n * n;
    }
    Vec point(int i, int j, int k) const {
        return {(i + 0.5 - n / 2) * h, (j + 0.5 - n / 2) * h, (k + 0.5 - n / 2) * h};
    }
    void each(auto&& visit) const {
        std::size_t p = 0;
        for (int i = 0; i < n; ++i)
            for (int j = 0; j < n; ++j)
                for (int k = 0; k < n; ++k)
                    visit(p++, i, j, k);
    }
};

struct Field {
    double phi;
    Vec g;
};

inline Field sphere(Vec const& x, double radius, double mass) {
    double const r2 = norm2(x);
    double const b = std::max(std::sqrt(r2), radius);
    double const scale = -mass / (b * b * b);
    return {scale * (1.5 * b * b - 0.5 * r2), {scale * x[0], scale * x[1], scale * x[2]}};
}

// Volume fraction of an oblate spheroid. Restrict quadrature to the cut
// cells and integrate the vertical chord exactly at each quadrature point.
inline double fraction(Vec x, double h, double a, double c) {
    double inner = 0, outer = 0;
    for (int d = 0; d < 3; ++d) {
        x[d] = std::abs(x[d]);
        double const axis = d == 2 ? c : a;
        double const lo = std::max(0., x[d] - h / 2) / axis;
        double const hi = (x[d] + h / 2) / axis;
        inner += lo * lo;
        outer += hi * hi;
    }
    if (inner >= 1 || outer <= 1) {
        return outer <= 1 ? 1 : 0;
    }
    using Rule = dg_detail::Rule<10, Quadrature::gaussLegendre>;
    std::array<double, 10> v2;
    for (int j = 0; j < 10; ++j) {
        double const v = (x[1] + h * 0.5 * double(Rule::nodes[j])) / a;
        v2[j] = v * v;
    }
    double sum = 0;
    for (int i = 0; i < 10; ++i) {
        double const u = (x[0] + h * 0.5 * double(Rule::nodes[i])) / a;
        double const reach = 1 - u * u;
        for (int j = 0; j < 10; ++j) {
            double const z = c * std::sqrt(std::max(0., reach - v2[j]));
            double const upper = std::min(x[2] + h / 2, z);
            double const lower = std::max(x[2] - h / 2, -z);
            double const weight = double(Rule::weights[i] * Rule::weights[j]);
            sum = std::fma(weight, std::max(0., upper - lower), sum);
        }
    }
    return std::clamp(sum / (4 * h), 0., 1.);
}

// Couch et al. (2013), eqs. 21-25, with Phi negative. The confocal
// coordinate b equals the polar radius inside and sqrt(c^2+lambda) outside.
inline Field spheroid(Vec const& x, double a, double c) {
    if (a == c)
        return sphere(x, a, (4 * pi / 3) * a * a * a);
    double const f2 = (a - c) * (a + c);
    double const f = std::sqrt(f2);
    double const r2 = norm2(x) - f2;
    double const b = std::max(c, std::sqrt((r2 + std::hypot(r2, 2 * f * x[2])) / 2));
    double const i0 = std::atan(f / b) / f;
    double const ax = (i0 - b / (b * b + f2)) / f2;
    double const az = 2 * (1 / b - i0) / f2;
    double const scale = -pi * a * a * c;
    return {scale * (2 * i0 - ax * (x[0] * x[0] + x[1] * x[1]) - az * x[2] * x[2]),
        {2 * scale * ax * x[0], 2 * scale * ax * x[1], 2 * scale * az * x[2]}};
}

// Antiderivatives of 1/r and its gradient. The faces of the solid are
// aligned with cell faces, so no sample ever coincides with a face.
inline Field prism(Vec const& x, Vec const& half) {
    Field result{};
    for (int i : {-1, 1}) {
        for (int j : {-1, 1}) {
            for (int k : {-1, 1}) {
                Vec const d{i * half[0] - x[0], j * half[1] - x[1], k * half[2] - x[2]};
                double const r = std::sqrt(norm2(d));
                double const sign = i * j * k;
                Vec log;
                for (int axis = 0; axis < 3; ++axis)
                    log[axis] = std::log(r + d[axis]);
                for (int axis = 0; axis < 3; ++axis) {
                    int const b = (axis + 1) % 3, c = (axis + 2) % 3;
                    double const u = d[axis], v = d[b], w = d[c];
                    double const angle = std::atan(v * w / (u * r));
                    result.phi -= sign * (v * w * log[axis] - 0.5 * u * u * angle);
                    result.g[axis] -= sign * (v * log[c] + w * log[b] - u * angle);
                }
            }
        }
    }
    return result;
}

// Pointwise gas variables. The slab has an exact finite-amplitude solution.
// The wave is a linearized solution at sound speed one on a box of length 3.
struct Primitive {
    double rho, pressure;
    Vec velocity;
};

inline Primitive periodicGas(Vec const& x, double time, bool slab, bool unstable) {
    double const phase = (x[0] + 2 * x[1] + 2 * x[2]) / 3;
    if (slab) {
        // Hanawa & Mullen, eqs. 75-79. |k|=1 and 4 pi G=1.
        double const t = phase - 2 * time / 3;
        constexpr double a = 0.3;
        double const fundamental = std::cos(t);
        double const harmonic = a / 3 * std::cos(2 * t);
        double const density = 1 + a * (fundamental + harmonic);
        double const pressure = 6 +
            a *
                ((1 - a * a / 12) * fundamental + harmonic +
                    a * a / 12 * std::cos(3 * t) + a * a * a / 144 * std::cos(4 * t));
        return {density, pressure, {0.8, 0.6, 0}};
    }
    double const speed = std::sqrt(unstable ? 1.25 : 0.75);
    double const amplitude = unstable ? 1e-6 * std::exp(2 * pi * speed * time) : 1e-6;
    double const t = 2 * pi * (phase + (unstable ? 0 : speed * time));
    double const sine = std::sin(t);
    double const change = amplitude * sine;
    double const velocity = amplitude * speed / 3 * (unstable ? std::cos(t) : -sine);
    return {1 + change, 0.6 + change, {velocity, 2 * velocity, 2 * velocity}};
}

inline constexpr double fallTime = pi / (2 * std::numbers::sqrt2);

// Pressureless collapse with M=R=G=1 (Mandal et al. eq. 46).
inline double freeFallDensity(double time) {
    double lo = 0, hi = pi / 2;
    for (int i = 0; i < 56; ++i) {
        double const t = (lo + hi) / 2;
        if ((2 * t + std::sin(2 * t)) * fallTime < time * pi)
            lo = t;
        else
            hi = t;
    }
    return (3 / (4 * pi)) / std::pow(std::cos((lo + hi) / 2), 6);
}

}    // namespace problems::self_gravity
