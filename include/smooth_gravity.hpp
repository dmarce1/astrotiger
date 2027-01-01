// Compact sources for the isolated gravity tests in units G=1.
#pragma once

#include <algorithm>
#include <cmath>
#include <numbers>

#include "gravity_problem.hpp"
#include "literature_gravity.hpp"

namespace problems::self_gravity {

// Ferrers n=6, Lanzoni & Ciotti (2003), eqs. 4-6, astro-ph/0303553.
// 3 integral_0^1 s^2 (1-s^2)^6 ds = 1024/15015. Match the mass of
// a unit-density ellipsoid with the same axes. For binary components
// only the shape enters; each sampled mass is normalized separately.
inline constexpr double ferrersCentral = 15015. / 1024;

inline double taper(double m2) {
    double const q = std::max(0., 1 - m2);
    double const q3 = q * q * q;
    return q3 * q3;
}

inline double ferrersDensity(Vec const &x, double a, double c) {
    double const s2 = (x[0] * x[0] + x[1] * x[1]) / (a * a) + x[2] * x[2] / (c * c);
    return ferrersCentral * taper(s2);
}

inline Field smoothSphere(Vec const &x, double radius, double mass) {
    auto const ref = gravitySphere(x, radius, mass, 1.);
    return {ref.potential, ref.acceleration};
}

// Confocal potential integral (Lanzoni & Ciotti, Appendix A) with
// t = 1/sqrt(c^2+u), extending to the exterior by stopping at m^2=1.
// At the moving endpoint the integrand vanishes. Differentiate inside
// the integral and share the quadrature for Phi and both force factors.
inline Field ferrers(Vec const &x, double a, double c) {
    using Rule = dg_detail::Rule<32, Quadrature::gaussLegendre>;
    double const f2 = (a - c) * (a + c);
    double const R2 = x[0] * x[0] + x[1] * x[1], z2 = x[2] * x[2];
    double const d = R2 + z2 - f2;
    double const b2 = std::max(c * c, .5 * (d + std::hypot(d, 2 * std::sqrt(f2) * x[2])));
    double const scale = .5 / std::sqrt(b2);
    double phi = 0, radial = 0, vertical = 0;
    for (int i = 0; i < 32; ++i) {
        double const t = scale * double(1 + Rule::nodes[i]);
        double const t2 = t * t;
        double const inv = 1 / std::fma(f2, t2, 1.);
        double const q = std::fma(-t2, std::fma(R2, inv, z2), 1.);
        double const q3 = q * q * q;
        double const w = double(Rule::weights[i]) * inv * (q3 * q3);
        phi = std::fma(w, q, phi);
        radial = std::fma(w * t2, inv, radial);
        vertical = std::fma(w, t2, vertical);
    }
    double const k = -2 * std::numbers::pi * ferrersCentral * a * a * c * scale;
    return {k * phi / 7, {2 * k * radial * x[0], 2 * k * radial * x[1], 2 * k * vertical * x[2]}};
}

}    // namespace problems::self_gravity
