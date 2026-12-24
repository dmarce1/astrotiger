#pragma once

#include <array>
#include <cmath>
#include <numbers>

namespace problems {

struct GravitySample {
    double density;
    double potential;
    std::array<double, 3> acceleration;
};

// Centered sphere with rho proportional to (1-r^2/R^2)^6, truncated at R.
// B(t) = integral_0^1 u^2 (1-t u^2)^6 du, t = r^2/R^2.
inline GravitySample gravitySphere(
    std::array<double, 3> const& x, double radius, double mass, double G) {
    auto const B = [](double t) {
        return 1.0 / 3 +
            t *
            (-6.0 / 5 +
                t * (15.0 / 7 + t * (-20.0 / 9 + t * (15.0 / 11 + t * (-6.0 / 13 + t / 15)))));
    };
    double const r2 = x[0] * x[0] + x[1] * x[1] + x[2] * x[2];
    double const t = r2 / (radius * radius);
    if (t >= 1) {
        double const potential = -G * mass / std::sqrt(r2);
        return {
            0, potential, {potential * x[0] / r2, potential * x[1] / r2, potential * x[2] / r2}};
    }
    double const central = mass / (4 * std::numbers::pi * radius * radius * radius * B(1));
    double const q = 1 - t;
    double const q3 = q * q * q;
    double const factor = -4 * std::numbers::pi * G * central;
    double const a = factor * B(t);
    return {central * q3 * q3, a * r2 + factor * radius * radius * q3 * q3 * q / 14,
        {a * x[0], a * x[1], a * x[2]}};
}

inline GravitySample gravityWave(
    std::array<double, 3> const& x, double length, double mass, double G) {
    double const k = 2 * std::numbers::pi / length;
    double const phase = k * (x[0] + x[1] + x[2]);
    double const mean = mass / (length * length * length);
    double const amplitude = 2 * std::numbers::pi * G * mean / (3 * k * k);
    double const g = -amplitude * k * std::sin(phase);
    return {mean * (1 + 0.5 * std::cos(phase)), -amplitude * std::cos(phase), {g, g, g}};
}

}    // namespace problems
