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

// Mass per unit depth inside r is M(1-q^7), q = 1-r^2/R^2. Integrate
// dPhi/dr = 2 G M(<r)/r, matching the exterior 2 G M log(r/L) at R.
inline GravitySample gravityDisk(
    std::array<double, 3> const& x, double length, double radius, double mass, double G) {
    double const r2 = x[0] * x[0] + x[1] * x[1];
    double const radius2 = radius * radius;
    if (r2 >= radius2) {
        double const a = -2 * G * mass / r2;
        return {0, 2 * G * mass * std::log(std::sqrt(r2) / length), {a * x[0], a * x[1], 0}};
    }
    double const q = 1 - r2 / radius2;
    // Evaluate (1-q^7)/(1-q) and its integral without cancellation at the center.
    double force = 0, integral = 0;
    for (int j = 7; j >= 1; --j) {
        force = 1 + q * force;
        integral = q * (1. / j + integral);
    }
    double const q3 = q * q * q;
    double const rho = 7 * mass / (std::numbers::pi * radius2) * q3 * q3;
    double const a = -2 * G * mass * force / radius2;
    return {rho, G * mass * (2 * std::log(radius / length) - integral), {a * x[0], a * x[1], 0}};
}

inline GravitySample gravityWave(
    std::array<double, 3> const& x, double length, double mass, double G, int dimensions = 3) {
    double const k = 2 * std::numbers::pi / length;
    double const phase = k * (x[0] + x[1] + (dimensions == 3 ? x[2] : 0));
    double const mean = mass / (length * length * (dimensions == 3 ? length : 1));
    double const amplitude = 2 * std::numbers::pi * G * mean / (dimensions * k * k);
    double const g = -amplitude * k * std::sin(phase);
    double const wave = std::cos(phase);
    return {mean * (1 + 0.5 * wave), -amplitude * wave, {g, g, dimensions == 3 ? g : 0}};
}

}    // namespace problems
