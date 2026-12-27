// Unit-period gauge wave, Dumbser et al., arXiv:1707.09910, Eqs. (52)–(53).
#pragma once

#include <array>
#include <cmath>
#include <numbers>
#include <stdexcept>

#include "fo_ccz4.hpp"

namespace fo_ccz4 {

// Harmonic slicing and zero shift. H = 1 - amplitude sin(2 pi (x_axis - t))
// is both the longitudinal spatial metric component and the squared lapse.
inline State gaugeWave(std::array<double, 3> const &x, double time, double amplitude = 0.1,
    int axis = 0) {
    if (axis < 0 || axis >= 3 || !(std::abs(amplitude) < 1.0)) {
        throw std::invalid_argument("Gauge wave requires axis 0–2 and |amplitude| < 1");
    }
    double const phase = 2 * std::numbers::pi * (x[axis] - time);
    double const delta = -amplitude * std::sin(phase);
    double const h = 1 + delta;
    double const a = -std::numbers::pi * amplitude * std::cos(phase) / h;
    State u{};
    u[logAlpha] = 0.5 * std::log1p(delta);
    u[logPhi] = -u[logAlpha] / 3;
    u[A + axis] = a;
    u[P + axis] = -a / 3;
    u[K] = a / std::sqrt(h);

    double const phi2 = std::exp(2 * u[logPhi]);
    for (int i = 0; i < 3; ++i) {
        double const g = i == axis ? phi2 * h : phi2;
        double const deviator = (i == axis ? 2 : -1) * g / 3;
        u[metric(i, i)] = g;
        u[at(i, i)] = deviator * u[K];
        u[D(axis, i, i)] = deviator * a;
    }
    // Z_i = 0 and det(g_tilde) = 1 imply GammaHat^i = -d_j g_tilde^ij.
    u[gammaHat + axis] = 4 * a / (3 * phi2 * h);
    return u;
}

} // namespace fo_ccz4

namespace problems {

struct Run;
void runFoCcz4(Run const &run);

} // namespace problems
