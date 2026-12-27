#pragma once

#include <algorithm>
#include <array>
#include <cmath>

#include "fo_ccz4.hpp"
#include "fo_ccz4_metric.hpp"

namespace fo_ccz4::detail {

inline double characteristicSpeed(State const &u, Parameters const &p) {
    // Eqs. (31), (A6)-(A10). The fastest cleaning, lapse, driver and curl modes.
    double const alpha = std::exp(u[logAlpha]), phi = std::exp(u[logPhi]);
    double speed = alpha * phi * std::max(1.0, p.e);
    if (!p.harmonic) {
        speed = std::max(speed, phi * std::sqrt(2 * alpha));
    }
    if (!p.frozenShift) {
        speed = std::max({speed, std::sqrt(4 * p.f / 3), alpha * std::sqrt(0.5 * p.mu)});
    }
    return speed;
}

inline double axisSpeed(State const &u, Metric const &h, double speed, int d) {
    return std::abs(u[beta + d]) + std::sqrt(h.inv[d][d]) * speed;
}

// The lapse factors and inverse spatial metric do not depend on the
// direction. Evaluate them once when all three speeds are needed.
inline std::array<double, 3> signalSpeeds(State const &u, Parameters const &p) {
    double const speed = characteristicSpeed(u, p);
    Metric const h(u);
    std::array<double, 3> result;
    for (int d = 0; d < 3; ++d) {
        result[d] = axisSpeed(u, h, speed, d);
    }
    return result;
}

} // namespace fo_ccz4::detail
