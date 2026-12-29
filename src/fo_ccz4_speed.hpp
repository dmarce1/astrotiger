#pragma once

#include <algorithm>
#include <array>
#include <cmath>

#include "fo_ccz4.hpp"
#include "fo_ccz4_metric.hpp"

namespace fo_ccz4::detail {

// Leave ample exponent range for the products in the principal part,
// including alpha^2 mu, alpha phi^2 e^2 and the characteristic speeds.
inline bool wideCoefficients(State const &u, Parameters const &p) {
    return std::abs(u[logAlpha]) > 16 || std::abs(u[logPhi]) > 16 || p.e > 0x1p32
        || (!p.frozenShift && (p.f > 0x1p32 || p.mu > 0x1p32 || p.mu < 0x1p-1021));
}

template <class Real>
inline Real characteristicSpeed(State const &u, Parameters const &p) {
    // Eqs. (31), (A6)-(A10). The fastest cleaning, lapse, driver and curl modes.
    Real const alpha = std::exp(Real(u[logAlpha])), phi = std::exp(Real(u[logPhi]));
    Real speed = alpha * phi * std::max(1.0, p.e);
    if (!p.harmonic) {
        speed = std::max(speed, phi * std::sqrt(2 * alpha));
    }
    if (!p.frozenShift) {
        speed = std::max({speed, std::sqrt(4 * Real(p.f) / 3), alpha * std::sqrt(0.5 * Real(p.mu))});
    }
    return speed;
}

template <class Real>
inline Real axisSpeed(State const &u, Metric const &h, Real speed, int d) {
    return std::abs(u[beta + d]) + std::sqrt(Real(h.inv[d][d])) * speed;
}

// The lapse factors and inverse spatial metric do not depend on the
// direction. Evaluate them once when all three speeds are needed.
template <class Real>
inline std::array<double, 3> signalSpeedsImpl(State const &u, Parameters const &p) {
    Real const speed = characteristicSpeed<Real>(u, p);
    Metric const h(u);
    std::array<double, 3> result;
    for (int d = 0; d < 3; ++d) {
        result[d] = double(axisSpeed(u, h, speed, d));
    }
    return result;
}

inline std::array<double, 3> signalSpeeds(State const &u, Parameters const &p) {
    if (wideCoefficients(u, p)) [[unlikely]] {
        return signalSpeedsImpl<long double>(u, p);
    }
    return signalSpeedsImpl<double>(u, p);
}

} // namespace fo_ccz4::detail
