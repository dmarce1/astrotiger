// Two-dimensional ideal-gas initial data on the periodic unit square.
#pragma once

#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <numbers>

#include "euler_state.hpp"

namespace problems {

inline EulerState<double, 2> hydroState(double rho, double vx, double vy, double pressure) {
    EulerState<double, 2> state;
    state.setDensity(rho);
    state.setMomentum({rho * vx, rho * vy});
    double const thermal = pressure * state.kInverseGammaMinusOne;
    state.setTau(state.entropyTracer(thermal));
    state.setEnergy(thermal + 0.5 * rho * (vx * vx + vy * vy));
    return state;
}

inline bool sedovCenter(std::array<double, 2> const &x, int width) {
    assert(width > 0 && width % 2 == 0);
    return std::max(std::abs(x[0] - 0.5), std::abs(x[1] - 0.5)) * width < 1.0;
}

inline EulerState<double, 2> sedov(std::array<double, 2> const& x, int width) {
    auto state = hydroState(1.0, 0.0, 0.0, 1e-4);
    // The four central cells each receive one quarter of the unit explosion energy.
    if (sedovCenter(x, width)) {
        state.setEnergy(state.getEnergy() + 0.25 * width * width);
        state.setTau(state.entropyTracer(state.getEnergy()));
    }
    return state;
}

inline auto kelvinHelmholtzProfile(std::array<double, 2> const &x, auto makeState) {
    // McNally et al. (2012), equations 1–5. Distance is negative in the dense layer.
    double const distance = std::abs(x[1] - 0.5) - 0.25;
    double const vx = std::copysign(0.5 * (1.0 - std::exp(-std::abs(distance) / 0.025)), distance);
    double const vy = 0.01 * std::sin(4.0 * std::numbers::pi * x[0]);
    return makeState(1.5 - vx, vx, vy, 2.5);
}

inline EulerState<double, 2> kelvinHelmholtz(std::array<double, 2> const& x) {
    return kelvinHelmholtzProfile(x, hydroState);
}

inline auto greshoProfile(std::array<double, 2> const &x, auto makeState) {
    // Springel (2010), equations 121–122. Use angular velocity to include the origin.
    double const dx = x[0] - 0.5;
    double const dy = x[1] - 0.5;
    double const r2 = dx * dx + dy * dy;
    if (r2 < 0.04) {
        return makeState(1.0, -5.0 * dy, 5.0 * dx, 5.0 + 12.5 * r2);
    }
    if (r2 < 0.16) {
        double const r = std::sqrt(r2);
        double const omega = 2.0 / r - 5.0;
        double const pressure = 9.0 + 12.5 * r2 - 20.0 * r + 4.0 * std::log(5.0 * r);
        return makeState(1.0, -omega * dy, omega * dx, pressure);
    }
    return makeState(1.0, 0.0, 0.0, 3.0 + 4.0 * std::numbers::ln2);
}

inline EulerState<double, 2> gresho(std::array<double, 2> const& x) {
    return greshoProfile(x, hydroState);
}

}    // namespace problems
