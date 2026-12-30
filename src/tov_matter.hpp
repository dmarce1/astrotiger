// Shared zero-temperature enthalpy inversion for the spherical and rotating stars.
#pragma once

#include <cmath>

#include "tov.hpp"

namespace tov::detail {

struct Matter {
    double rho, pressure, energy; // total rest-frame energy density, including rest mass
};

inline Matter matter(double logH, bool hybrid) {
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

inline Center center(double rho, bool hybrid) {
    if (hybrid) {
        auto const gas = valencia::cold(rho);
        return {std::log1p(gas.epsilon + gas.pressure / rho),
            {rho, gas.pressure, rho * (1 + gas.epsilon)}, true};
    }
    return {std::log1p(2 * kappa * rho), {rho, kappa * rho * rho, rho * (1 + kappa * rho)}, false};
}

} // namespace tov::detail
