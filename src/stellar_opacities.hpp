// Adapted from OctoTiger. Copyright (c) 2019, 2026 AUTHORS
// Distributed under the Boost Software License, Version 1.0 (LICENSE_1_0.txt).
#pragma once

#include <cmath>
#include <limits>

#include "constants.hpp"

namespace stellar_opacity {

// Column density in g/cm² across one code length.
inline long double columnDensity(double const rho, Units const& units) {
    double const length = units.code2cm();
    return static_cast<long double>(rho) * (units.code2g() / length) / length;
}

inline long double idealTemperature(
    double const rho, double const e, double const mu, double const gamma) {
    auto const constants = getCgsConstants();
    // Specific energy has units c^2. Use the CGS ratio directly so tiny
    // code-unit constants do not disappear separately.
    return (gamma - 1.L) * mu * (constants.amu / constants.kB) * sqr(constants.c) * e / rho;
}

inline double scattering(long double const column, long double const rhoCgs,
    long double const T, double const X) {
    long double const invT = 1 / T;
    double const hydrogenFactor = 1 + X;
    // Cancel T^2 before evaluating the scattering suppression.
    long double const f1 = 1 + 2.7e11L * rhoCgs * invT * invT;
    // Narrow only the dimensionless temperature on the usual double path.
    long double const reduced = T / 4.5e8;
    long double const f2 = 1 + (reduced <= std::numeric_limits<double>::max() ?
        std::pow(double(reduced), 0.86) : std::pow(reduced, 0.86));
    return column * hydrogenFactor * 0.2 / f1 / f2;
}

}    // namespace stellar_opacity
