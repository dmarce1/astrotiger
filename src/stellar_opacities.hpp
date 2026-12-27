// Adapted from OctoTiger. Copyright (c) 2019, 2026 AUTHORS
// Distributed under the Boost Software License, Version 1.0 (LICENSE_1_0.txt).
#pragma once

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

// Only the analytic model needs to form a fitted Rosseland extinction.
struct Fit {
    long double ffBf;
    double scattering;

    double planck(double const Z) const {
        return double(30.262 * (Z + 0.0001) * ffBf);
    }
};

Fit fit(long double column, long double rhoCgs, long double T, double X);

}    // namespace stellar_opacity
