// Adapted from OctoTiger. Copyright (c) 2019, 2026 AUTHORS
// Distributed under the Boost Software License, Version 1.0 (LICENSE_1_0.txt).
#pragma once

#include "constants.hpp"
#include "opacities.hpp"

namespace stellar_opacity {

// Column density in g/cm² across one code length.
inline long double columnDensity(double const rho, Units const& units) {
    return static_cast<long double>(rho) * (units.code2g() / units.code2cm()) / units.code2cm();
}

inline long double idealTemperature(
    double const rho, double const e, double const mu, double const gamma) {
    auto const constants = getCgsConstants();
    // Specific energy has units c^2. Use the CGS ratio directly so tiny
    // code-unit constants do not disappear separately.
    return (gamma - 1.L) * mu * (constants.amu / constants.kB) * sqr(constants.c) * e / rho;
}

Opacities fit(long double column, long double rhoCgs, long double T, double X, double Z);

}    // namespace stellar_opacity
