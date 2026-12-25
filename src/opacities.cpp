// Adapted from OctoTiger. Copyright (c) 2019, 2026 AUTHORS
// Distributed under the Boost Software License, Version 1.0 (LICENSE_1_0.txt).
#include <cmath>

#include "constants.hpp"
#include "opacities.hpp"

namespace {

// Column density in g/cm² across one code length.
double columnDensity(double const rho, Units const& units) {
    return rho * (units.code2g() / sqr(units.code2cm()));
}

}    // namespace

Opacities opacities(double const rho, double const e, double const mu, double const gamma,
    double const X, double const Z) {
    if (rho == 0 && e == 0) {
        return {};    // Vacuum has no absorbers or scatterers and no defined temperature.
    }
    auto const constants = getCodeConstants();
    auto const& units = getUnits();
    double const column = columnDensity(rho, units);
    double const rhoCgs = column / units.code2cm();
    double const T = (gamma - 1) * mu * (constants.amu / constants.kB) * (e / rho) * units.code2K();
    double const invT = 1 / T;
    double const ffBf = column * 4e25 * (1 + X) * rhoCgs * sqr(invT) * invT * std::sqrt(invT);
    double const f1 = sqr(T) + 2.7e11 * rhoCgs;
    double const f2 = 1 + std::pow(T / 4.5e8, 0.86);
    double const scattering = column * (1 + X) * 0.2 * sqr(T) / (f1 * f2);
    return {30.262 * (Z + 0.0001) * ffBf, (Z + 0.001) * ffBf + scattering, scattering};
}

Opacities shockOpacities(double const rho) {
    constexpr double kMassOpacity = 3.115e-10 / 7.78e-10;    // cm²/g
    double const chi = kMassOpacity * columnDensity(rho, getUnits());
    return {chi, chi, 0};
}

Opacities sphereOpacities(double const rho, double const absorptionFraction) {
    constexpr double kMassOpacity = 1.19e-11 / 3e-11;    // cm²/g
    double const chi = kMassOpacity * columnDensity(rho, getUnits());
    return {absorptionFraction * chi, chi, (1 - absorptionFraction) * chi};
}
