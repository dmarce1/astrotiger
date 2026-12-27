// Adapted from OctoTiger. Copyright (c) 2019, 2026 AUTHORS
// Distributed under the Boost Software License, Version 1.0 (LICENSE_1_0.txt).
#include <cmath>

#include "constants.hpp"
#include "opacities.hpp"
#include "stellar_opacities.hpp"

Opacities opacities(double const rho, double const e, double const mu, double const gamma,
    double const X, double const Z) {
    if (rho == 0 && e == 0) {
        return {};    // Vacuum has no absorbers or scatterers and no defined temperature.
    }
    auto const& units = getUnits();
    long double const column = stellar_opacity::columnDensity(rho, units);
    long double const rhoCgs = column / units.code2cm();
    long double const T = stellar_opacity::idealTemperature(rho, e, mu, gamma);
    long double const invT = 1 / T;
    double const hydrogenFactor = 1 + X;
    long double const ffBf =
        column * 4e25L * hydrogenFactor * rhoCgs * invT * invT * invT * std::sqrt(invT);
    double const scattering = stellar_opacity::scattering(column, rhoCgs, T, X);
    return {double(30.262 * (Z + 0.0001) * ffBf), double((Z + 0.001) * ffBf + scattering),
        scattering};
}

Opacities shockOpacities(double const rho) {
    constexpr double kMassOpacity = 3.115e-10 / 7.78e-10;    // cm²/g
    double const chi = kMassOpacity * stellar_opacity::columnDensity(rho, getUnits());
    return {chi, chi, 0};
}

Opacities sphereOpacities(double const rho, double const absorptionFraction) {
    constexpr double kMassOpacity = 1.19e-11 / 3e-11;    // cm²/g
    double const chi = kMassOpacity * stellar_opacity::columnDensity(rho, getUnits());
    return {absorptionFraction * chi, chi, (1 - absorptionFraction) * chi};
}
