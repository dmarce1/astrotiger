// Adapted from OctoTiger. Copyright (c) 2019, 2026 AUTHORS
// Distributed under the Boost Software License, Version 1.0 (LICENSE_1_0.txt).
#pragma once

struct Opacities {
    double kappa;         // Planck mean absorption per code length.
    double chi;           // Rosseland mean extinction per code length.
    double scattering;    // Scattering contribution to chi.
    bool marshak = false;
};

// rho and thermal energy density e are in code units. X and Z are mass fractions.
Opacities opacities(double rho, double e, double mu, double gamma, double X, double Z);

// OPAL GN93hz Type 1 Rosseland extinction and LANL TOPS Planck absorption in cm²/g.
// Each throws invalid_argument for unphysical inputs and out_of_range outside
// its own available interpolation cells.
double opalRosseland(double rhoCgs, double temperatureK, double X, double Z);
double topsPlanck(double rhoCgs, double temperatureK, double X, double Z);

// Code-unit models for an EOS-supplied temperature or an ideal gas. Require both
// tables. Use OPAL for chi, TOPS for kappa and fitted scattering limited to chi.
Opacities opalOpacities(double rho, double temperatureK, double X, double Z);
Opacities opalOpacities(double rho, double e, double mu, double gamma, double X, double Z);

inline constexpr Opacities kMarshakOpacities{100, 100, 0, true};
inline constexpr Opacities kGaussianOpacities{0, 5, 5};
inline constexpr double kHeatingAbsorption = 1e-5;
inline constexpr double kCoolingAbsorption = 1e-7;

Opacities shockOpacities(double rho);
Opacities sphereOpacities(double rho, double absorptionFraction = 0.0);
