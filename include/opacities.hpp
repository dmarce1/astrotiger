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

// OPAL GN93hz Rosseland extinction, LANL TOPS Planck absorption and
// electron scattering derived from TOPS ionization, all in cm²/g.
// Each throws invalid_argument for unphysical inputs and out_of_range outside
// its own available interpolation cells.
double opalRosseland(double rhoCgs, double temperatureK, double X, double Z);
double topsPlanck(double rhoCgs, double temperatureK, double X, double Z);

// The standalone scattering estimate is independent of the OPAL total.
double topsScattering(double rhoCgs, double temperatureK, double X, double Z);

// Code-unit models for an EOS-supplied temperature or an ideal gas. Require both
// tables. Use OPAL for chi, TOPS for kappa and TOPS-based scattering capped at chi.
Opacities opalOpacities(double rho, double temperatureK, double X, double Z);
Opacities opalOpacities(double rho, double e, double mu, double gamma, double X, double Z);

inline constexpr Opacities kMarshakOpacities{100, 100, 0, true};
inline constexpr Opacities kGaussianOpacities{0, 5, 5};
inline constexpr double kHeatingAbsorption = 1e-5;
inline constexpr double kCoolingAbsorption = 1e-7;

Opacities shockOpacities(double rho);
Opacities sphereOpacities(double rho, double absorptionFraction = 0.0);
