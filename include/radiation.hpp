// Implicit gas and radiation source update in three spatial dimensions.
#pragma once

#include <array>

#include "opacities.hpp"
#include "options.hpp"

// Exact backward Euler for the Marshak test's fixed, equal-capacity material.
// The radiation array stores all flux components followed by energy.
inline void stationaryExchange(auto& u, double& material, Opacities const opacity,
    double const reducedCdt, double const clight_rsla) {
    // The optical depths can exceed double range even when the transfer
    // and the remaining flux are representable.
    long double const dt = reducedCdt;
    long double const z = dt * opacity.kappa;
    // Both new energies contain the same weighted sum. Form them directly
    // to retain the residual heat when almost all of it transfers to radiation.
    long double const ratio = clight_rsla;
    long double const common = z * (material + ratio * u.back());
    long double const inverse = 1 / (1 + (1 + ratio) * z);
    material = (material + common) * inverse;
    u.back() = (u.back() + common) * inverse;
    long double const damping = 1 / (1 + dt * opacity.chi);
    for (std::size_t i = 0; i + 1 < u.size(); ++i) {
        u[i] *= damping;
    }
}

// uR = (F/c, Er), uG = (rho v, Eg). Freeze the opacities for one backward Euler step.
// Pass the entropy tracer by address to recover and update it during exchange.
// R = clight_rsla = c/c_hat. Gas + R * radiation is conserved in energy units.
int solveImplicitRadiation(std::array<double, 4>& radiation, std::array<double, 4>& gas, double rho,
    double mu, double kappa, double chi, double gamma, double dt, double* tau = nullptr,
    double clight_rsla = getOptions().radiation.clightRsla);

int solveImplicitRadiation(std::array<double, 4>& radiation, std::array<double, 4>& gas, double rho,
    double mu, Opacities opacity, double gamma, double dt, double* tau = nullptr,
    double clight_rsla = getOptions().radiation.clightRsla);

// Return the thermal energy used by the implicit stage before synchronizing tau.
int solveImplicitRadiationStage(std::array<double, 4>& radiation, std::array<double, 4>& gas,
    double rho, double mu, Opacities opacity, double gamma, double dt, double const* tau,
    double& thermal, double clight_rsla = getOptions().radiation.clightRsla);
