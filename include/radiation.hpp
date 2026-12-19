// Implicit gas and radiation source update in three spatial dimensions.
#pragma once

#include <array>

#include "opacities.hpp"

// uR = (F/c, Er), uG = (rho v, Eg). Freeze the opacities for one backward Euler step.
// Pass the entropy tracer by address to recover and update it during exchange.
int solveImplicitRadiation(std::array<double, 4>& radiation, std::array<double, 4>& gas, double rho,
    double mu, double kappa, double chi, double gamma, double dt, double* tau = nullptr);

int solveImplicitRadiation(std::array<double, 4>& radiation, std::array<double, 4>& gas, double rho,
    double mu, Opacities opacity, double gamma, double dt, double* tau = nullptr);

// Return the thermal energy used by the implicit stage before synchronizing tau.
int solveImplicitRadiationStage(std::array<double, 4>& radiation, std::array<double, 4>& gas,
    double rho, double mu, Opacities opacity, double gamma, double dt, double const* tau,
    double& thermal);
