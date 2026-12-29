#pragma once

#include "radiation.hpp"

namespace radiation::detail {
// AMR has already validated the opacity, material parameters, ratio and timestep.
// Density and both evolving states are still checked at each node.
int solveImplicitNode(std::array<double, 4>& radiation, std::array<double, 4>& gas, double rho,
    double mu, Opacities opacity, double gamma, double dt, double* tau, double clight_rsla);
}    // namespace radiation::detail
