// Implicit gas and radiation source update in three spatial dimensions.
#pragma once

#include <array>

int solveImplicitRadiation(std::array<double, 4>& radiation, std::array<double, 4>& gas, double rho,
    double mu, double kappa, double chi, double gamma, double dt);
