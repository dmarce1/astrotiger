#pragma once

#include <span>

namespace manufactured {

int nuclides();

// Network-order mass fractions and their derivatives with respect to phase.
void composition(double phase, std::span<double> x, std::span<double> dx);

// rho in units of 1e7 g/cm^3, temperature in units of 1e9 K. Return the
// heating in erg/g per code time and write mass fraction rates per code time.
double reaction(double rho, double temperature, std::span<double const> x, std::span<double> dxdt);

void checkReaction();

}    // namespace manufactured
