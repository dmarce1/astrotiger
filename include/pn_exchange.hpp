// Local gray exchange for Legendre moments in an axisymmetric slab.
#pragma once

#include <array>
#include <span>

#include "opacities.hpp"

namespace radiation {

// Return S at the implicit stage U = u + diagonalDt * S, or S(u) for
// a zero diagonal. P0 (= M0) stores only E and requires stationary gas.
// For N >= 1, u[0] = E, u[1] = F/c. Gas is (mx, 0, 0, Eg) and its
// rates are -R/c * rate[1] and -R * rate[0] for R = clight_rsla.
void pnStageRate(std::span<double const> u, std::span<double> rate,
    std::array<double, 4> const& gas, double rho, double mu, Opacities opacity, double gamma,
    double diagonalDt, double clight_rsla);

// Evaluate the same rate and replace u and gas with the solved stage.
// The radiation and rate buffers must be separate.
void pnStage(std::span<double> u, std::span<double> rate,
    std::array<double, 4>& gas, double rho, double mu, Opacities opacity, double gamma,
    double diagonalDt, double clight_rsla);

}    // namespace radiation
