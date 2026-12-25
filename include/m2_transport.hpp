// Finite-volume transport and cell-local material exchange for gray M2.
#pragma once

#include <array>
#include <cstddef>
#include <span>

#include "m2_closure.hpp"
#include "opacities.hpp"
#include "options.hpp"

namespace radiation {

// Unsplit Lax-Friedrichs step on a periodic Cartesian grid (x fastest).
// Use disjoint input and output buffers. A singleton axis is inactive.
// chi is optional stationary, isotropic scattering. For moving matter use
// chi = 0 here, then solveImplicitM2 on each transported cell.
void transportM2(std::span<M2 const> input, std::span<M2> output, std::array<std::size_t, 3> shape,
    double dx, double dt, double chi = 0, double clight_rsla = getOptions().radiation.clightRsla);

// Backward Euler with frozen opacities. Same gas units and tracer as
// solveImplicitRadiation. Leaves the input unchanged on failure.
int solveImplicitM2(M2& u, std::array<double, 4>& gas, double rho, double mu, Opacities opacity,
    double gamma, double dt, double* tau = nullptr,
    double clight_rsla = getOptions().radiation.clightRsla);

}    // namespace radiation
