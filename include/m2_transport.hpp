// Reference finite-volume transport and local IMEX material exchange for gray M2.
#pragma once

#include <array>
#include <cstddef>
#include <span>

#include "m2_closure.hpp"
#include "opacities.hpp"
#include "options.hpp"

namespace astro_cuda {
class GrayWorkspace;
}

namespace radiation {

// Unsplit Lax-Friedrichs step on a periodic Cartesian grid (x fastest).
// Use disjoint input and output buffers. A singleton axis is inactive.
// chi is optional stationary, isotropic scattering. For moving matter use
// chi = 0 here, then solveImplicitM2 on each transported cell.
// Reuse an optional caller-owned workspace from cuda_radiation.hpp across steps.
void transportM2(std::span<M2 const> input, std::span<M2> output, std::array<std::size_t, 3> shape,
    double dx, double dt, double chi = 0, double clight_rsla = getOptions().radiation.clightRsla,
    astro_cuda::GrayWorkspace *workspace = nullptr);

// Backward Euler with frozen opacities. Same gas units and tracer as
// solveImplicitRadiation. Set slab for an x-polar quadrature, as in 1D DG.
// Leaves the input unchanged on failure.
int solveImplicitM2(M2& u, std::array<double, 4>& gas, double rho, double mu, Opacities opacity,
    double gamma, double dt, double* tau = nullptr,
    double clight_rsla = getOptions().radiation.clightRsla, bool slab = false);

// Radiation source dU/dt evaluated at the implicit stage, or directly at the
// supplied state for a zero diagonal. Gas receives -R dE/dt and -R/c dH/dt
// for R = clight_rsla and H = F/c. Slab symmetry is about the x axis.
M2 m2StageRate(M2 const& u, std::array<double, 4> const& gas, double rho, double mu,
    Opacities opacity, double gamma, double diagonalDt, double clight_rsla, bool slab);

}    // namespace radiation
