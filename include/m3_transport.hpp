// Cell-local gray M3 collision operator for IMEX radiation transport.
#pragma once

#include <array>
#include <cstddef>
#include <span>

#include "m3_closure.hpp"
#include "opacities.hpp"
#include "options.hpp"

namespace astro_cuda {
class GrayWorkspace;
}

namespace radiation {

// Unsplit first-order periodic transport with optional stationary scattering.
// The x axis is contiguous. Use disjoint buffers, as for transportM2.
// Reuse an optional caller-owned workspace from cuda_radiation.hpp across steps.
void transportM3(std::span<M3 const> input, std::span<M3> output, std::array<std::size_t, 3> shape,
    double dx, double dt, double chi = 0, double clight_rsla = getOptions().radiation.clightRsla,
    astro_cuda::GrayWorkspace *workspace = nullptr);

// Same gas units and entropy tracer as solveImplicitM2. Use the x-polar
// quadrature for slab problems. Failure leaves both inputs unchanged.
int solveImplicitM3(M3& u, std::array<double, 4>& gas, double rho, double mu, Opacities opacity,
    double gamma, double dt, double* tau = nullptr,
    double clight_rsla = getOptions().radiation.clightRsla, bool slab = false);

// Return dU/dt at the diagonal implicit stage, or at the input if diagonalDt
// is zero. The gas receives -R dE/dt and -R/c dH/dt for H = F/c and R = c/chat.
M3 m3StageRate(M3 const& u, std::array<double, 4> const& gas, double rho, double mu,
    Opacities opacity, double gamma, double diagonalDt, double clight_rsla, bool slab);

}    // namespace radiation
