// Internal interface between the EB realization and CosmicTiger's 2LPT kernel.
#pragma once

#include <complex>
#include <functional>
#include <span>
#include <vector>

#include "dark_matter.hpp"

namespace dark_matter::lpt {

using Complex = std::complex<double>;
// Fill an N x N x (N/2 + 1) half-spectrum, first delta, then d(delta)/d ln a.
// Coefficients include the volume factor. FFTW's inverse is unnormalized.
using Fill = std::function<void(std::span<Complex>, bool derivative)>;

std::vector<Particle> lattice(int n, double length, bool closePack, double mass,
    double a2H, double f2, Fill const& fill);

}    // namespace dark_matter::lpt
