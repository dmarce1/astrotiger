// Internal interface between the EB realization and CosmicTiger's 2LPT kernel.
#pragma once

#include <complex>
#include <cstddef>
#include <functional>
#include <span>
#include <vector>

#include "dark_matter.hpp"
#include "grid.hpp"
#include "lpt_parameters.hpp"

namespace dark_matter::lpt {

using Complex = std::complex<double>;
// Fill the local half-spectrum, first delta, then d(delta)/d ln a.
// Coefficients include the volume factor. FFTW's inverse is unnormalized.
using Fill = std::function<void(std::span<Complex>, bool derivative)>;

template <typename Rows = std::vector<Particle>>
Rows lattice(Grid grid, double length, bool closePack, double mass,
    double a2H, double f2, Fill const& fill);

inline std::vector<Particle> lattice(int n, double length, bool closePack, double mass,
    double a2H, double f2, Fill const& fill) {
    return lattice({n, 0, n, nullptr}, length, closePack, mass, a2H, f2, fill);
}

int side(std::size_t count, bool closePack);
template <typename Rows = std::vector<Particle>>
Rows generate(Grid grid, cosmology::LptParameters const& parameters, double a,
    double length, std::size_t count, double gravityConstant);

}    // namespace dark_matter::lpt
