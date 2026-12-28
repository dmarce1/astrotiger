#pragma once

#include <cstddef>

#include "amr_radiation.hpp"
#include "problems.hpp"
#include "radiation_problems.hpp"

namespace problems {

using PulseMesh = amr::Radiation<Moments, 1>;

// Keep the Fourier reference in the slab driver. The standalone CUDA
// radiation target links the periodic integrator without gaussian_pulse.cpp.
std::size_t evolveGaussianFV(Run const& run, PulseMesh& mesh, void (*resample)(PulseMesh&, int));

}    // namespace problems
