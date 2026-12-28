#pragma once

#include <cstddef>

#include "amr_radiation.hpp"
#include "problems.hpp"
#include "radiation_problems.hpp"

namespace problems {

template <class State>
using PulseMesh = amr::Radiation<State, 1>;

// Keep the Fourier reference in the slab driver. The standalone CUDA
// radiation target links the periodic integrator without gaussian_pulse.cpp.
template <class State>
std::size_t evolveGaussianFV(Run const& run, PulseMesh<State>& mesh,
    void (*resample)(PulseMesh<State>&, int));

}    // namespace problems
