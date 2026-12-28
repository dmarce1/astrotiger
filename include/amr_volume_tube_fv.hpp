// First-order volume tubes. Only the x boundaries are physical.
#pragma once

#include <array>

#include "amr_planar_step.hpp"
#include "amr_volume_tube_mesh.hpp"

namespace amr::volume_tube {

namespace ref = problems::literature_hydro;
using Integral = std::array<double, 5>;    // mx, my, mz, rho, E
using Boundary = physical::Boundary<3>;
using physical::Domains;
using physical::localPhase;

template <class State>
using Stepper = physical::Stepper<State, Mesh<State>, 1>;

}    // namespace amr::volume_tube
