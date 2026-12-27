// Periodic second-order Lagrangian initial conditions for collisionless matter.
#pragma once

#include <cstddef>
#include <vector>

#include "dark_matter.hpp"
#include "lpt_parameters.hpp"

namespace dark_matter {

// One cold matter species samples the signed CDM+baryon transfer. Length is
// in Mpc, time in Mpc/c, and G in the corresponding code units. Use
// parameters.background.expansion(a) for the subsequent particle evolution.
// Count must be N^3 (2 N^3 for the two interleaved close-packed lattices).
std::vector<Particle> generate2Lpt(cosmology::LptParameters const& parameters, double a,
    double length, std::size_t count, double gravityConstant);

}    // namespace dark_matter
