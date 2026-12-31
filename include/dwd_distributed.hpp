#pragma once

#include "amr_launch.hpp"
#include "dwd.hpp"
#include "dwd_orbit.hpp"

namespace dwd {

struct Step {
    amr::distributed::Result evolution;
    double escapedMass = 0, escapedEnergy = 0, escapedJ = 0;
};

void configureHydro(double length, int levels, int regrid);

// The driver needs the synchronized state after every orbit update. Launch
// exactly one coupled coarse interval, including both source halves.
Step advance(OrbitMesh &mesh, amr::PeriodicGravity<OrbitMesh> &field,
    Settings const &s, double constant, double time, double until);

}    // namespace dwd
