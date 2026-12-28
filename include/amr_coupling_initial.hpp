// Shared unit-cube initial data for the serial and owner-resident source problem.
#pragma once

#include <array>

#include "amr_hydro.hpp"
#include "amr_light_initial.hpp"

namespace amr::coupling {

inline auto material(std::array<double, 3> const& x) {
    amr::Hydro3D::State u;
    double const rho = 1 + 0.8 * bump(x[0] - .25, x[1] - .5, x[2] - .5);
    u.setDensity(rho);
    u.setMomentum({0.01 * rho, 0, 0});
    u.setEnergy(0.01005 * rho);
    u.setTau(u.entropyTracer(0.01 * rho));
    return u;
}

}    // namespace amr::coupling
