#pragma once

#include <array>

#include "amr_hydro.hpp"
#include "helmholtz_state.hpp"

namespace amr {
template <typename Mesh>
class PeriodicGravity;
}

namespace scf {
struct Model;
}

namespace dwd {

using OrbitMesh = amr::HydroImpl<amr::Hydro::RK, 3, HelmholtzState>;

// Synchronized endpoint in code units and box-centered coordinates. Densities
// are in g/cm^3. Work and torque are signed cumulative changes to E and J_z.
struct Orbit {
    std::array<std::array<double, 3>, 2> center{}, velocity{};
    std::array<double, 2> mass{}, boundMass{}, peakDensity{};
    std::array<double, 3> l1{};
    double separation{}, omega{}, l1Density{};
    double work{}, torque{}, switchTime = -1;
    bool driving = true, l1Valid = false, pointMassL1 = false;
};

Orbit initialOrbit(scf::Model const& model);

// Call with dt=0 on the freshly mapped pair, then after each accepted
// synchronized step. Restore Orbit together with the mesh on continuation.
void updateOrbit(Orbit& orbit, OrbitMesh& mesh, amr::PeriodicGravity<OrbitMesh> const& gravity,
    double time, double dt, double cutoff = 1.e4, bool allowPointMass = false,
    double shrinkCmS = 1.e7);

}    // namespace dwd
