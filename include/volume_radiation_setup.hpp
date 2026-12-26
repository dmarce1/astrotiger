// Cartesian counterparts of the gray slab and sphere problems.
#pragma once

#include <array>
#include <limits>
#include <string_view>
#include <vector>

#include "opacities.hpp"

namespace problems::volume {

using Point = std::array<double, 3>;

enum class Material {
    none,       // Free streaming or pure scattering.
    linear,     // Fixed material, equilibrium E = heat.
    thermal,    // Fixed material, equilibrium E = aR (heat / (rho cv))^4.
    bath,       // Fixed emitter, equilibrium E = 1 inside the sphere.
    exchange,   // Moving gas, local exchange only.
    hydro       // Moving gas with hydrodynamic fluxes.
};
enum class Boundary { periodic, reflect, fixed, vacuum, outflow, marshak };

struct State {
    double rho = 0, heat = 0;    // Internal energy per volume.
    Point velocity{};
    std::array<double, 16> radiation{};    // E, F/c, P, Q in radiation::M3 order.
    double source = 0;                   // Isotropic radiation power per volume.
};

struct Setup {
    // The base name excludes the dimension and closure suffixes.
    Setup(std::string_view base, int rank, int width, std::string_view mode = {});

    int rank, width;
    Material material = Material::none;
    bool radial = false;
    double length = 1, origin = 0;    // Code lengths, same limits along each axis.
    // Multiply physical values by these factors to obtain code units.
    // timeUnit converts the run's own time variable, including sound crossings.
    double lengthUnit = 1, timeUnit = 1, densityUnit = 1, energyUnit = 1, speedUnit = 1;
    double mu = 1, gamma = 5. / 3, cv = 1, aR = 1;
    double rhoFloor = 0, heatFloor = 0;
    double sourceEnd = std::numeric_limits<double>::infinity();

    State initial(int i, int j, int k) const;
    Opacities opacity(double rho) const;
    Boundary boundary(int axis, int side) const;    // side = -1 or +1.
    double bath(int side) const;                    // Marshak incoming bath.

private:
    enum class Kind {
        heating, cooling, subcritical, supercritical, blast, equilibrium,
        sphere, suOlson, pulse, tube, wave, dust, marshak, gaussian, front, radiation
    };
    Kind kind_;
    double extinction_ = 0;
    double radius_ = 0;
    std::vector<State> planar_;
    std::vector<double> gaussian_, column_;
};

}    // namespace problems::volume
