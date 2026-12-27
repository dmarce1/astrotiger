#pragma once

#include "mcfld/units.hpp"

namespace mcfld {

// Fully ionized solar-like mixture, X=0.70, Z=0.02 and free-free Gaunt factor 1.
// FLASH BremsstrahlungAndThomson grey prescription in CGS:
// https://flash.rochester.edu/site/flashcode/user_support/flash_ug_devel/node149.html
namespace material_defaults {
    inline constexpr double hydrogenFraction = 0.70;
    inline constexpr double metalFraction = 0.02;
    inline constexpr double meanMolecularWeight = 1.0 /
        (2.0 * hydrogenFraction + 0.75 * (1.0 - hydrogenFraction - metalFraction) +
            0.5 * metalFraction);
    inline constexpr KramersCoefficient kramersCoefficient =
        make<KramersCoefficient>(3.68e22 * (1.0 - metalFraction) * (1.0 + hydrogenFraction));
    inline constexpr MassOpacity scattering = make<MassOpacity>(0.2 * (1.0 + hydrogenFraction));
}    // namespace material_defaults

enum class OpacityModel { problemDefault, prescribed, kramers };

struct MaterialOpacity {
    OpacityModel model = OpacityModel::problemDefault;
    KramersCoefficient kramersCoefficient = material_defaults::kramersCoefficient;
    MassOpacity scattering = material_defaults::scattering;
};

// P1 extinction in normalized cell coordinates xi_d=(x_d-center_d)/h_d.
// Slopes carry extinction units and denote the full-cell change in each axis.
struct ExtinctionPolynomial {
    Extinction mean{};
    std::array<Extinction, 3> slope{};
    Extinction at(Vec3 const& normalizedOffset) const;
};

struct Opacity {
    MassOpacity absorption{};
    MassOpacity scattering{};
};

// The same grey absorption mean is used for emission and transport.
// sigma_a = rho * kappa_a; sigma_t = rho * (kappa_a + kappa_s).
Opacity evaluateOpacity(MaterialOpacity const& material, Density density, Temperature temperature);
void validateMaterialOpacity(MaterialOpacity const& material);

}    // namespace mcfld
