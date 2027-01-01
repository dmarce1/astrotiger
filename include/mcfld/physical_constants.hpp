#pragma once

#include <physical_constants.hpp>
#include "mcfld/units.hpp"

namespace mcfld::physical_constants {

inline constexpr Velocity lightSpeed =
    make<Velocity>(::PhysicalConstants::speedOfLight<double>());
inline constexpr Action planck =
    make<Action>(::PhysicalConstants::planck<double>());
inline constexpr Entropy boltzmann =
    make<Entropy>(::PhysicalConstants::boltzmann<double>());
inline constexpr Mass atomicMass =
    make<Mass>(::PhysicalConstants::atomicMass<double>());
inline constexpr StefanBoltzmannConstant stefanBoltzmann =
    make<StefanBoltzmannConstant>(::PhysicalConstants::stefanBoltzmann<double>());
inline constexpr RadiationConstant radiation =
    make<RadiationConstant>(::PhysicalConstants::radiationConstant<double>());

}    // namespace mcfld::physical_constants
