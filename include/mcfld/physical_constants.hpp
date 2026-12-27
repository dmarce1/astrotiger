#pragma once

#include "mcfld/units.hpp"

namespace mcfld::physical_constants {

// CODATA 2022 constants expressed in cm, g, s, erg, and K.
// https://physics.nist.gov/cuu/pdf/wall_2022.pdf
inline constexpr Velocity lightSpeed = make<Velocity>(2.99792458e+10);    // Exact.
inline constexpr Action planck = make<Action>(6.62607015e-27);            // Exact.
inline constexpr Entropy boltzmann = make<Entropy>(1.380649e-16);         // Exact.
inline constexpr Mass atomicMass = make<Mass>(1.66053906892e-24);
// Derived from exact defining constants; finite precision is rounding only.
inline StefanBoltzmannConstant const stefanBoltzmann =
    (2.0 * std::pow(std::numbers::pi, 5) / 15.0) * pow<4>(boltzmann) /
    (pow<3>(planck) * pow<2>(lightSpeed));
inline RadiationConstant const radiation = 4.0 * stefanBoltzmann / lightSpeed;

}    // namespace mcfld::physical_constants
