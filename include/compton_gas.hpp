// Conserved material state shared by the Compton source and DG stages.
#pragma once

#include <array>
#include <span>
#include <stdexcept>

#include "physical_constants.hpp"
#include "constants.hpp"
#include "positronium_levels.hpp"
#include "srhd_state.hpp"

namespace radiation {

// CODATA 2022 mass in grams, converted once per local solve.
inline double electronMass() {
    return PhysicalConstants::electronMass<double>() * getUnits().g2code();
}

// One net electron per singly charged ion. mu counts both the background
// ions and electrons. z is the positron abundance per net electron.
inline double pairMassUnit(double mu, Constants const& c) {
    return electronMass() / (2 * mu * c.amu);
}

// Ground-state positronium in electron rest-mass units (CODATA 2022).
inline constexpr double positroniumMass = 2 - fineStructure * fineStructure / 4;
inline constexpr double excitedPsMass = 2 - fineStructure * fineStructure / 16;
inline constexpr double thirdPsMass = 2 - fineStructure * fineStructure / 36;

inline double boundMass(std::span<double const> atoms, bool relativistic = false) {
    namespace ps = angular::pairs::ps;
    if (relativistic && atoms.size() > 12) {
        throw std::invalid_argument("Invalid positronium population count");
    }
    double mass = 0;
    for (std::size_t i = 0; i < atoms.size(); ++i) {
        mass += atoms[i] * (relativistic ? 2 - ps::energyDefect(ps::channel(i, true)) :
            i < 2 ? positroniumMass : i < 6 ? excitedPsMass : thirdPsMass);
    }
    return mass;
}

struct PairMaterial {
    double mass = 0, pressure = 0, thermal = 0;
};

// Isotropized pairs have energy γ and pressure p²/(3γ) per lepton.
// Subtract P_pair/(Γ-1) from their energy to use the existing Γ-law
// inversion with the total pressure. All terms here are per proper
// background rest energy. For Γ=4/3 the effective mass is 2 b Σ z_i/γ_i.
inline PairMaterial pairMaterial(std::span<double const> bins, std::span<double const> gammas,
    double b, double gamma, bool relativistic = false) {
    PairMaterial m;
    if (bins.empty()) {
        return m;
    }
    auto const free = gammas.empty() ? 1 : gammas.size();
    if (bins.size() == free + 2 || bins.size() == free + 6 || bins.size() == free + 12) {
        // Cold comoving atoms. Radiative capture thermalizes any recoil.
        m.mass = .5 * boundMass(bins.subspan(free), relativistic);
        bins = bins.first(free);
    }
    if (free != bins.size()) {
        throw std::invalid_argument("Mismatched pair spectrum");
    }
    if (gammas.empty()) {
        return {2 * b * (m.mass + bins[0]), 0, bins[0]};
    }
    for (std::size_t i = 0; i < bins.size(); ++i) {
        double const g = gammas[i];
        double const p = (g - 1 / g) / 3;
        m.pressure += bins[i] * p;
        m.mass += bins[i] * (g - p / (gamma - 1));
    }
    m.pressure *= 2 * b;
    m.mass *= 2 * b;
    return m;
}

// rho is fixed background lab density D. E-D includes both members of each
// pair. Recover pressure with D_total instead, subtracting their rest energy.
inline SRHDState<double, 3> comptonGas(
    std::array<double, 4> const& gas, double rho, double c, double pairMass = 0) {
    SRHDState<double, 3> state;
    double const momentumUnit = rho * c;
    for (int d = 0; d < 3; ++d) {
        state[d] = gas[d] / momentumUnit;
    }
    state[3] = 1 + pairMass;
    state[4] = gas[3] / (momentumUnit * c) - pairMass;
    return state;
}

// The gas has 2(1+z) thermal particles per background ion.
inline double comptonTemperature(
    auto const& fluid, Constants const& c, double mu, double mass, double z, double pressure = 0) {
    return (mu * c.amu * sqr(c.c) / c.kB) *
        (fluid.pressure * (mass / fluid.rho) - pressure) / (1 + z);
}

}    // namespace radiation
