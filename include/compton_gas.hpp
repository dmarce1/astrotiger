// Conserved material state shared by the Compton source and DG stages.
#pragma once

#include <array>

#include "constants.hpp"
#include "srhd_state.hpp"

namespace radiation {

// CODATA 2022 mass in grams, converted once per local solve.
inline double electronMass() {
    return 9.1093837139e-28 * getUnits().g2code();
}

// One net electron per singly charged ion. mu counts both the background
// ions and electrons. z is the positron abundance per net electron.
inline double pairMassUnit(double mu, Constants const& c) {
    return electronMass() / (2 * mu * c.amu);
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
    auto const& fluid, Constants const& c, double mu, double mass, double z) {
    return (mu * c.amu * sqr(c.c) / c.kB) * (fluid.pressure / fluid.rho) * (mass / (1 + z));
}

}    // namespace radiation
