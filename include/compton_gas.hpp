// Conserved material state shared by the Compton source and DG stages.
#pragma once

#include <array>

#include "srhd_state.hpp"

namespace radiation {

// rho is the fixed lab mass density D. In units of D and c, the evolved
// gas variables are the spatial momentum S and the energy E minus D.
inline SRHDState<double, 3> comptonGas(std::array<double, 4> const& gas, double rho, double c) {
    SRHDState<double, 3> state;
    double const momentumUnit = rho * c;
    for (int d = 0; d < 3; ++d) {
        state[d] = gas[d] / momentumUnit;
    }
    state[3] = 1;
    state[4] = gas[3] / (momentumUnit * c);
    return state;
}

}    // namespace radiation
