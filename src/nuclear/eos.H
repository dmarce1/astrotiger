// Microphysics Strang integrators need only the (rho,T) and (rho,e)
// entries. Use the same embedded Timmes table as the rest of AstroTiger.
#pragma once

#include <stdexcept>

#include <eos_composition.H>
#include <eos_type.H>

#include "backend.hpp"

namespace EOSData {
inline constexpr double mintemp = helmholtz::minimum_temperature;
inline constexpr double mindens = helmholtz::minimum_electron_density;
}    // namespace EOSData

template <class State>
void eos(eos_input_t input, State& state) {
    composition(state);
    auto const& table = nuclear::detail::eos();
    if (input == eos_input_re) {
        state.T =
            table.temperature_from_energy(state.rho, state.e, {state.abar, state.zbar}, state.T);
    } else if (input != eos_input_rt) {
        throw std::logic_error("Unsupported nuclear EOS input");
    }
    auto const gas = table.evaluate({state.T, state.rho, state.abar, state.zbar});
    auto const& energy = gas.total.energy;
    if (input == eos_input_rt) {
        state.e = energy.value;
    }
    state.cv = gas.response.cv;
    state.eta = gas.electron_chemical_potential.value;
    state.dedT = energy.d_temperature;
    state.dedr = energy.d_density;
    if constexpr (has_dedA<State> && has_dedZ<State>) {
        state.dedA = energy.d_abar;
        state.dedZ = energy.d_zbar;
    }
}
