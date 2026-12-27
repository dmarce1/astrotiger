// Microphysics Strang integrators need only the (rho,T) and (rho,e)
// entries. Use the same embedded Timmes table as the rest of AstroTiger.
#pragma once

#include <stdexcept>

#include <eos_composition.H>
#include <eos_type.H>

#ifdef __CUDA_ARCH__
#include "gpu_micro_eos.cuh"
#else
#include "backend.hpp"
#endif

namespace EOSData {
inline constexpr double mintemp = helmholtz::minimum_temperature;
inline constexpr double mindens = helmholtz::minimum_electron_density;
}    // namespace EOSData

template <class State>
AMREX_GPU_HOST_DEVICE void eos(eos_input_t input, State& state) {
    composition(state);
    helmholtz::Composition const mix{state.abar, state.zbar};
#ifdef __CUDA_ARCH__
    auto const& table = nuclear::gpu::microTable;
    auto& error = nuclear::gpu::microError();
    auto status = helmholtz::Status::success;
    if (input == eos_input_re) {
        status = helmholtz::temperature(table, state.rho, state.e, mix,
            helmholtz::Variable::energy, helmholtz::Component::total, state.T, {}, state.T);
    } else if (input != eos_input_rt) {
        status = helmholtz::Status::invalid_input;
    }
    helmholtz::Result gas;
    if (status == helmholtz::Status::success)
        status = helmholtz::evaluate(table, {state.T, state.rho, state.abar, state.zbar}, gas);
    if (status != helmholtz::Status::success) {
        if (!error)
            error = input == eos_input_rt ? 1 : 2;
        // The upstream RHS and Jacobian check this bound before using the
        // temperature. The caller will discard this failed integration.
        state.T = EOSData::mintemp;
        return;
    }
#else
    auto const& table = nuclear::detail::eos();
    if (input == eos_input_re) {
        state.T = table.temperature_from_energy(state.rho, state.e, mix, state.T);
    } else if (input != eos_input_rt) {
        throw std::logic_error("Unsupported nuclear EOS input");
    }
    helmholtz::Input const point{state.T, state.rho, state.abar, state.zbar};
    auto const gas = table.evaluate(point);
#endif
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
