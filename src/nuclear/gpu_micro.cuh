// Device-only VODE backend for the selected Microphysics network.
#pragma once

#include <cmath>

#include <cuda_runtime.h>
// Both compiler passes need the same declarations for CUDA to register
// the generated isotope arrays and rate constants with the host runtime.
#include <actual_network.H>
#include <burner.H>

#include "cuda_common.cuh"
#include "gpu_micro_eos.cuh"
#include "nuclear_config.hpp"

namespace nuclear::gpu {

struct Extra {};
struct Work {};

inline Extra upload(helmholtz::TableView const& table) {
    astro_cuda::check(cudaMemcpyToSymbol(microTable, &table, sizeof(table)),
        "Microphysics EOS view upload");
    astro_cuda::recordTransfer(cudaMemcpyHostToDevice, sizeof(table));
    return {};
}

inline void release(Extra&) noexcept {}

__device__ int integrate(helmholtz::TableView const&, Extra const&, Work&,
    double rho, double temperature, double dt, double* x, double& heat) {
    static_assert(count == NumSpec && integrator_rp::subtract_internal_energy);
#ifdef NEW_NETWORK_IMPLEMENTATION
    // aprox13 uses analytical rates. Its optional rate tables are never read.
    static_assert(!network_rp::use_tables);
#endif
    microError() = 0;
    burn_t state{};
    state.rho = rho;
    state.T = temperature;
    for (int i = 0; i < NumSpec; ++i)
        state.xn[i] = x[i];
    burner(state, dt);
    if (microError())
        return microError();
    if (!state.success || !std::isfinite(state.e))
        return 2;
    for (int i = 0; i < NumSpec; ++i)
        x[i] = state.xn[i];
    heat = state.e;
    return 0;
}

}    // namespace nuclear::gpu
