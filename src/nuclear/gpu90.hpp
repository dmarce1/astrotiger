// Private net90 provider. Host compilation of this header exercises exactly
// the same algebra as CUDA without displacing the Fortran CPU reference.
#pragma once

#include <cmath>

#ifdef __CUDACC__
#include <cuda_runtime.h>
#endif
#include <helmholtz/device.hpp>

#ifdef __CUDACC__
#include "cuda_common.hpp"
#endif
#include "gpu90_step.hpp"

namespace nuclear::gpu {

using Work = gpu90::Scratch;
struct Extra {
    gpu90::Data const* data;
};

inline Extra upload(helmholtz::TableView const&) {
    static gpu90::Data const source =
#include "gpu90_tables.inc"
        ;
#ifdef __CUDACC__
    gpu90::Data* device = nullptr;
    astro_cuda::check(cudaMalloc(&device, sizeof(source)), "net90 rate table allocation");
    auto const status = cudaMemcpy(device, &source, sizeof(source), cudaMemcpyHostToDevice);
    if (status != cudaSuccess) {
        cudaFree(device);
        astro_cuda::check(status, "net90 rate table upload");
    }
    astro_cuda::recordTransfer(cudaMemcpyHostToDevice, sizeof(source));
    return {device};
#else
    return {&source};
#endif
}

inline void release(Extra& extra) noexcept {
#ifdef __CUDACC__
    cudaFree(const_cast<gpu90::Data*>(extra.data));
#endif
    extra.data = nullptr;
}

HELMHOLTZ_HD inline helmholtz::Composition net90Composition(gpu90::Data const& d, double const* x) {
    double ions = 0., electrons = 0.;
    for (int i = 2; i < gpu90::iso; ++i) {
        double const abundance = x[i - 2] / d.a[i];
        ions += abundance;
        electrons += abundance * d.z[i];
    }
    return {1. / ions, electrons / ions};
}

// Same 2 ms step ceiling, 1% thermal limit, and 25% step growth as net90.cpp.
// The caller commits the lane's composition and heat only on a successful burn.
HELMHOLTZ_HD inline int integrate(helmholtz::TableView const& table, Extra const& extra,
    Work& work, double rho, double temperature, double dt, double* x, double& heat) {
    auto const& d = *extra.data;
    auto mix = net90Composition(d, x);
    if (!gpu90::inTable(temperature, rho * (mix.zbar / mix.abar)))
        return 1;
    heat = 0.;
    double elapsed = 0.;
    double step = dt < 2.e-3 ? dt : 2.e-3;
    for (int attempt = 0; elapsed < dt; ++attempt) {
        if (attempt >= 150000 || elapsed + step <= elapsed || step < 1.e-30)
            return 2;
        helmholtz::Result gas;
        if (helmholtz::evaluate(table, {temperature, rho, mix.abar, mix.zbar}, gas)
            != helmholtz::Status::success)
            return 2;
        double const dedYe = mix.abar * gas.gas.energy.d_zbar;
        double guess, delta;
        if (!gpu90::step(d, work, rho, temperature, step, gas.response.cv, dedYe, x, guess, delta)
            || !(std::abs(guess - temperature) <= 0.01 * temperature && std::isfinite(delta))) {
            step *= 0.5;
            continue;
        }

        auto const after = net90Composition(d, work.trial);
        double next;
        auto const status = helmholtz::temperature(table, rho, gas.total.energy.value + delta,
            after, helmholtz::Variable::energy, helmholtz::Component::total, next, {}, guess);
        if (status == helmholtz::Status::out_of_range
            || (status == helmholtz::Status::success && std::abs(next - temperature) > 0.01 * temperature)) {
            step *= 0.5;
            continue;
        }
        if (status != helmholtz::Status::success)
            return 2;
        if (!gpu90::inTable(next, rho * (after.zbar / after.abar)))
            return 2;    // A shorter hydro step may stay inside the table.

        mix = after;
        for (int i = 0; i < gpu90::iso - 2; ++i)
            x[i] = work.trial[i];
        heat += delta;
        temperature = next;
        elapsed += step;
        step *= 1.25;
        if (step > dt - elapsed)
            step = dt - elapsed;
        if (step > 2.e-3)
            step = 2.e-3;
    }
    return 0;
}

}    // namespace nuclear::gpu
