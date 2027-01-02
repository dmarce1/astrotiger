// Shared CPU and CUDA net90 integration.
#pragma once

#include <cmath>

#include <helmholtz/device.hpp>

#include "gpu90_step.cuh"

namespace nuclear::gpu90 {

enum class BurnStatus {
    success,
    initialOutOfRange,
    exhausted,
    eosFailure,
    trialOutOfRange
};

Data const& hostData();

HELMHOLTZ_HD inline helmholtz::Composition composition(Data const& d, double const* x) {
    double ions = 0., electrons = 0.;
    for (int i = 2; i < iso; ++i) {
        double const abundance = x[i - 2] / d.a[i];
        ions += abundance;
        electrons += abundance * d.z[i];
    }
    return {1. / ions, electrons / ions};
}

// The caller publishes composition and heat only after a successful burn.
HELMHOLTZ_HD inline BurnStatus integrate(helmholtz::TableView const& table, Data const& d,
    Scratch& work, double rho, double temperature, double dt, double* x, double& heat) {
    auto mix = composition(d, x);
    if (!inTable(temperature, rho * (mix.zbar / mix.abar)))
        return BurnStatus::initialOutOfRange;
    heat = 0.;
    double elapsed = 0.;
    double step = dt < 2.e-3 ? dt : 2.e-3;
    for (int attempt = 0; elapsed < dt; ++attempt) {
        if (attempt >= 150000 || elapsed + step <= elapsed || step < 1.e-30)
            return BurnStatus::exhausted;
        helmholtz::Result gas;
        if (helmholtz::evaluate(table, {temperature, rho, mix.abar, mix.zbar}, gas)
            != helmholtz::Status::success)
            return BurnStatus::eosFailure;
        double const dedYe = mix.abar * gas.gas.energy.d_zbar;
        double guess, delta;
        if (!gpu90::step(d, work, rho, temperature, step, gas.response.cv, dedYe, x, guess, delta)
            || !(std::abs(guess - temperature) <= 0.01 * temperature && std::isfinite(delta))) {
            step *= 0.5;
            continue;
        }

        auto const after = composition(d, work.trial);
        double next;
        auto const status = helmholtz::temperature(table, rho, gas.total.energy.value + delta,
            after, helmholtz::Variable::energy, helmholtz::Component::total, next, {}, guess);
        if (status == helmholtz::Status::out_of_range
            || (status == helmholtz::Status::success && std::abs(next - temperature) > 0.01 * temperature)) {
            step *= 0.5;
            continue;
        }
        if (status != helmholtz::Status::success)
            return BurnStatus::eosFailure;
        if (!inTable(next, rho * (after.zbar / after.abar)))
            return BurnStatus::trialOutOfRange;

        mix = after;
        for (int i = 0; i < iso - 2; ++i)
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
    return BurnStatus::success;
}

}    // namespace nuclear::gpu90
