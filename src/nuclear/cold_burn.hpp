// Only include in the aprox13 provider, after the Microphysics configuration.
#pragma once

#include <cmath>

#include <actual_network.H>
#include <burner.H>

namespace nuclear::detail {

// Validated hydro point, cgs, native mass fractions. A zero limit requests
// the full solve. Keep both the rate calculation and the decision identical
// on host and device. There is deliberately no persistent "cold" state.
static AMREX_GPU_HOST_DEVICE inline bool skipColdBurn(double rho, double temperature, double seconds,
    double energy, double abar, double zbar, double const *x, double limit) {
    static_assert(NumSpec == 13 && Species::He4 == 1 && Species::C12 == 2 && Species::O16 == 3);
    static_assert(!network_rp::use_tables);
    // The upper temperature is the end of aprox13's low-T triple-alpha
    // fit. Restrict the estimate to the Double_Det fuel and density range.
    if (!(limit >= 1.e-10 && temperature >= 5.e4 && temperature <= 8.e7 &&
            rho >= 1.e-6 && rho <= 5.e7 && seconds > 0 && seconds <= 1.))
        return false;
    double ash = 0;
    for (int i = 3; i < NumSpec; ++i)
        ash += x[i];
    if (!(ash <= 1.e-24)) // allow the integrator's 1e-30 floor
        return false;

    burn_t state{};
    state.rho = rho;
    state.T = temperature;
    state.abar = abar;
    state.zbar = zbar;
    state.y_e = zbar / abar;
    for (int i = 0; i < NumSpec; ++i)
        state.xn[i] = x[i];
    YdotNetArray1D rate;
    RHS::rhs(state, rate); // same Coulomb screening and neutrino losses as VODE

    // RHS returns molar derivatives. Bound the absolute nuclear contribution
    // with the rest energy per gram, even if cooling cancels the net source.
    double movement = 0;
    for (int i = 0; i < NumSpec; ++i)
        movement += aion[i] * std::abs(rate(i + 1));
    double const power = std::abs(rate(net_ienuc)) + 2.e21 * movement;
    // Cap the energy scale well below the ideal ion heat content so a
    // degenerate electron background cannot hide appreciable heating.
    // A minimum horizon also constrains the error across many tiny steps.
    double const scale = amrex::min(energy, 1.e6 * temperature);
    double const horizon = amrex::max(seconds, .01);
    return horizon * power <= 1.e-15 * scale;
}

}    // namespace nuclear::detail
