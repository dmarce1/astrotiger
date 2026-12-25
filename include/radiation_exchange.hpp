#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <experimental/simd>
#include <limits>

#include "options.hpp"
#include "radiation_state.hpp"
#include "util.hpp"

template <typename T>
T radiationThermalEnergy(T const& energy, T const& kinetic, T const* tau, double const gamma) {
    using Scalar = typename ElementType<T>::type;
    using std::max;
    using std::pow;
    using std::experimental::where;
    T internal = energy - kinetic;
    if (tau) {
        // Even with the switch disabled, a zero residual cannot supply heat.
        auto const cold = internal <= T(0) ||
            internal < Scalar(getOptions().hydro.dualEnergy.updateSwitch) * energy;
        if (std::experimental::any_of(cold)) {
            T tracer(1);
            where(cold, tracer) = max(T(0), *tau);
            where(cold, internal) = pow(tracer, Scalar(gamma));
        }
    }
    return internal;
}

inline double radiationUpdatedTau(
    double energy, double kinetic, double thermal, double gamma) {
    double const residual = energy - kinetic;
    if (residual > 0 && residual >= getOptions().hydro.dualEnergy.pressureSwitch * energy) {
        thermal = residual;
    }
    return std::pow(thermal, 1 / gamma);
}

// Instantaneous mixed-frame M1 source in units with c = 1.
// Both arrays hold gas momentum, density, total gas energy, radiation flux and energy.
// Equilibrium radiation energy is emission * (gas internal energy / density)^4.
// An implicit stage can supply its solved thermal energy independently of Eg.
template <typename T>
std::array<T, 9> radiationExchange(std::array<T, 9> const& state, double const kappa,
    double const chi, double const emission, T const* thermal = nullptr, T* tauRate = nullptr,
    double const gamma = 5.0 / 3, double const clight_rsla = getOptions().radiation.clightRsla) {
    using Scalar = typename ElementType<T>::type;
    using std::max;
    using std::pow;
    using std::sqrt;
    T const invRho = T(1) / state[3];
    T const energy = state[8];
    T const scale = RadiationState<T>::squareScale(energy);
    T speed2(0), flux2(0), velocityDotFlux(0);
    std::array<T, 3> velocity;
    for (int i = 0; i < 3; ++i) {
        velocity[i] = state[i] * invRho;
        speed2 += sqr(velocity[i]);
        flux2 += sqr(scale * state[5 + i]);
        velocityDotFlux += velocity[i] * state[5 + i];
    }
    T const internal = thermal ? *thermal : state[4] - Scalar(0.5) * state[3] * speed2;
    T const temperature = max(T(0), internal * invRho);
    T const equilibrium = Scalar(emission) * sqr(sqr(temperature));

    // M1 gives P = (h - E) I + F F^T / h, including at zero flux.
    T const e = scale * energy;
    T const h = (T(2) * e + sqrt(T(4) * sqr(e) - T(3) * flux2)) * Scalar(1.0 / 3.0) / scale;
    T const t = T(1) - velocityDotFlux / max(h, T(std::numeric_limits<Scalar>::min()));
    T const lorentz = T(1) + Scalar(0.5) * speed2;
    T const work = velocityDotFlux - h * speed2;
    // Through second order, shift = beta.F - E beta² - beta.P.beta.
    // Keep the factorization so H = h beta is an exact zero of the drag and work.
    T const shift = (T(1) + speed2) * t * work;
    T const drag = Scalar(chi) * lorentz * t;
    T const power = lorentz
        * (Scalar(kappa) * (energy - equilibrium - velocityDotFlux - shift) + Scalar(chi) * shift);
    Scalar const reduced = Scalar(1 / clight_rsla);
    std::array<T, 9> source;
    for (int i = 0; i < 3; ++i) {
        source[i] = drag * (state[5 + i] - h * velocity[i]) + power * velocity[i];
        source[5 + i] = -reduced * source[i];
    }
    source[3] = T(0);
    source[4] = power;
    source[8] = -reduced * source[4];
    if (tauRate) {
        // Exchange conserves mass, so the thermal source is power minus v dot force.
        T const heating = (T(1) - speed2) * power - drag * work;
        *tauRate = heating * Scalar(1 / gamma) *
            pow(max(internal, T(std::numeric_limits<Scalar>::min())), Scalar(1 / gamma - 1));
    }
    return source;
}
