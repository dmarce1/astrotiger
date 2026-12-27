#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <experimental/simd>
#include <limits>

#include "options.hpp"
#include "radiation_state.hpp"
#include "util.hpp"

// Both dual-energy switches must use the same stored momentum. Converting
// through v/c can manufacture a positive residual when all heat is in tau.
inline double radiationGasKinetic(std::array<double, 4> const& gas, double rho) {
    double const momentum = std::max({std::abs(gas[0]), std::abs(gas[1]), std::abs(gas[2])});
    if (momentum == 0) {
        return 0;
    }
    if (rho >= std::numeric_limits<double>::min() &&
        RadiationState<double>::squareScale(momentum) == 1) {
        return 0.5 / rho * (sqr(gas[0]) + sqr(gas[1]) + sqr(gas[2]));
    }
    // Velocity and kinetic energy can both fit when the momentum square cannot.
    double kinetic = 0;
    for (int d = 0; d < 3; ++d) {
        kinetic += 0.5 * (gas[d] / rho) * gas[d];
    }
    return kinetic;
}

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
    // A subnormal density can have a finite specific energy and velocity
    // even when its reciprocal overflows.
    bool const divide = std::experimental::any_of(state[3] < std::numeric_limits<Scalar>::min());
    T const invRho = divide ? T(0) : T(1) / state[3];
    auto const specific = [&](T const& value) { return divide ? value / state[3] : value * invRho; };
    T const energy = state[8];
    T const scale = RadiationState<T>::squareScale(energy);
    T speed2(0), flux2(0), scaledDot(0);
    std::array<T, 3> velocity;
    for (int i = 0; i < 3; ++i) {
        velocity[i] = specific(state[i]);
        speed2 += sqr(velocity[i]);
        T const flux = scale * state[5 + i];
        flux2 += sqr(flux);
        scaledDot += velocity[i] * flux;
    }
    T const internal = thermal ? *thermal : state[4] - Scalar(0.5) * state[3] * speed2;
    // Scattering has no thermal emission. An unused T^4 can overflow even
    // for a representable gas temperature and turn zero absorption into NaN.
    T equilibrium(0);
    if (kappa != 0 && emission != 0) {
        // Weight first: T^4 can overflow or vanish at finite equilibrium.
        T const heat = max(T(0), specific(internal));
        equilibrium = Scalar(emission) * heat * heat * heat * heat;
    }

    // M1 gives P = (h - E) I + F F^T / h, including at zero flux.
    T const e = scale * energy;
    T const scaledH = (T(2) * e + sqrt(T(4) * sqr(e) - T(3) * flux2)) * Scalar(1.0 / 3.0);
    T const t = T(1) - scaledDot / max(scaledH, T(std::numeric_limits<Scalar>::min()));
    // At rest h = 4E/3 may exceed the scalar range even though h v fits.
    T const restore = T(1) / scale;
    auto const enthalpyProduct = [&](T const& x) { return (scaledH * x) * restore; };
    T const velocityDotFlux = scaledDot * restore;
    T const lorentz = T(1) + Scalar(0.5) * speed2;
    T const work = velocityDotFlux - enthalpyProduct(speed2);
    // Through second order, shift = beta.F - E beta² - beta.P.beta.
    // Keep the factorization so H = h beta is an exact zero of the drag and work.
    T const shift = (T(1) + speed2) * t * work;
    T const drag = Scalar(chi) * lorentz * t;
    T const absorption = kappa == 0 ? T(0) :
        Scalar(kappa) * (energy - equilibrium - velocityDotFlux - shift);
    T const power = lorentz * (absorption + Scalar(chi) * shift);
    Scalar const reduced = Scalar(1 / clight_rsla);
    std::array<T, 9> source;
    for (int i = 0; i < 3; ++i) {
        source[i] = drag * (state[5 + i] - enthalpyProduct(velocity[i])) + power * velocity[i];
        source[5 + i] = -reduced * source[i];
    }
    source[3] = T(0);
    source[4] = power;
    source[8] = -reduced * source[4];
    if (tauRate) {
        // Exchange conserves mass, so the thermal source is power minus v dot force.
        T const heating = (T(1) - speed2) * power - drag * work;
        T heat = internal;
        std::experimental::where(heat <= T(0), heat) = std::numeric_limits<Scalar>::min();
        using std::abs;
        T const derivative = pow(heat, Scalar(1 / gamma - 1));
        Scalar const inverse = Scalar(1 / gamma);
        *tauRate = heating * inverse * derivative;
        // Do not lose subnormal heating to 1/gamma before the power rescales it.
        auto const tiny = abs(heating) < Scalar(gamma) * std::numeric_limits<Scalar>::min();
        if (std::experimental::any_of(tiny)) {
            T small(0);
            std::experimental::where(tiny, small) = heating;
            std::experimental::where(tiny, *tauRate) = (small * derivative) * inverse;
        }
    }
    return source;
}
