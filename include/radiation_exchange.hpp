#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>

#include "util.hpp"

// Instantaneous mixed-frame M1 source in units with c = 1.
// Both arrays hold gas momentum, density, total gas energy, radiation flux and energy.
// Equilibrium radiation energy is emission * (gas internal energy / density)^4.
template <typename T>
std::array<T, 9> radiationExchange(std::array<T, 9> const& state, double const kappa,
    double const chi, double const emission) {
    using Scalar = typename ElementType<T>::type;
    using std::max;
    using std::sqrt;
    T const invRho = T(1) / state[3];
    T const energy = state[8];
    T speed2(0), flux2(0), velocityDotFlux(0);
    std::array<T, 3> velocity;
    for (int i = 0; i < 3; ++i) {
        velocity[i] = state[i] * invRho;
        speed2 += sqr(velocity[i]);
        flux2 += sqr(state[5 + i]);
        velocityDotFlux += velocity[i] * state[5 + i];
    }
    T const temperature = max(T(0), state[4] * invRho - Scalar(0.5) * speed2);
    T const equilibrium = Scalar(emission) * sqr(sqr(temperature));

    // M1 gives P = (h - E) I + F F^T / h, including at zero flux.
    T const h = (T(2) * energy + sqrt(T(4) * sqr(energy) - T(3) * flux2)) * Scalar(1.0 / 3.0);
    T const t = T(1) - velocityDotFlux / max(h, T(std::numeric_limits<Scalar>::min()));
    T const gamma = T(1) + Scalar(0.5) * speed2;
    T const shift = (T(1) + speed2) * t * (velocityDotFlux - h * speed2);
    T const drag = Scalar(chi) * gamma * t;
    T const power = gamma
        * (Scalar(kappa) * (energy - equilibrium - velocityDotFlux - shift) + Scalar(chi) * shift);
    std::array<T, 9> source;
    for (int i = 0; i < 3; ++i) {
        source[i] = drag * (state[5 + i] - h * velocity[i]) + power * velocity[i];
        source[5 + i] = -source[i];
    }
    source[3] = T(0);
    source[4] = power;
    source[8] = -source[4];
    return source;
}
