#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <numbers>
#include <stdexcept>
#include <valarray>

#include "opacities.hpp"
#include "radiation_state.hpp"

namespace problems {

// One-dimensional P1 closure. The two characteristics move at ±1/sqrt(3).
template <typename T, int dimensions>
struct P1State : RadiationState<T, dimensions> {
    static_assert(dimensions == 1);
    using RadiationState<T, dimensions>::RadiationState;
    static constexpr double speed = 1 / std::numbers::sqrt3;

    Eigenvalues<T, 2> eigenvalues(int) const {
        return {T(-speed), T(0), T(speed)};
    }
    P1State flux(int) const {
        return P1State({this->getEnergy() / 3.0, this->getFlux(0)});
    }
    friend P1State solveRiemannProblem(P1State const& left, P1State const& right, int, T const&) {
        T const pressure = (left[1] + right[1]) / 3.0 - speed * (right[0] - left[0]);
        T const flux = left[0] + right[0] - speed * (right[1] - left[1]);
        return P1State({0.5 * pressure, 0.5 * flux});
    }
};

// In a slab, realizability reduces to E ± F >= 0. Minimize both quadratic
// Legendre expansions over the whole cell, then shrink only higher modes.
inline void limitPulse(RadiationState<std::array<std::valarray<double>, 3>, 1>& u) {
    for (size_t i = 0; i < u[1][0].size(); ++i) {
        double theta = 1;
        for (double sign : {-1.0, 1.0}) {
            double const mean = u[1][0][i] + sign * u[0][0][i];
            double const a = std::abs(u[1][1][i] + sign * u[0][1][i]);
            double const b = u[1][2][i] + sign * u[0][2][i];
            if (!(mean > 0)) {
                throw std::runtime_error("Unrealizable M1 pulse cell average");
            }
            double const minimum = a < 3 * b ? -0.5 * (b + a * (a / (3 * b))) : b - a;
            if (minimum <= -mean) {
                theta = std::min(theta,
                    (1 - std::sqrt(std::numeric_limits<double>::epsilon())) * mean / -minimum);
            }
        }
        if (theta < 1) {
            for (auto& field : u) {
                field[1][i] *= theta;
                field[2][i] *= theta;
            }
        }
    }
}

using Moments = RadiationState<double, 1>;

inline Moments radiationFront(double x, double hot) {
    return x > 0.25 && x < 0.75 ? Moments({0.9 * hot, hot}) : Moments({0, hot / 1000});
}

// Integrate the outgoing M1 intensity proportional to (1 - beta mu)^-4 over
// mu > 0 and add an isotropic incoming hemisphere. Flux order is {Pxx, Fx}.
inline Moments marshakFlux(Moments const& inside, int outward, double bath) {
    double const f = outward * inside.getFlux(0) / inside.getEnergy();
    double const beta = 3 * f / (2 + std::sqrt(4 - 3 * f * f));
    double const b = 1 + beta;
    double const a = inside.getEnergy() * b * b * b / (4 * (3 + beta * beta));
    return Moments({2 * a + bath / 6, outward * ((3 - beta) * a - bath / 4)});
}

// Backward Euler with equal heat capacities and stationary material (E_eq = e).
inline void marshakExchange(Moments& state, double& material, double dt) {
    double const z = dt * kMarshakOpacities.kappa;
    double const transfer = z / (1 + 2 * z) * (state[1] - material);
    material += transfer;
    state[1] -= transfer;
    state[0] /= 1 + dt * kMarshakOpacities.chi;
}

}    // namespace problems
