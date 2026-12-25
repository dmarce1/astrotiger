#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <numbers>

#include "opacities.hpp"
#include "radiation.hpp"
#include "radiation_state.hpp"

namespace problems {

// One-dimensional P1 closure. The two characteristics move at ±1/sqrt(3).
template <typename T, int dimensions>
struct P1State : RadiationState<T, dimensions> {
    static_assert(dimensions == 1);
    static constexpr bool kM1 = false;
    using RadiationState<T, dimensions>::RadiationState;
    using Scalar = typename ElementType<T>::type;
    static constexpr Scalar speed = Scalar(1) / std::numbers::sqrt3_v<Scalar>;

    struct EigensysType {
        Eigenvalues<T, 2> speeds;

        std::array<T, 2> con2char(std::array<T, 2> const& jump) const {
            T const difference = jump[0] / speed;
            return {Scalar(0.5) * (jump[1] - difference), Scalar(0.5) * (jump[1] + difference)};
        }
        P1State char2con(std::array<T, 2> const& waves) const {
            return P1State({speed * (waves[1] - waves[0]), waves[0] + waves[1]});
        }
    };

    EigensysType eigenSystem(int dim) const {
        return {eigenvalues(dim)};
    }

    Eigenvalues<T, 2> eigenvalues(int) const {
        return {T(-speed), T(0), T(speed)};
    }
    P1State flux(int) const {
        return P1State({this->getEnergy() / Scalar(3), this->getFlux(0)});
    }
    friend P1State solveRiemannProblem(P1State const& left, P1State const& right, int) {
        T const pressure = (left[1] + right[1]) / Scalar(3) - speed * (right[0] - left[0]);
        T const flux = left[0] + right[0] - speed * (right[1] - left[1]);
        return P1State({Scalar(0.5) * pressure, Scalar(0.5) * flux});
    }
    friend P1State solveRiemannProblem(
        P1State const& left, P1State const& right, int dim, T const&) {
        return solveRiemannProblem(left, right, dim);
    }
};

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
inline void marshakExchange(Moments& state, double& material, double const dt,
    double const clight_rsla = getOptions().radiation.clightRsla) {
    stationaryExchange(state, material, kMarshakOpacities, dt / clight_rsla, clight_rsla);
}

}    // namespace problems
