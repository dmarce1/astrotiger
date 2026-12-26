#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <experimental/simd>
#include <limits>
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

private:
    // Apply the factor 1/2 before a potentially overflowing sum, otherwise
    // after it so two identical subnormal inputs retain their full value.
    static std::array<T, 2> halfScales(T const& a, T const& b) {
        using std::abs;
        using std::max;
        using std::experimental::where;
        auto const large = max(abs(a), abs(b)) > T(std::numeric_limits<Scalar>::max() / 4);
        T before(1), after(0.5);
        where(large, before) = T(0.5);
        where(large, after) = T(1);
        return {before, after};
    }

public:
    struct EigensysType {
        Eigenvalues<T, 2> speeds;

        std::array<T, 2> con2char(std::array<T, 2> const& jump) const {
            auto const [before, after] = halfScales(jump[0], jump[1]);
            T const mean = before * jump[1], difference = before * jump[0] / speed;
            return {after * (mean - difference), after * (mean + difference)};
        }
        P1State char2con(std::array<T, 2> const& waves) const {
            auto const [before, after] = halfScales(waves[0], waves[1]);
            T const difference = before * waves[1] - before * waves[0];
            return P1State({(2 * speed * after) * difference, waves[0] + waves[1]});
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
        auto const [f, hf] = halfScales(left[0], right[0]);
        auto const [e, he] = halfScales(left[1], right[1]);
        T const fl = f * left[0], fr = f * right[0];
        T const el = e * left[1], er = e * right[1];
        return P1State({he * (el + er) / Scalar(3) - (hf * speed) * (fr - fl),
            hf * (fl + fr) - (he * speed) * (er - el)});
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
    if (inside.getEnergy() == 0 && inside.getFlux(0) == 0) {
        return Moments({bath / 6, -outward * (bath / 4)});
    }
    double const f = outward * inside.getFlux(0) / inside.getEnergy();
    double const beta = 3 * f / (2 + std::sqrt(4 - 3 * f * f));
    double const b = 1 + beta;
    double const a = inside.getEnergy() * (b * b * b / (4 * (3 + beta * beta)));
    return Moments({2 * a + bath / 6, outward * ((3 - beta) * a - bath / 4)});
}

// Backward Euler with equal heat capacities and stationary material (E_eq = e).
inline void marshakExchange(Moments& state, double& material, double const dt,
    double const clight_rsla = getOptions().radiation.clightRsla) {
    stationaryExchange(state, material, kMarshakOpacities, dt / clight_rsla, clight_rsla);
}

}    // namespace problems
