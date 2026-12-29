// Linearize at the central cell mean and use that frame for the entire stencil.
// Kuzmin, JCP 257 (2014), author manuscript Eqs. (71)-(72).
#pragma once

#include <array>

// Both Newtonian states store momentum, density and energy in that order.
// The thermal component is d(E - K) even if tau supplies the pressure.
// Pass any extra field (the dual-energy tracer) through unchanged.
template <typename State, typename T, int D>
struct NewtonianPrimitiveJumps {
    std::array<T, D> velocity;
    T kinetic;

    explicit NewtonianPrimitiveJumps(State const &mean)
      : kinetic(0) {
        T const inverse = T(1) / mean[D];
        for (int d = 0; d < D; ++d) {
            velocity[d] = mean[d] * inverse;
            kinetic += T(0.5f) * (velocity[d] * velocity[d]);
        }
    }

    State decompose(State jump) const {
        jump[D + 1] -= kinetic * jump[D];
        for (int d = 0; d < D; ++d) {
            jump[d] -= velocity[d] * jump[D];    // rho * dv
            jump[D + 1] -= velocity[d] * jump[d];
        }
        return jump;
    }

    State recompose(State jump) const {
        jump[D + 1] += kinetic * jump[D];
        for (int d = 0; d < D; ++d) {
            jump[D + 1] += velocity[d] * jump[d];
            jump[d] += velocity[d] * jump[D];
        }
        return jump;
    }
};
