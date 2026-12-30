#pragma once

#include <array>
#include <cmath>

#include "constants.hpp"
#ifndef FPE_BEFORE
#include "gray_exchange_step.hpp"
#endif
#include "m2_transport.hpp"
#include "radiation.hpp"

// Fixed slab medium, positive varying heat. Elastic scattering attenuates
// the moments without a thermal emission term.
inline double grayBench(int n) {
    double const c = getCodeConstants().c;
    double const dt = .01 / c;
    constexpr double gamma = 5. / 3.;
    Opacities const opacity{0., 1., 1.};
#ifndef FPE_BEFORE
    radiation::detail::M1Step const step(1., 1., opacity, gamma, dt, 1.);
#endif
    double sum = 0;
    for (int i = 0; i < n; ++i) {
        double const energy = .005 * (1 + (i % 31) / 64.) * c * c;
        std::array<double, 4> u{.1 * energy, 0, 0, energy};
        std::array<double, 4> gas{0, 0, 0, 2 * energy};
#ifdef FPE_BEFORE
        solveImplicitRadiation(u, gas, 1., 1., opacity, gamma, dt, nullptr, 1.);
#else
        step.solve(u, gas, nullptr);
#endif
        sum += u[0] + gas[0] * c * 2 + u[3] + gas[3] * .25;
    }
    return sum;
}
