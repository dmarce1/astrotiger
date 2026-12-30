#pragma once

#include <array>

#include "constants.hpp"
#ifndef FPE_BEFORE
#include "gray_exchange_step.hpp"
#endif
#include "m2_transport.hpp"

// M2 instantaneous source at the zero diagonal of an IMEX stage.
inline double momentBench(int n) {
    constexpr double gamma = 5. / 3.;
    Opacities const opacity{0., 1., 1.};
    double const c = getCodeConstants().c;
#ifndef FPE_BEFORE
    radiation::detail::MomentStep const step(1., 1., opacity, gamma, 0., 1.);
#endif
    double sum = 0;
    for (int i = 0; i < n; ++i) {
        double const energy = .005 * (1 + (i % 31) / 64.) * c * c;
        radiation::M2 const u{energy, .05 * energy, 0, 0, energy / 3, 0, 0, energy / 3, 0};
        std::array<double, 4> const gas{0, 0, 0, 2 * energy};
#ifdef FPE_BEFORE
        auto const rate = radiation::m2StageRate(u, gas, 1., 1., opacity, gamma, 0., 1., true);
#else
        auto const rate = step.rate(u, gas, true);
#endif
        sum += rate[0] + rate[1] + rate[4];
    }
    return sum;
}
