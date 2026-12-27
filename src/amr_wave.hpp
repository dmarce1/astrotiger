#pragma once

#include "euler_state.hpp"
#include "literature_gravity.hpp"

namespace problems {

inline auto waveGas(self_gravity::Vec x, double length, bool slab, bool unstable) {
    for (double &coordinate : x) {
        coordinate = length * (coordinate - 0.5);
    }
    auto const w = self_gravity::periodicGas(x, 0., slab, unstable);
    using Gas = EulerStateHLLC<double, 3>;
    double const heat = w.pressure * Gas::kInverseGammaMinusOne;
    return Gas({w.rho * w.velocity[0], w.rho * w.velocity[1], w.rho * w.velocity[2],
        w.rho, heat + 0.5 * w.rho * self_gravity::norm2(w.velocity), Gas::entropyTracer(heat)});
}

}    // namespace problems
