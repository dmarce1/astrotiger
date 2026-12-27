#pragma once

#include <cmath>
#include <cstddef>
#include <numbers>

#include "amr_layout.hpp"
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

// Integrate each Fourier component on the actual leaf volume. Both
// serial and distributed diagnostics add these values in patch order.
inline double waveError(auto const &mesh, std::size_t p, double time, bool slab, bool unstable) {
    using std::numbers::pi;
    auto const &[level, box] = mesh.region(p);
    int const n = mesh.baseWidth() * amr::refinementPower(level);
    auto const &rho = mesh.state(p).getDensity()[0];
    auto const average = [n](int harmonic) {
        double const u = pi * harmonic / n;
        double const b = std::sin(2 * u) / (2 * u);
        return std::sin(u) / u * b * b;
    };
    double const a = average(1), b = average(2);
    double const amplitude = unstable ? 1.e-6 * std::exp(2 * pi * std::sqrt(1.25) * time) :
                                        1.e-6;
    double error = 0;
    forEach(box, [&](auto x) {
        double const phase = 2 * pi * ((x[0] + 2 * x[1] + 2 * x[2] + 2.5) / n - 2.5);
        double const exact = slab ?
            1 + 0.3 * a * std::cos(phase - 2 * time / 3) +
                0.03 * b * std::cos(2 * phase - 4 * time / 3) :
            1 + amplitude * a *
                std::sin(phase + (unstable ? 0 : 2 * pi * std::sqrt(0.75) * time));
        error += std::abs(rho[box.flatten(x)] - exact);
    });
    return error / (double(n) * n * n);
}

}    // namespace problems
