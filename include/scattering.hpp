#pragma once

#include <array>
#include <cmath>
#include <numbers>
#include <valarray>

#include "dg/dg_layout.hpp"
#include "imex_runge_kutta.hpp"
#include "options.hpp"
#include "radiation_state.hpp"

namespace problems {

// The same IMEX stages as in the coupled MMS. With stationary scatterers,
// S_E = 0 and S_F = -chi F, so each modal implicit solve is a division.
template <int order, int dimensions>
struct Scattering {
    using RK = ImexTransport<order>;
    using Row = std::array<std::valarray<double>, kModeSize<dimensions, order>>;
    std::array<std::array<Row, dimensions>, RK::stageCount() - 1> source;

    void advance(auto &grid, double const dt, double const chi, double const faceDepth,
        double const clight_rsla = getOptions().radiation.clightRsla) {
        double const reducedDt = dt / clight_rsla;
        double elapsed = 0;
        while (elapsed < reducedDt) {
            grid.beginStep();
            elapsed += grid.advanceRadiation(elapsed, reducedDt - elapsed,
                [&](double step) { update(grid, step, chi, faceDepth); });
        }
    }

private:
    void update(auto &grid, double const dt, double const chi, double const faceDepth) {
        double const z = chi * dt;
        if constexpr (order == 1) {
            grid.stageDerivative(dt, 0, faceDepth);
            // The split flux is physical only after diagonal damping.
            grid.template endStep<false>([&](auto &u) {
                double const scale = 1 / (1 + z);
                for (int d = 0; d < dimensions; ++d) {
                    u[d][0] *= scale;
                }
            });
            return;
        }
        for (int s = 0; s < RK::stageCount(); ++s) {
            auto& u = grid.prepareStage(s);
            double const scale = 1 / (1 + z * RK::implicitA(s, s));
            for (int d = 0; d < dimensions; ++d) {
                for (int m = 0; m < kModeSize<dimensions, order>; ++m) {
                    auto& flux = u[d][m];
                    for (int j = 0; j < s; ++j) {
                        flux += (RK::implicitA(s, j) - RK::a(s, j)) * source[j][d][m];
                    }
                    flux *= scale;
                }
            }
            auto& delta = grid.stageDerivative(dt, s, faceDepth);
            for (int d = 0; d < dimensions; ++d) {
                for (int m = 0; m < kModeSize<dimensions, order>; ++m) {
                    if (s + 1 < RK::stageCount()) {
                        source[s][d][m] = -z * u[d][m];
                        delta[d][m] += source[s][d][m];
                    } else {
                        delta[d][m] -= z * u[d][m];
                    }
                }
            }
        }
        grid.template endStep<false>();
    }
};

namespace diffusion {

    constexpr double kWave = 2 * std::numbers::pi;
    constexpr double kAmplitude = 0.1;

    inline void initialize(auto& grid, double chi) {
        grid.initialize([chi](auto const& x) {
            double const phase = kWave * (x[0] + x[1] + x[2]);
            double const f = kWave * kAmplitude * std::sin(phase) / (3 * chi);
            return RadiationState<double, 3>({f, f, f, 1 + kAmplitude * std::cos(phase)});
        });
    }

}    // namespace diffusion
}    // namespace problems
