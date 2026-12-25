#pragma once

#include <array>
#include <cmath>
#include <numbers>
#include <type_traits>
#include <valarray>

#include "dg/dg_layout.hpp"
#include "imex_runge_kutta.hpp"
#include "options.hpp"
#include "radiation_state.hpp"

namespace problems {

// The same IMEX stages as in the coupled MMS. With stationary scatterers,
// S_E = 0, S_H = -chi H, S_P = -chi (P - E I/3), S_Q = -chi Q.
// The original boolean template argument selects M1 (false) or M2 (true).
template <int order, int dimensions, auto model = 1>
struct Scattering {
    using RK = ImexTransport<order>;
    using Row = std::array<std::valarray<double>, kModeSize<dimensions, order>>;
    static constexpr int rank = std::is_same_v<decltype(model), bool> ? 1 + model : model;
    static_assert(rank >= 1 && rank <= 3);
    static constexpr int fields = rank > 1 ? (rank + 1) * (rank + 1) - 1 : dimensions;
    static constexpr int offset = rank > 1 ? 1 : 0;
    std::array<std::array<Row, fields>, RK::stageCount() - 1> source;

    void advance(auto &grid, double const dt, double const chi, double const faceDepth,
        double const clight_rsla = getOptions().radiation.clightRsla) {
        using State = std::remove_cvref_t<decltype(grid.state())>;
        if constexpr (requires { State::kMomentOrder; }) {
            static_assert(rank == State::kMomentOrder);
        } else {
            static_assert(rank == 1);
        }
        double const reducedDt = dt / clight_rsla;
        double elapsed = 0;
        while (elapsed < reducedDt) {
            grid.beginStep();
            elapsed += grid.advanceRadiation(elapsed, reducedDt - elapsed,
                [&](double step) { update(grid, step, chi, faceDepth); });
        }
    }

private:
    static bool diagonal(int f) {
        return rank > 1 && (f == 4 || f == 7);
    }

    static void damp(auto& u, int f, int m, double scale) {
        u[f][m] *= scale;
        if (diagonal(f)) {
            u[f][m] += ((1 - scale) / 3) * u[0][m];
        }
    }

    void update(auto &grid, double const dt, double const chi, double const faceDepth) {
        double const z = chi * dt;
        if (z == 0) {
            for (int s = 0; s < RK::stageCount(); ++s) {
                grid.template subStep<false>(dt, s, faceDepth);
            }
            grid.template endStep<false>();
            return;
        }
        if constexpr (order == 1) {
            grid.stageDerivative(dt, 0, faceDepth);
            // The split flux is physical only after diagonal damping.
            grid.template endStep<false>([&](auto &u) {
                double const scale = 1 / (1 + z);
                for (int d = 0; d < fields; ++d) {
                    damp(u, d + offset, 0, scale);
                }
            });
            return;
        }
        for (int s = 0; s < RK::stageCount(); ++s) {
            auto& u = grid.prepareStage(s);
            // The last stage can reuse the first source row after reading it.
            int const slot = s + 1 < RK::stageCount() ? s : 0;
            double const scale = 1 / (1 + z * RK::implicitA(s, s));
            for (int d = 0; d < fields; ++d) {
                for (int m = 0; m < kModeSize<dimensions, order>; ++m) {
                    int const f = d + offset;
                    for (int j = 0; j < s; ++j) {
                        u[f][m] += (RK::implicitA(s, j) - RK::a(s, j)) * source[j][d][m];
                    }
                    if (diagonal(f)) {
                        // Evaluate -z(P-E/3) before damping and include its exact
                        // implicit factor. Subtracting the relaxed pressure from
                        // E/3 first would amplify roundoff by z in thick cells.
                        source[slot][d][m] = (z * scale) * (u[0][m] / 3.0 - u[f][m]);
                    }
                    damp(u, f, m, scale);
                }
            }
            auto& delta = grid.stageDerivative(dt, s, faceDepth);
            for (int d = 0; d < fields; ++d) {
                for (int m = 0; m < kModeSize<dimensions, order>; ++m) {
                    int const f = d + offset;
                    if (diagonal(f)) {
                        delta[f][m] += source[slot][d][m];
                    } else if (s + 1 < RK::stageCount()) {
                        source[s][d][m] = -z * u[f][m];
                        delta[f][m] += source[s][d][m];
                    } else {
                        delta[f][m] -= z * u[f][m];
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
