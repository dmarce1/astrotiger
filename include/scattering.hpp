#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <numbers>
#include <stdexcept>
#include <tuple>
#include <type_traits>
#include <valarray>
#include <vector>

#include "imex_runge_kutta.hpp"
#include "options.hpp"
#include "radiation_state.hpp"
#include "simd.hpp"

namespace problems {

// The same IMEX stages as in the coupled MMS. With stationary scatterers,
// S_E = 0, S_H = -chi H, S_P = -chi (P - E I/3), S_Q = -chi Q.
// The original boolean template argument selects M1 (false) or M2 (true).
template <int order, int dimensions, auto model = 1>
struct Scattering {
    using RK = ImexTransport<order>;
    static constexpr int rank = std::is_same_v<decltype(model), bool> ? 1 + model : model;
    static_assert(rank >= 1 && rank <= 3);
    static constexpr int fields = rank > 1 ? (rank + 1) * (rank + 1) - 1 : dimensions;
    static constexpr int offset = rank > 1 ? 1 : 0;
    using Stage = std::array<std::valarray<double>, fields>;
    std::vector<std::array<Stage, RK::stageCount() - 1>> source;

    void advance(auto &grid, double const dt, double const chi, double const faceDepth,
        double const clight_rsla = getOptions().radiation.clightRsla) {
        using Grid = std::remove_cvref_t<decltype(grid)>;
        static_assert(Grid::kDimensionCount == dimensions && Grid::kModeCount == order);
        static_assert(std::is_same_v<typename Grid::RungeKutta, RK>);
        using State = std::remove_cvref_t<decltype(grid.state())>;
        if constexpr (requires { State::kMomentOrder; }) {
            static_assert(rank == State::kMomentOrder);
        } else {
            static_assert(rank == 1);
        }
        if (!(dt >= 0 && std::isfinite(dt) && chi >= 0 && std::isfinite(chi) &&
                faceDepth >= 0 && clight_rsla >= 1 && std::isfinite(clight_rsla))) {
            throw std::invalid_argument("Invalid radiation scattering parameters");
        }
        double const reducedDt = dt / clight_rsla;
#ifdef ASTROTIGER_CUDA
        if constexpr (rank == 1 && order == 3 && (dimensions == 2 || dimensions == 3) &&
            requires { grid.tryCudaScattering(reducedDt, chi, faceDepth); }) {
            if (grid.tryCudaScattering(reducedDt, chi, faceDepth)) {
                return;
            }
        }
#endif
        double elapsed = 0;
        while (elapsed < reducedDt) {
            double const stepLimit = std::min(reducedDt - elapsed, grid.beginStep());
            elapsed += grid.advanceRadiation(elapsed, stepLimit,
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
        // The tensor-product grid has additional mixed modes. Reuse storage
        // across steps, sized for the basis actually used by this grid.
        using State = std::remove_cvref_t<decltype(grid.state())>;
        constexpr int modes = std::tuple_size_v<typename State::value_type>;
        source.resize(modes);
        for (int s = 0; s < RK::stageCount(); ++s) {
            auto& u = grid.prepareStage(s);
            // The last stage can reuse the first source row after reading it.
            int const slot = s + 1 < RK::stageCount() ? s : 0;
            double const scale = 1 / (1 + z * RK::implicitA(s, s));
            for (int d = 0; d < fields; ++d) {
                for (int m = 0; m < modes; ++m) {
                    int const f = d + offset;
                    for (int j = 0; j < s; ++j) {
                        u[f][m] += (RK::implicitA(s, j) - RK::a(s, j)) * source[m][j][d];
                    }
                    if (diagonal(f)) {
                        // Evaluate -z(P-E/3) before damping and include its exact
                        // implicit factor. Subtracting the relaxed pressure from
                        // E/3 first would amplify roundoff by z in thick cells.
                        source[m][slot][d] = (z * scale) * (u[0][m] / 3.0 - u[f][m]);
                    }
                    damp(u, f, m, scale);
                }
            }
            auto const limitSource = [&]<typename V>(std::size_t i, V theta) {
                if constexpr (rank > 1) {
                    for (int f : {4, 7}) {
                        for (int m = 1; m < modes; ++m) {
                            auto& row = source[m][slot][f - offset];
                            cell_simd::store(row, i, theta * cell_simd::load<V>(row, i));
                        }
                    }
                }
            };
            auto& delta = grid.stageDerivativeWithScaling(dt, s, limitSource, faceDepth);
            for (int d = 0; d < fields; ++d) {
                for (int m = 0; m < modes; ++m) {
                    int const f = d + offset;
                    if (diagonal(f)) {
                        delta[f][m] += source[m][slot][d];
                    } else if (s + 1 < RK::stageCount()) {
                        source[m][s][d] = -z * u[f][m];
                        delta[f][m] += source[m][s][d];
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
