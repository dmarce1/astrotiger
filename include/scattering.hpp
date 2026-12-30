#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <numbers>
#include <stdexcept>
#include <tuple>
#include <type_traits>
#include <valarray>
#include <vector>

#include "amr_apex.hpp"
#include "gray_scattering.hpp"
#include "imex_runge_kutta.hpp"
#include "options.hpp"
#include "radiation_state.hpp"
#include "simd.hpp"

namespace problems {

// The same IMEX stages as in the coupled MMS. With stationary scatterers,
// every moment relaxes toward its isotropic value at fixed energy.
// The retained nonzero fourth moments are Rxxxx = Ryyyy = E/5 and Rxxyy = E/15.
// The original boolean template argument selects M1 (false) or M2 (true).
template <int order, int dimensions, auto model = 1, bool axial = false>
struct Scattering {
    using RK = ImexTransport<order>;
    static constexpr int rank = std::is_same_v<decltype(model), bool> ? 1 + model : model;
    static_assert(rank >= 1 && rank <= 4);
    static_assert(!axial || (rank >= 2 && dimensions == 1));
    static constexpr int fields = axial ? rank : rank > 1 ? (rank + 1) * (rank + 1) - 1 : dimensions;
    static constexpr int offset = rank > 1 ? 1 : 0;
    using Stage = std::array<std::valarray<double>, fields>;
    std::vector<std::array<Stage, RK::stageCount() - 1>> source;

    void advance(auto &grid, double const dt, double const chi, double const faceDepth,
        double const clight_rsla = getOptions().radiation.clightRsla) {
        OCTOII_APEX_SCOPE(scatteringTime, "radiation.scattering");
        using Grid = std::remove_cvref_t<decltype(grid)>;
        static_assert(Grid::kDimensionCount == dimensions && Grid::kModeCount == order);
        static_assert(std::is_same_v<typename Grid::RungeKutta, RK>);
        using State = std::remove_cvref_t<decltype(grid.state())>;
        if constexpr (requires { State::kMomentOrder; }) {
            static_assert(State::kMomentOrder == rank && State::fieldCount() == fields + offset);
        } else {
            static_assert(rank == 1);
        }
        if (!(dt >= 0 && std::isfinite(dt) && chi >= 0 && std::isfinite(chi) &&
                faceDepth >= 0 && clight_rsla >= 1 && std::isfinite(clight_rsla))) {
            throw std::invalid_argument("Invalid radiation scattering parameters");
        }
        double const reducedDt = dt / clight_rsla;
#ifdef OCTOII_CUDA
        if constexpr (rank == 1 && order == 3 && (dimensions == 2 || dimensions == 3) &&
            requires { grid.tryCudaScattering(reducedDt, chi, faceDepth); }) {
            if (grid.tryCudaScattering(reducedDt, chi, faceDepth)) {
                return;
            }
        }
#endif
        double elapsed = 0;
        while (elapsed < reducedDt) {
            double stepLimit = std::min(reducedDt - elapsed, grid.beginStep());
            if constexpr (order > 1) {
                // Stage zero uses the full depth even when its diagonal is
                // zero. Keep chi * step finite before forming any stage.
                constexpr double largest = std::numeric_limits<double>::max();
                if (stepLimit > 1 && chi >= largest / stepLimit)
                    stepLimit = std::max(1., std::nextafter(largest / chi, 0.));
            }
            elapsed += grid.advanceRadiation(elapsed, stepLimit,
                [&](double step) { update(grid, step, chi, faceDepth); });
        }
    }

private:
    static constexpr int isotropicDivisor(int f) {
        if constexpr (axial) {
            return f % 2 ? 0 : f + 1;
        }
        if (rank > 1 && (f == 4 || f == 7)) {
            return 3;
        }
        if constexpr (rank == 4) {
            if (f == 16 || f == 23) {
                return 5;
            }
            if (f == 19) {
                return 15;
            }
        }
        return 0;
    }

    static void damp(auto& u, int f, int m, radiation::ScatteringFactors factors) {
        u[f][m] *= factors.damping;
        if (int const divisor = isotropicDivisor(f)) {
            // Do not round a tiny coefficient to zero before multiplying by E.
            if (factors.fraction > 0 &&
                factors.fraction < divisor * std::numeric_limits<double>::min())
                u[f][m] += (factors.fraction * u[0][m]) / double(divisor);
            else
                u[f][m] += (factors.fraction / divisor) * u[0][m];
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
            auto const factors = radiation::scatteringFactors(z);
            grid.template endStep<false>([&](auto &u) {
                for (int d = 0; d < fields; ++d) {
                    damp(u, d + offset, 0, factors);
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
            auto const factors = radiation::scatteringFactors(z * RK::implicitA(s, s));
            double const scale = factors.damping;
            for (int d = 0; d < fields; ++d) {
                for (int m = 0; m < modes; ++m) {
                    int const f = d + offset;
                    for (int j = 0; j < s; ++j) {
                        u[f][m] += (RK::implicitA(s, j) - RK::a(s, j)) * source[m][j][d];
                    }
                    if (int const divisor = isotropicDivisor(f)) {
                        // Evaluate the departure from isotropy before damping.
                        // Subtracting after relaxation would amplify roundoff
                        // by z in thick cells.
                        source[m][slot][d] = (z * scale) * (u[0][m] / double(divisor) - u[f][m]);
                    }
                    damp(u, f, m, factors);
                }
            }
            auto const limitSource = [&]<typename V>(std::size_t i, V theta) {
                if constexpr (rank > 1) {
                    for (int f = offset; f < fields + offset; ++f) {
                        if (!isotropicDivisor(f)) {
                            continue;
                        }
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
                    if (isotropicDivisor(f)) {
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
