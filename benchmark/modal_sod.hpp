// Shared tilted Sod initialization and no-retry modal step for the benchmarks.
#pragma once

#include <algorithm>
#include <array>
#include <cstddef>
#include <experimental/simd>
#include <stdexcept>

#include "dg/dg_transforms.hpp"
#include "euler_state.hpp"

namespace tilted_sod {

using State = EulerState<double, 2>;
inline constexpr double finalTime = 0.06;
inline auto const high = initSodShockTube<double, 2>({0.0});
inline auto const low = initSodShockTube<double, 2>({0.5});

inline State mean(int phase, int cells) {
    if (phase == cells / 4 || phase == 3 * cells / 4) {
        return 0.5 * (high + low);
    }
    return phase > cells / 4 && phase < 3 * cells / 4 ? low : high;
}

// Experimental cubic Euler bound, used only by the strict modal benchmark.
// At positive density this residual is concave in the conserved variables.
// Keeping it positive also keeps pressure above the entropy recovery threshold.
struct PressureLimiter {
    static auto residual(auto const &u) {
        return u.energyResidual(1.0 / u.getDensity()) -
            getOptions().hydro.dualEnergy.pressureSwitch * u.getEnergy();
    }

    static void checkMean(auto const &mean) {
        if (!std::experimental::all_of(residual(mean) > 0.0)) {
            throw std::runtime_error("mean_pressure");
        }
    }

    template <typename Gas, typename V>
    static V limit(Gas const &mean, auto const &modes, V theta) {
        using std::min;
        auto const controls = [&](int f) { return dgLegendre2Bernstein<V, 2, 4>(modes[f]); };
        std::array const points{controls(0), controls(1), controls(2), controls(3)};
        V const center = residual(mean);
        V minimum = center;
        for (size_t q = 0; q < points.front().size(); ++q) {
            Gas u;
            for (size_t f = 0; f < points.size(); ++f) {
                u[f] = mean[f] + theta * (points[f][q] - mean[f]);
            }
            minimum = min(minimum, residual(u));
        }
        return theta * Gas::positiveTheta(center, minimum);
    }
};

template <typename Grid>
void initialize(Grid &grid) {
    constexpr int W = Grid::kInteriorWidth;
    constexpr int N = Grid::kModeCount;
    static_assert(W % 4 == 0 && (N == 3 || N == 4));
    // For these meshes every cut is xi+eta=0. Integrate the step exactly
    // in the total-degree Legendre basis before applying the normal limiter.
    auto &u = grid.prepareStage(0);
    for (int k = 0; k < W * W; ++k) {
        int const phase = (k / W + k % W + 1) % W;
        State const avg = mean(phase, W);
        State const slope = phase == W / 4 ? 0.5 * (low - high) :
            phase == 3 * W / 4             ? 0.5 * (high - low) :
                                             State{};
        for (int f = 0; f < State::kFields; ++f) {
            u[f][0][k] = avg[f];
            u[f][1][k] = u[f][2][k] = slope[f];
            if constexpr (N == 4) {
                u[f][7][k] = u[f][8][k] = -slope[f];
            }
        }
    }
    grid.applyLimiter();
}

template <typename Grid>
double step(Grid &grid, double t, double target, auto observe, double *peak = nullptr) {
    using RK = typename Grid::RungeKutta;
    constexpr int N = Grid::kModeCount;
    double const nominal = grid.beginStep() * (target * (2 * N - 1) / RK::cfl());
    double const dt = std::min(finalTime - t, nominal);
    if (peak) {
        *peak = std::max(*peak, target * (dt / nominal));
    }
    for (int stage = 0; stage < RK::stageCount(); ++stage) {
        grid.subStep(dt, stage);
        observe();
    }
    grid.endStep();
    observe();
    return dt;
}

}    // namespace tilted_sod
