#include <cmath>
#include <numbers>

#include <gtest/gtest.h>

#include "grmhd_coupled.hpp"
#include "grmhd_wave.hpp"

namespace {

using namespace grmhd;
using std::numbers::pi;

double alfvenError(int cells, double gamma) {
    Parameters const p{.gamma = gamma, .fixedMetric = true};
    auto const g = fo_ccz4::minkowski();
    Dg<1, 3> grid(cells, p);
    grid.initialize([&](auto const &x) {
        return State{g, fromPrimitive(g, alfvenWave(x[0], 0, p.gamma), p.gamma)};
    });
    constexpr double time = 0.5;
    int const steps = 10 * cells; // CFL 0.25 at light speed
    for (int n = 0; n < steps; ++n) {
        grid.step(time / steps);
    }
    EXPECT_EQ(grid.statistics().limitedCells, 0u);
    double error = 0;
    grid.forEachNode([&](auto const &x, State const &u, double w) {
        EXPECT_EQ(u.geometry, g);
        EXPECT_NEAR(u.fluid[magnetic], 1, 1e-13);
        EXPECT_NEAR(u.fluid[cleaning], 0, 1e-13);
        auto const exact = alfvenWave(x[0], time, p.gamma);
        for (int i = 1; i < 3; ++i) {
            double const diff = u.fluid[magnetic + i] - exact.magnetic[i];
            error += w * diff * diff;
        }
    });
    return std::sqrt(error);
}

TEST(Grmhd, CircularAlfvenWaveConvergesOnMinkowski) {
    for (double gamma : {4.0 / 3, 5.0 / 3}) {
        double const coarse = alfvenError(8, gamma), fine = alfvenError(16, gamma);
        EXPECT_LT(fine, 0.2 * coarse) << "coarse " << coarse;
        EXPECT_LT(fine, 0.003);
    }
}

TEST(Grmhd, LongitudinalFieldAndCleaningScalarFollowDampedWave) {
    // In flat space Bx_t = -Phi_x and Phi_t = -Bx_x - kappa Phi.
    // In 1D this subsystem decouples exactly, even when the gas responds.
    Parameters const p{.fixedMetric = true, .damping = 4};
    auto const g = fo_ccz4::minkowski();
    constexpr double amplitude = 1e-3, k = 2 * pi, time = 0.125;
    Dg<1, 3> grid(16, p);
    grid.initialize([&](auto const &x) {
        Primitive const v{1, {}, 1, {amplitude * std::sin(k * x[0]), 0, 0}, 0};
        return State{g, fromPrimitive(g, v, p.gamma)};
    });
    for (int n = 0; n < 40; ++n) {
        grid.step(time / 40);
    }
    double const decay = 0.5 * p.damping;
    double const omega = std::sqrt(k * k - decay * decay);
    double const envelope = std::exp(-decay * time);
    double const s = std::sin(omega * time) / omega;
    double const field = envelope * (std::cos(omega * time) + decay * s);
    double const scalar = -envelope * k * s;
    double error = 0;
    grid.forEachNode([&](auto const &x, State const &u, double w) {
        double const db = u.fluid[magnetic] / amplitude - field * std::sin(k * x[0]);
        double const dp = u.fluid[cleaning] / amplitude - scalar * std::cos(k * x[0]);
        error += w * (db * db + dp * dp);
    });
    EXPECT_LT(std::sqrt(error), 0.003);
}

} // namespace
