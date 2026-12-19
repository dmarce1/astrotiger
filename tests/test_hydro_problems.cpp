#include <array>
#include <cmath>

#include <gtest/gtest.h>

#include "hydro_problems.hpp"

namespace {

double pressure(EulerState<double, 2> const& state) {
    auto const [mx, my] = state.getMomentum();
    return (state.getEnergy() - 0.5 * (mx * mx + my * my) / state.getDensity()) * (2.0 / 3.0);
}

TEST(HydroProblems, MixingColdMovingContactPreservesPressure) {
    // The kinetic energy is large enough that the thermal contribution rounds away.
    auto const left = problems::hydroState(1.0, 0x1p28, 0.0, 1.0);
    auto const right = problems::hydroState(8.0, 0x1p28, 0.0, 1.0);
    auto mixed = left;
    for (int f = 0; f < mixed.fieldCount(); ++f) {
        mixed[f] = 0.5 * (left[f] + right[f]);
    }
    EXPECT_EQ(mixed.getDensity(), 4.5);
    EXPECT_TRUE(mixed.useTau(mixed.energyResidual(1.0 / mixed.getDensity())));
    EXPECT_DOUBLE_EQ(mixed.getPressure(), 1.0);
}

TEST(HydroProblems, SedovInjectsUnitEnergyIntoFourCentralCells) {
    for (int const width : {8, 64}) {
        double excess = 0.0;
        for (int j = 0; j < width; ++j) {
            for (int i = 0; i < width; ++i) {
                auto const state = problems::sedov({(i + 0.5) / width, (j + 0.5) / width}, width);
                EXPECT_EQ(state.getDensity(), 1.0);
                EXPECT_EQ(state.getMomentum(), (std::array<double, 2>{0.0, 0.0}));
                EXPECT_NEAR(std::pow(state.getTau(), state.kGamma), state.getEnergy(),
                    2e-15 * state.getEnergy());
                double const energy = (state.getEnergy() - 1.5e-4) / (width * width);
                bool const central = (i == width / 2 - 1 || i == width / 2) &&
                    (j == width / 2 - 1 || j == width / 2);
                EXPECT_NEAR(energy, central ? 0.25 : 0.0, 1e-16);
                excess += energy;
            }
        }
        EXPECT_NEAR(excess, 1.0, 1e-14);
    }
}

TEST(HydroProblems, KelvinHelmholtzHasTwoSmoothShearsAndASinglePerturbationMode) {
    for (double const y : {0.25, 0.75}) {
        auto const state = problems::kelvinHelmholtz({0.125, y});
        EXPECT_EQ(state.getDensity(), 1.5);
        EXPECT_EQ(state.getMomentum(0), 0.0);
        EXPECT_DOUBLE_EQ(state.getMomentum(1), 0.015);
        EXPECT_DOUBLE_EQ(pressure(state), 2.5);
    }
    double const tail = 0.5 * std::exp(-1.0);
    for (double const y : {0.225, 0.775, 0.275, 0.725}) {
        auto const state = problems::kelvinHelmholtz({0.375, y});
        bool const dense = y > 0.25 && y < 0.75;
        EXPECT_NEAR(state.getDensity(), dense ? 2.0 - tail : 1.0 + tail, 1e-15);
        EXPECT_NEAR(
            state.getMomentum(0) / state.getDensity(), dense ? tail - 0.5 : 0.5 - tail, 1e-15);
        EXPECT_DOUBLE_EQ(state.getMomentum(1) / state.getDensity(), -0.01);
        EXPECT_DOUBLE_EQ(pressure(state), 2.5);
    }
}

TEST(HydroProblems, GreshoBalancesCentrifugalAccelerationWithPressure) {
    auto const center = problems::gresho({0.5, 0.5});
    EXPECT_DOUBLE_EQ(pressure(center), 5.0);
    EXPECT_EQ(center.getMomentum(), (std::array<double, 2>{0.0, 0.0}));
    auto const peak = problems::gresho({0.5, 0.7});
    EXPECT_NEAR(peak.getMomentum(0), -1.0, 1e-15);
    EXPECT_EQ(peak.getMomentum(1), 0.0);
    EXPECT_DOUBLE_EQ(pressure(peak), 5.5);

    for (double const r : {0.1, 0.3, 0.45}) {
        auto const state = problems::gresho({0.5 + r, 0.5});
        double const v = state.getMomentum(1);
        EXPECT_EQ(state.getDensity(), 1.0);
        EXPECT_EQ(state.getMomentum(0), 0.0);
        EXPECT_NEAR(v, r < 0.4 ? 0.5 : 0.0, 1e-15);
        constexpr double h = 1e-6;
        double const left = pressure(problems::gresho({0.5 + r - h, 0.5}));
        double const right = pressure(problems::gresho({0.5 + r + h, 0.5}));
        EXPECT_NEAR((right - left) / (2 * h), v * v / r, 5e-9);
    }
}

}    // namespace
