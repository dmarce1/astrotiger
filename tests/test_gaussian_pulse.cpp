#include <cmath>
#include <limits>
#include <numbers>

#include <gtest/gtest.h>

#include "gaussian_pulse.hpp"
#include "opacities.hpp"

namespace {

using problems::GaussianPulse;

TEST(GaussianPulse, FourierSeriesMatchesStationaryInitialPulse) {
    GaussianPulse const initial(0);
    for (int i = 0; i <= 64; ++i) {
        double const x = i / 64.0;
        auto const [energy, flux] = initial(x);
        EXPECT_NEAR(energy, GaussianPulse::energy(x), 4e-15);
        EXPECT_EQ(flux, 0);
    }
    EXPECT_NEAR(initial(0.5)[0], 1.0001, 4e-15);
    EXPECT_NEAR(initial(0.55)[0], 1e-4 + std::exp(-0.5), 4e-15);
}

TEST(GaussianPulse, LargeIntegerTranslationsPreserveTheFourierPhase) {
    for (double t : {0., .125}) {
        GaussianPulse const pulse(t);
        for (double shift : {-0x1p50, 0x1p50}) {
            EXPECT_EQ(pulse(shift + .5), pulse(.5));
            EXPECT_EQ(pulse(shift + .25), pulse(.25));
        }
    }
}

TEST(GaussianPulse, FullyDampedAndWholePeriodMeansHaveNoHarmonics) {
    double const mean = 1e-4 + .05 * std::sqrt(2 * std::numbers::pi);
    double const large = std::numeric_limits<double>::max();
    for (auto const& pulse : {GaussianPulse(large), GaussianPulse(.125, 1.),
             GaussianPulse(.125, 3.), GaussianPulse(.125, large)}) {
        for (double x : {.125, .5, .75}) {
            auto const [energy, flux] = pulse(x);
            EXPECT_EQ(energy, mean);
            EXPECT_EQ(flux, 0.);
        }
    }
}

TEST(GaussianPulse, CellMeansIntegrateTheGaussianAndConserveEnergy) {
    constexpr double dx = 1.0 / 16;
    double const area = 0.05 * std::sqrt(2 * std::numbers::pi);
    GaussianPulse const initial(0, dx);
    EXPECT_NEAR(initial(0.5)[0], 1e-4 + area / dx * std::erf(dx / (0.1 * std::sqrt(2.0))), 4e-15);
    for (double const t : {0.12, 0.93, 10.0}) {
        GaussianPulse const average(t, dx);
        double energy = 0, flux = 0;
        for (int i = 0; i < 16; ++i) {
            auto const cell = average((i + 0.5) * dx);
            energy += dx * cell[0];
            flux += dx * cell[1];
        }
        EXPECT_NEAR(energy, 1e-4 + area, 1e-15);
        EXPECT_NEAR(flux, 0, 1e-15);
    }
}

TEST(GaussianPulse, SatisfiesBothTimeDependentMomentEquationsAcrossPeriodicBoundary) {
    constexpr double h = 1e-6;
    for (double const t : {0.12, 0.93}) {
        GaussianPulse const earlier(t - h), later(t + h), now(t);
        for (double const x : {0.0, 0.05, 0.42, 0.55, 0.63}) {
            auto const left = now(x - h), right = now(x + h);
            auto const before = earlier(x), after = later(x);
            auto const [energy, flux] = GaussianPulse::exact(x, t);
            EXPECT_NEAR(now(x + 1)[0], energy, 3e-15);
            EXPECT_NEAR(now(x + 1)[1], flux, 3e-15);
            double const dEdt = (after[0] - before[0]) / (2 * h);
            double const dFdt = (after[1] - before[1]) / (2 * h);
            double const dEdx = (right[0] - left[0]) / (2 * h);
            double const dFdx = (right[1] - left[1]) / (2 * h);
            EXPECT_NEAR(dEdt + dFdx, 0, 2e-9);
            EXPECT_NEAR(dFdt + dEdx / 3 + kGaussianOpacities.chi * flux, 0, 2e-9);
        }
    }
}

}    // namespace
