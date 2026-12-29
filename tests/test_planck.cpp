#include <array>
#include <cmath>
#include <limits>
#include <numbers>
#include <stdexcept>

#include <gtest/gtest.h>

#include "planck.hpp"

namespace {

using radiation::planckBand;
constexpr double infinity = std::numeric_limits<double>::infinity();

TEST(PlanckBand, BolometricAndPartition) {
    auto const all = planckBand(0, infinity);
    EXPECT_EQ(all.fraction, 1);
    EXPECT_EQ(all.derivative, 4);
    double energy = 0, slope = 0, lower = 0;
    for (double upper : {1e-10, 0.1, 1.25, 1.26, 2.8, 4., 10., 50., 1000., infinity}) {
        auto const band = planckBand(lower, upper);
        EXPECT_GE(band.fraction, 0);
        EXPECT_GE(band.derivative, 0);
        energy += band.fraction;
        slope += band.derivative;
        lower = upper;
    }
    EXPECT_NEAR(energy, 1, 3e-15);
    EXPECT_NEAR(slope, 4, 1e-14);
}

TEST(PlanckBand, EnergyAndFixedFrequencyDerivative) {
    // Reference values from summing the exponential series through n=50.
    struct Reference {
        double lower, upper, energy, slope;
    };
    constexpr std::array cases{Reference{0, 1, 0.0346176910655287, 0.04885232608171286},
        Reference{1.25, 3.5, 0.4384290383158559, 1.1851482388936962},
        Reference{3.5, 10, 0.491070389331468, 2.613898811346464},
        Reference{10, infinity, 0.00955005916183187, 0.10811464175224636},
        Reference{70, 72, 1.8698890563141342e-26, 1.3219878800486754e-24}};
    for (auto const& [lower, upper, energy, slope] : cases) {
        auto const band = planckBand(lower, upper);
        EXPECT_NEAR(band.fraction / energy, 1, 3e-14);
        EXPECT_NEAR(band.derivative / slope, 1, 3e-14);
    }
}

TEST(PlanckBand, NarrowIntervalsAndExtremeTails) {
    double const norm = 15 / std::pow(std::numbers::pi, 4);
    for (double lower : {1e-40, 1., 3.5, 100.}) {
        double const upper = std::nextafter(lower, infinity);
        double const r = lower / std::expm1(lower);
        double const fraction = norm * lower * lower * r * (upper - lower);
        auto const band = planckBand(lower, upper);
        EXPECT_NEAR(band.fraction / fraction, 1, 2e-14);
        EXPECT_NEAR(band.derivative / (fraction * (lower + r)), 1, 2e-14);
    }
    // exp(-750) underflows, yet both weighted integrals are representable.
    auto const cold = planckBand(750, infinity);
    EXPECT_GT(cold.fraction, 0);
    EXPECT_GT(cold.derivative, 750 * cold.fraction);
    EXPECT_EQ(planckBand(1000, infinity).fraction, 0);
    EXPECT_EQ(planckBand(1, 1).derivative, 0);
}

TEST(PlanckBand, SubnormalBandsRoundAfterSubtractingTails) {
    // In units of the smallest subnormal the Wien tails at 762 and
    // 763.5 are about 1.62 and 0.36. Separately rounded they give 2 - 0.
    radiation::PlanckBandSweep sweep;
    sweep.integrate(0, 762);
    EXPECT_EQ(sweep.integrate(762, 763.5).fraction, std::numeric_limits<double>::denorm_min());

    // Independent leading Wien integrals. Successive exponential terms
    // are smaller than 10^-320 relative at all of these endpoints.
    auto const tail = [](long double x) {
        constexpr long double pi = std::numbers::pi_v<long double>;
        long double const weight = 15 * std::exp(100 - x) / (pi * pi * pi * pi);
        long double const energy = ((x + 3) * x + 6) * x + 6;
        return std::array{weight * energy, weight * (4 * energy + x * x * x * x)};
    };
    for (double lower : {750., 762., 763., 767., 768.}) {
        auto const lo = tail(lower), hi = tail(lower + 1.5);
        auto const band = planckBand(lower, lower + 1.5);
        EXPECT_EQ(band.fraction, double((lo[0] - hi[0]) * std::exp(-100.L)));
        EXPECT_EQ(band.derivative, double((lo[1] - hi[1]) * std::exp(-100.L)));
    }
}

TEST(PlanckBand, InvalidEndpoints) {
    EXPECT_THROW(planckBand(-1, 0), std::invalid_argument);
    EXPECT_THROW(planckBand(2, 1), std::invalid_argument);
    EXPECT_THROW(planckBand(0, std::numeric_limits<double>::quiet_NaN()), std::invalid_argument);
}

TEST(PlanckBand, SweepMatchesIndependentBands) {
    radiation::PlanckBandSweep bands;
    auto const check = [&](double lower, double upper) {
        auto const expected = planckBand(lower, upper);
        auto const actual = bands.integrate(lower, upper);
        EXPECT_EQ(actual.fraction, expected.fraction);
        EXPECT_EQ(actual.derivative, expected.derivative);
    };
    // Wide neighbors, a narrow band, a skipped transparent group and
    // a second temperature with a different set of dimensionless edges.
    check(0, 2);
    check(2, 5);
    check(5, std::nextafter(5., infinity));
    check(std::nextafter(5., infinity), 7);
    check(8, 10);
    check(10, infinity);
    check(0, 1.25);
    check(1.25, 3);
    check(3, 3);
    EXPECT_THROW(bands.integrate(3, 2), std::invalid_argument);
    check(3, 750);
    check(750, infinity);
}

}    // namespace
