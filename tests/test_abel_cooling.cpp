#include <cmath>

#include <gtest/gtest.h>

#include "abel_modern.hpp"

namespace abel::modern {
namespace {
    Densities mixture() {
        Densities n{};
        n[H] = 1600.;
        n[H2] = 17.;
        n[He] = 140.;
        n[Hp] = n[electron] = 5.;
        n[HD] = 0.04;
        return n;
    }
}    // namespace

TEST(AbelCooling, FiveCollidersAndHD) {
    // Independent direct sums of powers of log10(T/1000) in the Grackle
    // fits, using n_mol / (1 / P_low + 1 / P_LTE) in erg cm^-3 s^-1.
    struct Point {
        double t, h2, hd;
    };
    constexpr Point points[] = {
        {50., 1.49790807391716e-27, 1.91370322860932e-24},
        {250., 7.02749152536663e-23, 5.85698466625578e-23},
        {1000., 1.97862712037806e-20, 4.19977261770696e-22},
        {3500., 1.15330023734437e-18, 3.92908279720895e-21},
    };
    for (auto const& point : points) {
        SCOPED_TRACE(point.t);
        auto const q = lineCooling(mixture(), point.t, 0.);
        EXPECT_NEAR(q.hydrogen, point.h2, 1.e-11 * point.h2);
        EXPECT_NEAR(q.deuterium, point.hd, 1.e-11 * point.hd);
    }
}

TEST(AbelCooling, DiluteAndDenseLimits) {
    Densities n{};
    n[H2] = 0.03;
    n[HD] = 0.01;
    n[H] = 1.e-3;
    auto const dilute = lineCooling(n, 1000., 0.);
    EXPECT_NEAR(dilute.hydrogen, 1.00701134189186e-27, 1.e-38);
    EXPECT_NEAR(dilute.deuterium, 6.67144631290071e-29, 1.e-39);

    n[H] = 1.e8;
    auto const dense = lineCooling(n, 1000., 0.);
    EXPECT_NEAR(dense.hydrogen, 7.81416666291721e-23, 1.e-33);
    EXPECT_NEAR(dense.deuterium, 6.40238844985587e-21, 1.e-31);
}

TEST(AbelCooling, SignedBackgroundCorrection) {
    auto const n = mixture();
    auto const balanced = lineCooling(n, 2.73 * 20., 19.);
    EXPECT_EQ(balanced.hydrogen, 0.);
    EXPECT_EQ(balanced.deuterium, 0.);
    auto const cold = lineCooling(n, 50., 19.);
    EXPECT_NEAR(cold.hydrogen, -2.54962653240461e-27, 1.e-38);
    EXPECT_NEAR(cold.deuterium, -6.43516395389878e-25, 1.e-35);
    auto const warm = lineCooling(n, 60., 19.);
    EXPECT_GT(warm.hydrogen, 0.);
    EXPECT_GT(warm.deuterium, 0.);
    // The below-fit continuation preserves the sign even at z = 0.
    EXPECT_LT(lineCooling(n, 2., 0.).deuterium, 0.);
    EXPECT_GT(lineCooling(n, 5., 0.).deuterium, 0.);
}

TEST(AbelCooling, MissingSpeciesAndHighTemperatureCaps) {
    Densities n{};
    n[He] = 100.;
    n[HD] = 1.;
    auto const q = lineCooling(n, 400., 0.);
    EXPECT_EQ(q.hydrogen, 0.);
    EXPECT_EQ(q.deuterium, 0.);    // No neutral H to excite HD.
    n = mixture();
    auto const hot = lineCooling(n, 1.e8, 0.);
    EXPECT_EQ(hot.hydrogen, lineCooling(n, 1.e4, 0.).hydrogen);
    EXPECT_EQ(hot.deuterium, lineCooling(n, 3.e4, 0.).deuterium);
}

TEST(AbelCooling, ChemicalHeatingCriticalDensities) {
    Densities n{};
    EXPECT_EQ(thermalization(n, 1000.), 0.);
    // Pure H at 400 K and pure H2 at 4800 K give simple Boltzmann factors.
    n[H] = 5.e4 * std::exp(1.) / 1.6;
    EXPECT_NEAR(thermalization(n, 400.), 0.5, 1.e-15);
    n[H] = 0.;
    n[H2] = 1.e6 * std::exp(2.) / (1.4 * std::sqrt(4800.));
    EXPECT_NEAR(thermalization(n, 4800.), 0.5, 1.e-15);
    EXPECT_NEAR(thermalization(mixture(), 1000.), 0.0645357424088558, 1.e-14);
}

}    // namespace abel::modern
