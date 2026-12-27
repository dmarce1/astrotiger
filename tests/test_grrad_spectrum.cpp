#include <array>
#include <limits>
#include <stdexcept>

#include <gtest/gtest.h>

#include "grrad_spectrum.hpp"

namespace {

using Band = radiation::FrequencyGroup;
constexpr double inf = std::numeric_limits<double>::infinity();

TEST(GrRadSpectrum, SignedRaysAndOpenTail) {
    // A positive x pencil blue-shifts through 2, a negative x pencil
    // red-shifts from the highest band. The two meet in the middle bin.
    std::array const groups{Band{2, 0, 0}, Band{3, 0, 0}, Band{inf, 0, 0}};
    std::array<double, 12> positive{4, 4}, negative{}, rhs{};
    negative[8] = -5;
    negative[9] = 5;
    rhs[4] = 0.5;
    grrad::redshift(groups, positive, negative, rhs);
    EXPECT_EQ(rhs, (std::array<double, 12>{-4, -4, 0, 0, 9.5, -1, 0, 0, -5, 5, 0, 0}));
    EXPECT_EQ(grrad::spectralFactor(groups), 3);
}

TEST(GrRadSpectrum, GraySourceAndAllM4Components) {
    // A signed angular projection need not have the sign of its energy.
    std::array const groups{Band{2, 0, 0}, Band{6, 0, 0}, Band{inf, 0, 0}};
    std::array<double, 75> positive{}, negative{}, rhs{};
    for (int f = 0; f < 25; ++f) {
        double const q = f % 2 ? -0.25 : 0.125;
        positive[25 + f] = q;
        negative[25 + f] = -q;
        rhs[25 + f] = 7 * q; // e.g. an existing angular/geometric source
    }
    grrad::redshift(groups, positive, negative, rhs);
    for (int f = 0; f < 25; ++f) {
        double const q = positive[25 + f];
        EXPECT_EQ(rhs[f], 0.5 * q);
        EXPECT_EQ(rhs[50 + f], 1.5 * q);
        EXPECT_EQ(rhs[f] + rhs[25 + f] + rhs[50 + f], 7 * q);
    }
}

TEST(GrRadSpectrum, ExpansionAdvectsToLowerFrequency) {
    // FLRW a(t), Eulerian light rays with d ln(nu)/dt = -H.
    // A top hat I_nu confined to [1,3] loses H * I_nu(1+) to [0,1].
    std::array const groups{Band{1, 0, 0}, Band{3, 0, 0}, Band{inf, 0, 0}};
    double const hubble = 0.125;
    std::array<double, 3> positive{}, negative{0, -hubble * 2, 0};
    auto rhs = negative; // gray work on densitized energy, a^3 = 1
    grrad::redshift(groups, positive, negative, rhs);
    EXPECT_EQ(rhs[0], hubble);
    EXPECT_EQ(rhs[1], -3 * hubble);
    EXPECT_EQ(rhs[2], 0);
}

TEST(GrRadSpectrum, OneBandAndInvalidLayouts) {
    std::array const gray{Band{inf, 0, 0}};
    EXPECT_EQ(grrad::spectralFactor(gray), 0);
    std::array<double, 4> positive{4}, negative{-1}, rhs{1, 2, 3, 4};
    auto const before = rhs;
    grrad::redshift(gray, positive, negative, rhs);
    EXPECT_EQ(rhs, before);
    std::array const unordered{Band{2, 0, 0}, Band{1, 0, 0}, Band{inf, 0, 0}};
    EXPECT_THROW(grrad::spectralFactor(unordered), std::invalid_argument);
    EXPECT_THROW(grrad::spectralFactor({}), std::invalid_argument);
    std::array const finite{Band{1, 0, 0}};
    EXPECT_THROW(grrad::spectralFactor(finite), std::invalid_argument);
    EXPECT_THROW(grrad::redshift(gray, {}, negative, rhs), std::invalid_argument);
    EXPECT_EQ(rhs, before);
}

} // namespace
