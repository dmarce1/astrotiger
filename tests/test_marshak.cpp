#include <array>
#include <cmath>
#include <numbers>
#include <stdexcept>

#include <gtest/gtest.h>

#include "m2_closure.hpp"
#include "m3_closure.hpp"

namespace {

using radiation::outgoingM2Slab;
using radiation::outgoingM3Slab;
using Flux = std::array<double, 3>;
using FluxM3 = std::array<double, 4>;

TEST(MarshakM2, VacuumIsotropyAndBeamLimits) {
    for (int const side : {-1, 1}) {
        EXPECT_EQ(outgoingM2Slab(0, 0, 0, side), Flux{});
        EXPECT_EQ(outgoingM2Slab(12, 0, 4, side), (Flux{3.0 * side, 2, 1.5 * side}));
        EXPECT_EQ(outgoingM2Slab(4, 2.0 * side, 4, side), (Flux{3.0 * side, 3, 3.0 * side}));
        EXPECT_EQ(outgoingM2Slab(8, -4.0 * side, 2, side), Flux{});
        EXPECT_EQ(outgoingM2Slab(8, 4.0 * side, 2, side), (Flux{4.0 * side, 2, 1.0 * side}));
    }
    EXPECT_THROW(outgoingM2Slab(1, 0, 0.3, 0), std::invalid_argument);
    EXPECT_THROW(outgoingM2Slab(1, 0.9, 0.3, 1), std::domain_error);
}

TEST(MarshakM2, HalfRangeFluxMatchesKnownGrayIntensity) {
    // I(mu) proportional to (1 - mu/3)^-4 has E=7, F/c=Pxx=3 after normalization.
    auto const plus = outgoingM2Slab(7, 3, 3, 1);
    auto const minus = outgoingM2Slab(7, 3, 3, -1);
    EXPECT_NEAR(plus[0], 32.0 / 9, 1e-10);
    EXPECT_NEAR(plus[1], 8.0 / 3, 1e-10);
    EXPECT_NEAR(minus[0], -5.0 / 9, 1e-10);
    EXPECT_NEAR(minus[1], 1.0 / 3, 1e-10);
    auto const q = radiation::closeM2Slab({7, 3, 0, 0, 3, 0, 0, 2, 0});
    EXPECT_NEAR(plus[2] + minus[2], q(0, 0, 0), 1e-10);
}

TEST(MarshakM2, ZeroFluxCanHaveAnisotropicPressure) {
    auto const plus = outgoingM2Slab(1, 0, 0.5, 1);
    auto const minus = outgoingM2Slab(1, 0, 0.5, -1);
    EXPECT_NEAR(plus[1], 0.25, 1e-10);
    EXPECT_GT(plus[0], 0.25);
    EXPECT_NEAR(plus[0], -minus[0], 1e-12);
    EXPECT_NEAR(plus[2], -minus[2], 1e-12);
}

TEST(MarshakM3, VacuumIsotropyAndBeamLimits) {
    for (int const side : {-1, 1}) {
        EXPECT_EQ(outgoingM3Slab(0, 0, 0, 0, side), FluxM3{});
        EXPECT_EQ(outgoingM3Slab(12, 0, 4, 0, side), (FluxM3{3.0 * side, 2, 1.5 * side, 1.2}));
        EXPECT_EQ(outgoingM3Slab(4, 2.0 * side, 4, 2.0 * side, side),
            (FluxM3{3.0 * side, 3, 3.0 * side, 3}));
        EXPECT_EQ(outgoingM3Slab(8, -4.0 * side, 2, -side, side), FluxM3{});
        EXPECT_EQ(outgoingM3Slab(8, 4.0 * side, 2, side, side),
            (FluxM3{4.0 * side, 2, 1.0 * side, 0.5}));

        // Unit mass at -side and mass two at side/2. Net flux vanishes.
        EXPECT_EQ(outgoingM3Slab(3, 0, 1.5, -0.75 * side, side),
            (FluxM3{1.0 * side, 0.5, 0.25 * side, 0.125}));
        EXPECT_EQ(outgoingM3Slab(3, 0, 1.5, -0.75 * side, -side),
            (FluxM3{-1.0 * side, 1, -1.0 * side, 1}));
    }
    EXPECT_THROW(outgoingM3Slab(1, 0, 0.3, 0, 0), std::invalid_argument);
    EXPECT_THROW(outgoingM3Slab(1, 0, 0.3, 0.3, 1), std::domain_error);
}

TEST(MarshakM3, HalfRangeFluxMatchesKnownGrayIntensity) {
    // I(mu) proportional to (1 - mu/3)^-4, integrated through the third moment.
    constexpr double q = 135 - 192 * std::numbers::ln2;
    auto const plus = outgoingM3Slab(7, 3, 3, q, 1);
    auto const minus = outgoingM3Slab(7, 3, 3, q, -1);
    EXPECT_NEAR(plus[0], 32.0 / 9, 1e-10);
    EXPECT_NEAR(plus[1], 8.0 / 3, 1e-10);
    EXPECT_NEAR(minus[0], -5.0 / 9, 1e-10);
    EXPECT_NEAR(minus[1], 1.0 / 3, 1e-10);
    EXPECT_NEAR(plus[2] + minus[2], q, 1e-10);
    auto const r = radiation::closeM3Slab(
        {7, 3, 0, 0, 3, 0, 0, 2, 0, q, 0, 0, (3 - q) / 2, 0, 0, 0});
    EXPECT_NEAR(plus[3] + minus[3], r(0, 0, 0, 0), 1e-10);
}

TEST(MarshakM3, ZeroFluxDoesNotForceTheThirdMomentToVanish) {
    // A purely cubic deviation from isotropy with no net energy flux.
    double const p = 1. / 3, q = 0.05;
    auto const plus = outgoingM3Slab(1, 0, p, q, 1);
    auto const minus = outgoingM3Slab(1, 0, p, q, -1);
    auto const reflected = outgoingM3Slab(1, 0, p, -q, -1);
    EXPECT_NEAR(plus[0] + minus[0], 0, 1e-11);
    EXPECT_NEAR(plus[1] + minus[1], p, 1e-11);
    EXPECT_NEAR(plus[2] + minus[2], q, 1e-11);
    for (int f = 0; f < 4; ++f) {
        EXPECT_NEAR(reflected[f], (f % 2 ? 1 : -1) * plus[f], 1e-11);
    }
}

TEST(MarshakM3, BothHemispheresRecoverTheFittedFluxNearStreaming) {
    // Near the polar grid limit, a mapped half-range rule can overshoot
    // the fitted energy flux. Check all entries against the original rule.
    // Use the blast tail's angular margin and M1 initial pressure.
    double const f = 0.99;
    double const p = (3 + 4 * f * f) / (5 + 2 * std::sqrt(4 - 3 * f * f));
    double const q = radiation::closeM2Slab({1, f, 0, 0, p, 0, 0, (1 - p) / 2, 0}).q[0];
    double const r = radiation::closeM3Slab(
        {1, f, 0, 0, p, 0, 0, (1 - p) / 2, 0, q, 0, 0, (f - q) / 2, 0, 0, 0}).r[0];
    FluxM3 const expected{f, p, q, r};
    auto const l2 = outgoingM2Slab(1, f, p, -1);
    auto const r2 = outgoingM2Slab(1, f, p, 1);
    auto const l3 = outgoingM3Slab(1, f, p, q, -1);
    auto const r3 = outgoingM3Slab(1, f, p, q, 1);
    for (int i = 0; i < 4; ++i) {
        if (i < 3) {
            EXPECT_NEAR(l2[i] + r2[i], expected[i], 1e-10);
        }
        EXPECT_NEAR(l3[i] + r3[i], expected[i], 1e-10);
    }
}

}    // namespace
