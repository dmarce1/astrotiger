#include <array>
#include <stdexcept>

#include <gtest/gtest.h>

#include "m2_closure.hpp"

namespace {

using radiation::outgoingM2Slab;
using Flux = std::array<double, 3>;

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

}    // namespace
