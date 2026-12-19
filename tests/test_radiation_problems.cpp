#include <array>
#include <cmath>
#include <numbers>
#include <valarray>

#include <gtest/gtest.h>

#include "radiation_problems.hpp"

namespace {

using problems::Moments;

TEST(RadiationProblems, FrontIsDirectedOnlyInsideHotSlab) {
    for (double const x : {0.125, 0.25, 0.75, 0.875}) {
        auto const state = problems::radiationFront(x, 10);
        EXPECT_DOUBLE_EQ(state.getEnergy(), 0.01);
        EXPECT_EQ(state.getFlux(0), 0);
    }
    auto const hot = problems::radiationFront(0.5, 10);
    EXPECT_EQ(hot.getEnergy(), 10);
    EXPECT_EQ(hot.getFlux(0), 9);
}

TEST(RadiationProblems, P1TransmitsEachIncomingCharacteristic) {
    using State = problems::P1State<double, 1>;
    constexpr double speed = 1 / std::numbers::sqrt3;
    State const rightward({speed, 1}), leftward({-2 * speed, 2});
    auto const flux = solveRiemannProblem(rightward, leftward, 0, 0.0);
    EXPECT_NEAR(flux[0], 1, 1e-15);
    EXPECT_NEAR(flux[1], -speed, 1e-15);
    auto const outgoing = solveRiemannProblem(leftward, rightward, 0, 0.0);
    EXPECT_NEAR(outgoing[0], 0, 1e-15);
    EXPECT_NEAR(outgoing[1], 0, 1e-15);
}

TEST(RadiationProblems, LimitPulseRescalesFaceAndInteriorExtremaOnly) {
    RadiationState<std::array<std::valarray<double>, 3>, 1> u;
    u[0][0] = {0.25, 0.25, 0.25};
    u[1][0] = {1., 1., 1.};
    u[0][1] = {1., 0., 0.1};
    u[1][1] = {-1., 0., 0.};
    u[0][2] = {0., 0., 0.};
    u[1][2] = {0., 2., 0.};
    problems::limitPulse(u);
    EXPECT_LT(u[0][1][0], 0.375);
    EXPECT_NEAR(u[0][1][0], 0.375, 1e-8);
    EXPECT_EQ(u[1][1][0], -u[0][1][0]);
    EXPECT_LT(u[1][2][1], 1.5);
    EXPECT_NEAR(u[1][2][1], 1.5, 3e-8);
    EXPECT_EQ(u[0][1][2], 0.1);
    for (int i = 0; i < 3; ++i) {
        EXPECT_EQ(u[0][0][i], 0.25);
        EXPECT_EQ(u[1][0][i], 1.);
    }
}

TEST(RadiationProblems, MarshakBoundaryIncludesOnlyIncomingBathAndOutgoingIntensity) {
    for (int const side : {-1, 1}) {
        auto const balanced = problems::marshakFlux(Moments({0, 4}), side, 4);
        EXPECT_DOUBLE_EQ(balanced[0], 4.0 / 3);
        EXPECT_NEAR(balanced[1], 0, 1e-15);

        auto const incoming = problems::marshakFlux(Moments({-1.0 * side, 1}), side, 4);
        EXPECT_DOUBLE_EQ(incoming[0], 2.0 / 3);
        EXPECT_DOUBLE_EQ(incoming[1], -side);
        auto const outgoing = problems::marshakFlux(Moments({1.0 * side, 1}), side, 0);
        EXPECT_DOUBLE_EQ(outgoing[0], 1);
        EXPECT_DOUBLE_EQ(outgoing[1], side);

        // The two hemispheres of one intensity recover the physical flux.
        Moments const interior({0.7 * side, 1});
        auto const plus = problems::marshakFlux(interior, 1, 0);
        auto const minus = problems::marshakFlux(interior, -1, 0);
        auto const flux = interior.flux(0);
        EXPECT_NEAR(plus[0] + minus[0], flux[0], 1e-15);
        EXPECT_NEAR(plus[1] + minus[1], flux[1], 1e-15);
    }
}

TEST(RadiationProblems, MarshakExchangeConservesEnergyAndDampsFlux) {
    Moments state({0.5, 1});
    double e = 0.25;
    problems::marshakExchange(state, e, 0.01);
    EXPECT_DOUBLE_EQ(state.getEnergy(), 0.75);
    EXPECT_DOUBLE_EQ(e, 0.5);
    EXPECT_DOUBLE_EQ(state.getFlux(0), 0.25);
    problems::marshakExchange(state, e, 1e6);
    EXPECT_DOUBLE_EQ(state.getEnergy() + e, 1.25);
    EXPECT_NEAR(state.getEnergy(), e, 2e-9);
    EXPECT_NEAR(state.getFlux(0), 0, 3e-9);
}

}    // namespace
