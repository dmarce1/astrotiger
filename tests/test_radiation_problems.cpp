#include <array>
#include <cmath>
#include <experimental/simd>
#include <limits>
#include <numbers>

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
    auto const implicitDepth = solveRiemannProblem(rightward, leftward, 0);
    EXPECT_EQ(implicitDepth[0], flux[0]);
    EXPECT_EQ(implicitDepth[1], flux[1]);
    auto const system = rightward.eigenSystem(0);
    EXPECT_DOUBLE_EQ(system.speeds.lower(), -speed);
    EXPECT_DOUBLE_EQ(system.speeds.upper(), speed);
    auto const waves = system.con2char(rightward);
    EXPECT_NEAR(waves[0], 0, 1e-15);
    EXPECT_NEAR(waves[1], 1, 1e-15);
    auto const state = system.char2con({2, 1});
    EXPECT_DOUBLE_EQ(state[0], -speed);
    EXPECT_DOUBLE_EQ(state[1], 3);
    auto const outgoing = solveRiemannProblem(leftward, rightward, 0, 0.0);
    EXPECT_NEAR(outgoing[0], 0, 1e-15);
    EXPECT_NEAR(outgoing[1], 0, 1e-15);
}

TEST(RadiationProblems, P1PreservesSubnormalFlux) {
    using State = problems::P1State<double, 1>;
    constexpr double d = std::numeric_limits<double>::denorm_min();
    State const tiny({d, 3 * d});
    auto const flux = solveRiemannProblem(tiny, tiny, 0);
    EXPECT_EQ(flux[0], d);
    EXPECT_EQ(flux[1], d);

    // Packed lanes must choose their scaling independently.
    using V = std::experimental::fixed_size_simd<double, 2>;
    V energy(1e308), momentum(1e308 * State::speed);
    energy[0] = 3 * d;
    momentum[0] = d;
    problems::P1State<V, 1> const mixed({momentum, energy});
    auto const packed = solveRiemannProblem(mixed, mixed, 0);
    EXPECT_EQ(packed[0][0], d);
    EXPECT_EQ(packed[1][0], d);
    EXPECT_DOUBLE_EQ(packed[0][1], 1e308 / 3);
    EXPECT_DOUBLE_EQ(packed[1][1], 1e308 * State::speed);
}

TEST(RadiationProblems, LargeStatesKeepFiniteCharacteristicAndBoundaryFluxes) {
    using State = problems::P1State<double, 1>;
    constexpr double e = 1e308;
    State const ray({State::speed * e, e});
    auto const flux = solveRiemannProblem(ray, ray, 0);
    EXPECT_DOUBLE_EQ(flux[0], e / 3);
    EXPECT_DOUBLE_EQ(flux[1], ray[0]);
    auto const system = ray.eigenSystem(0);
    auto const waves = system.con2char(ray);
    EXPECT_NEAR(waves[0] / e, 0., 1e-15);
    EXPECT_DOUBLE_EQ(waves[1], e);
    auto const jump = system.char2con({-e, e});
    EXPECT_DOUBLE_EQ(jump[0] / e, 2 * State::speed);
    EXPECT_EQ(jump[1], 0.);
    for (int side : {-1, 1}) {
        auto const out = problems::marshakFlux(Moments({side * e, e}), side, 0.);
        EXPECT_DOUBLE_EQ(out[0], e);
        EXPECT_DOUBLE_EQ(out[1], side * e);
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

TEST(RadiationProblems, MarshakVacuumReceivesOnlyTheIncidentBath) {
    for (int side : {-1, 1}) {
        auto const flux = problems::marshakFlux(Moments({0., 0.}), side, 4.);
        EXPECT_DOUBLE_EQ(flux[0], 2. / 3);
        EXPECT_DOUBLE_EQ(flux[1], -side);
    }
}

TEST(RadiationProblems, StiffStationaryExchangePreservesSmallPositiveRemainders) {
    Moments cold({0., 1e-24});
    double material = 1.;
    stationaryExchange(cold, material, {1., 1., 0.}, 1., 1e20);
    EXPECT_DOUBLE_EQ(material, 2.0001e-20);
    EXPECT_DOUBLE_EQ(cold.getEnergy(), 1.0001e-20);

    Moments beam({1e200, 1e200});
    material = 1e200;
    stationaryExchange(beam, material, {1e200, 1e200, 0.}, 1e200, 1.);
    EXPECT_DOUBLE_EQ(beam.getFlux(0), 1e-200);
    EXPECT_EQ(beam.getEnergy(), material);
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
