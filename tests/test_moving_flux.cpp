// Check Euler transport across a moving face in the original conserved variables.
#include <array>
#include <cstddef>
#include <experimental/simd>

#include <gtest/gtest.h>

#include "euler_state.hpp"

namespace {

using Gas = EulerStateHLLC<double, 3>;

// The same linear boost acts on a conserved state and on its flux.
Gas boost(Gas u, int dim, double speed) {
    u.setEnergy(u.getEnergy() + speed * (u[dim] + 0.5 * speed * u.getDensity()));
    u[dim] += speed * u.getDensity();
    return u;
}

TEST(MovingFlux, HllcAgreesWithFaceFrameSolve) {
    // Sample both outer states and both sides of the contact in one pack.
    using V = std::experimental::fixed_size_simd<double, 4>;
    constexpr std::array speeds{-3., -0.375, 0.375, 3.};
    V const w(speeds.data(), std::experimental::element_aligned);
    Gas const left({0.25, -0.125, 0.25, 1, 1.75, 1});
    Gas const right({-0.25, 0.5, 0.125, 2, 1.5, 1.25});
    EulerStateHLLC<V, 3> l, r;
    for (int f = 0; f < Gas::kFields; ++f) {
        l[f] = V(left[f]);
        r[f] = V(right[f]);
    }
    for (int dim = 0; dim < 3; ++dim) {
        auto const flux = solveRiemannProblem(l, r, dim, false, w);
        auto const volume = l.movingFlux(dim, w);
        auto const fixed = left.flux(dim);
        for (std::size_t i = 0; i < speeds.size(); ++i) {
            double const s = speeds[i];
            auto const local =
                solveRiemannProblem(boost(left, dim, -s), boost(right, dim, -s), dim);
            auto const expected = boost(local, dim, s);
            for (int f = 0; f < Gas::kFields; ++f) {
                EXPECT_NEAR(flux[f][i], expected[f], 3e-14);
                EXPECT_NEAR(volume[f][i], fixed[f] - s * left[f], 2e-15);
            }
        }
    }
}

TEST(MovingFlux, SupersonicPackSelectsUpwindStatePerLane) {
    using V = std::experimental::fixed_size_simd<double, 4>;
    constexpr std::array speeds{-4., 4., 8., -8.};
    V const w(speeds.data(), std::experimental::element_aligned);
    Gas const left({0.25, -0.125, 0.25, 1, 1.75, 1});
    Gas const right({-0.25, 0.5, 0.125, 2, 1.5, 1.25});
    EulerStateHLLC<V, 3> l, r;
    for (int f = 0; f < Gas::kFields; ++f) {
        l[f] = V(left[f]);
        r[f] = V(right[f]);
    }
    for (int dim = 0; dim < 3; ++dim) {
        auto const flux = solveRiemannProblem(l, r, dim, true, w);
        for (std::size_t i = 0; i < speeds.size(); ++i) {
            auto const& donor = speeds[i] < 0 ? left : right;
            auto const expected = donor.movingFlux(dim, speeds[i]);
            for (int f = 0; f < Gas::kFields; ++f) {
                EXPECT_EQ(flux[f][i], expected[f]);
            }
        }
    }
}

TEST(MovingFlux, ComovingContactTransmitsPressureAndWorkOnly) {
    Gas const left({1., 0., 0., 2., 1.75, 1.});
    Gas const right({0., -0.5, 0., 0.5, 1.75, 2.});
    double const w = -0.75;
    auto const flux = solveRiemannProblem(boost(left, 2, w), boost(right, 2, w), 2, false, w);
    Gas const expected({0., 0., 1., 0., w, 0.});
    for (int f = 0; f < Gas::kFields; ++f) {
        EXPECT_NEAR(flux[f], expected[f], 1e-15);
    }
}

TEST(MovingFlux, FaceMotionPreservesDualEnergyPressureChoice) {
    // The high Mach gas uses tau, even when the face travels with the gas.
    double const w = 1024;
    Gas const gas({w, 0., 0., 1., 0.5 * w * w + 1.5, 3.});
    double const p = gas.getPressure();
    ASSERT_GT(p, 1.0);
    auto const flux = solveRiemannProblem(gas, gas, 0, false, w);
    EXPECT_DOUBLE_EQ(flux.getMomentum(0), p);
    EXPECT_DOUBLE_EQ(flux.getEnergy(), p * w);
}

}    // namespace
