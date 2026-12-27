// Check rigid AMR motion in physical coordinates and across refinement levels.
#include <array>
#include <cfenv>
#include <cmath>
#include <experimental/simd>
#include <limits>
#include <numbers>
#include <stdexcept>

#include <gtest/gtest.h>

#include "amr_frame.hpp"
#include "amr_motion.hpp"

namespace {

using Vec = AmrFrame::Vector;

void expectVector(Vec const& actual, Vec const& expected) {
    for (int d = 0; d < 3; ++d) {
        EXPECT_NEAR(actual[d], expected[d], 4e-15) << "component " << d;
    }
}

TEST(AmrRotation, ZeroRateAndInitialTimeHaveDifferentVelocities) {
    Options::Grid grid{.boxLength = 4};
    Vec const point{3, 2, 2};
    AmrFrame const fixed(9, grid);
    EXPECT_EQ(fixed.toInertialPosition(point), point);
    EXPECT_EQ(fixed.meshVelocity(point), Vec{});
    grid.omega = {1, -2, 3};
    AmrFrame const initial(0, grid);
    EXPECT_EQ(initial.toInertialPosition(point), point);
    expectVector(initial.meshVelocity(point), {0, 3, 2});
    expectVector(initial.toGridVelocity(point, {}), {0, -3, -2});
}

TEST(AmrRotation, SignedQuarterTurnsAboutBoxCenter) {
    for (double sign : {-1., 1.}) {
        Options::Grid grid{.boxLength = 4};
        grid.omega.z = sign * 2;
        AmrFrame const frame(std::numbers::pi / 4, grid);
        expectVector(frame.toInertialPosition({3, 2, 1}), {2, 2 + sign, 1});
        expectVector(frame.normal(Face<3>(0, 1)), {0, sign, 0});
    }
}

TEST(AmrRotation, ObliqueAxisVelocityAndInverse) {
    Options::Grid grid{.boxLength = 4};
    grid.omega = {1, -2, 2};
    double const t = 0.37;
    double const h = 1e-6;
    AmrFrame const frame(t, grid);
    Vec const onAxis{2.5, 1, 3};
    expectVector(frame.toInertialPosition(onAxis), onAxis);
    expectVector(frame.meshVelocity(onAxis), {});

    Vec const x{3, 1, 2.25};
    Vec const v{0.75, -0.25, 1.125};
    auto const p = frame.toInertialPosition(x);
    auto const w = frame.meshVelocity(p);
    auto const before = AmrFrame(t - h, grid).toInertialPosition(x);
    auto const after = AmrFrame(t + h, grid).toInertialPosition(x);
    for (int d = 0; d < 3; ++d) {
        EXPECT_NEAR((after[d] - before[d]) / (2 * h), w[d], 1e-9);
    }
    expectVector(frame.toGridPosition(p), x);
    expectVector(frame.toGridVector(frame.toInertialVector(v)), v);
    expectVector(frame.toGridVelocity(p, w), {});
    expectVector(frame.toGridVelocity(p, frame.toInertialVelocity(x, v)), v);

    // The rotated basis stays orthonormal and right-handed (unit signed volume).
    auto const a = frame.normal(Face<3>(0, 1));
    auto const b = frame.normal(Face<3>(1, 1));
    auto const c = frame.normal(Face<3>(2, 1));
    for (auto const& n : {a, b, c}) {
        EXPECT_NEAR(std::hypot(n[0], n[1], n[2]), 1, 1e-15);
    }
    expectVector(
        {a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]}, c);
}

TEST(AmrRotation, PatchFaceAndVolumeSpeedsUseGlobalCoordinates) {
    using V = std::experimental::fixed_size_simd<double, 4>;
    Options::Grid const grid{.omega = {-1, 0.5, 0.25}};
    AmrFrame const frame(0.9, grid);
    amr::PatchMotion const patch{grid.omega, {4, 6, 2}};
    Box<3, int> const box({3, 4, 8});
    double const h = 1. / 16;
    amr::CellMotion<V, 3> const cell(patch, box, box.flatten({1, 2, 3}), h);
    for (int d = 0; d < 3; ++d) {
        Face<3> const face(d, 1);
        auto const outward = frame.normal(face);
        expectVector(frame.normal(face.flip()), {-outward[0], -outward[1], -outward[2]});
        for (int q = 0; q < 16; ++q) {
            int const node = dgLobattoFaceIndex<3, 3>(face, q);
            auto const xi = getQuadraturePoint<double, 3, 3, Quadrature::gaussLobatto>(node);
            for (int lane = 0; lane < 4; ++lane) {
                Vec point{5.5, 8.5, 5.5 + lane};
                for (int k = 0; k < 3; ++k) {
                    point[k] = (point[k] + 0.5 * xi[k]) * h;
                }
                auto const velocity = frame.meshVelocity(frame.toInertialPosition(point));
                double const speed = frame.toGridVector(velocity)[d];
                EXPECT_NEAR(cell.speed<false>(d, node)[lane], speed, 1e-15);
                EXPECT_NEAR(cell.speed<true>(d, q)[lane], speed, 1e-15);
                EXPECT_NEAR(cell.speed<true>(d, q + 48)[lane], speed, 1e-15);
            }
        }
    }
}

TEST(AmrRotation, AderRotationWeightsBothSpatialFluxesAndTemporalModes) {
    amr::RotationProfile<3> profile;
    for (int t = 0; t < 4; ++t) {
        profile.factor[t] = 2 + getQuadraturePoint<double, 1, 3, Quadrature::gaussLobatto>(t)[0];
    }
    profile.project();
    // Multiplication by 2 + z followed by projection onto P0, P1, P2.
    std::array<Vec, 3> const expected{{{2, 1. / 3, 0}, {1, 2, 2. / 5}, {0, 2. / 3, 2}}};
    for (int i = 0; i < 3; ++i) {
        expectVector(std::to_array(profile.product[i]), expected[i]);
    }
    Box<3, int> const box({2, 2, 2});
    amr::PatchMotion const patch{{0, 0, 1}, {}};
    amr::CellMotion<double, 3> const cell(patch, box, 0, 0.5, {.profile = &profile});
    for (int t = 0; t < 4; ++t) {
        // At the lower y corner the base x speed is 1/2.
        double const z = getQuadraturePoint<double, 1, 3, Quadrature::gaussLobatto>(t)[0];
        EXPECT_NEAR(cell.speed<false>(0, t * 64), 0.5 * (2 + z), 1e-15);
        EXPECT_NEAR(cell.speed<true>(0, t * 16), 0.5 * (2 + z), 1e-15);
    }
}

TEST(AmrRotation, CellSourceUsesTheOriginalRotationAndMomentum) {
    Box<3, int> const box({2, 2, 2});
    amr::PatchMotion patch{{0, 0, 1}, {}};
    amr::CellMotion<double, 2> const cell(patch, box, 0, .5);
    patch.omega.z = 2;
    std::array<std::array<double, 1>, 3> momentum{};
    cell.addSource(momentum, 0, 1., 1., 0., 0.);
    EXPECT_EQ(momentum[1][0], -1.);

    momentum[1][0] = 1;
    cell.addSource(momentum, 0, 1., momentum[0][0], momentum[1][0], momentum[2][0]);
    EXPECT_EQ(momentum[0][0], 1.);
    EXPECT_EQ(momentum[1][0], 1.);
}

TEST(AmrRotation, MeshVelocityRemainsFiniteAtLargeExpansionRates) {
    Options::Grid grid{};
    grid.boxLength = 4.;
    grid.scale = {.initial = 0x1p-36, .rate = 0x1p1010};
    AmrFrame const frame(0., grid);
    EXPECT_EQ(frame.meshVelocity({2., 2., 2.}), Vec{});
    EXPECT_EQ(frame.meshVelocity({2. + 0x1p-36, 2., 2.}), (Vec{0x1p1010, 0., 0.}));
}

TEST(AmrRotation, GridVelocityRetainsOffsetsBelowAnInertialPositionUlp) {
    Options::Grid const grid{.omega = {0., 0., 0x1p64}, .scale = {.initial = 0x1p-64, .rate = 1.}};
    AmrFrame const frame(0., grid);
    // The inertial position rounds to the center. Expansion and spin each
    // give a quarter unit of speed from the original grid displacement.
    Vec const q{.75, .5, .5};
    EXPECT_EQ(frame.toInertialPosition(q), (Vec{.5, .5, .5}));
    EXPECT_EQ(frame.toInertialVelocity(q, {}), (Vec{.25, .25, 0.}));
}

TEST(AmrRotation, FiniteVelocitiesSurviveOverflowingIntermediateFrameSpeed) {
    Options::Grid const grid{.scale = {.initial = 4., .rate = 0x1.8p1023}};
    AmrFrame const frame(0., grid);
    Vec const q{.25, .75, .5};
    auto const x = frame.toInertialPosition(q);
    // The peculiar speed is 2^1024, opposed by a mesh speed of 3 * 2^1020.
    Vec const gridSpeed{0x1p1022, -0x1p1022, 1.};
    Vec const physical{0x1.ap1023, -0x1.ap1023, 4.};
    std::feclearexcept(FE_OVERFLOW | FE_INVALID);
    auto const forward = frame.toInertialVelocity(q, gridSpeed);
    auto const inverse = frame.toGridVelocity(x, physical);
    EXPECT_EQ(std::fetestexcept(FE_OVERFLOW | FE_INVALID), 0);
    EXPECT_EQ(forward, physical);
    EXPECT_EQ(inverse, gridSpeed);
}

TEST(AmrRotation, RejectInvalidFrame) {
    Options::Grid grid{};
    double const inf = std::numeric_limits<double>::infinity();
    EXPECT_THROW(AmrFrame(inf, grid), std::invalid_argument);
    for (double length : {-1., 0., inf}) {
        grid.boxLength = length;
        EXPECT_THROW(AmrFrame(0, grid), std::invalid_argument);
    }
    grid.boxLength = std::numeric_limits<double>::max();
    grid.omega.y = 0.5;
    EXPECT_THROW(AmrFrame(1, grid), std::invalid_argument);
    grid.boxLength = 4;
    for (double rate :
        {inf, std::numeric_limits<double>::quiet_NaN(), std::numeric_limits<double>::max()}) {
        grid.omega.y = rate;
        EXPECT_THROW(AmrFrame(0, grid), std::invalid_argument);
    }
}

}    // namespace
