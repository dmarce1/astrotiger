#include <array>
#include <cmath>
#include <cstddef>
#include <vector>

#include <gtest/gtest.h>

#include "volume_radiation_dg.hpp"

namespace {

using namespace problems::volume;
namespace p2 = problems::volume::p2;

TEST(WenoVolume, MapsOrdinaryLegendreModesToTheVolumeBasis) {
    Box const full({8, 32, 8}, {1, 4, 1});
    p2::Stage<p2::Pair, true> s(full, nullptr);
    static_assert(sizeof(decltype(s)::Solution) == sizeof(p2::Pair));
    int const i = 1 + 3 * s.box.stride[1] + s.box.stride[2];
    for (int x = -1; x <= 1; ++x)
        for (int y = -1; y <= 1; ++y)
            for (int z = -1; z <= 1; ++z) {
                // The first field is multi-affine so the averages equal the
                // center values. P2 averages on the neighbors are six.
                int const j = i + x + y * s.box.stride[1] + z * s.box.stride[2];
                s.u[j][0] = {128. + 2 * x - 4 * y + 6 * z + 16 * y * z - 20 * z * x + 24 * x * y,
                    256. + 6 * (x * x + 2 * y * y + 3 * z * z)};
            }
    auto const cell = s.reconstruct(i, s.box.index(i));
    p2::Modes const mixed{128, 1, -2, 3, 0, 0, 0, 4, -5, 6};
    p2::Modes pure{256};
    for (int d = 0; d < 3; ++d) {
        auto const line = weno::reconstruct<double, 1, 3>([d](auto const& p) {
            return 256. + 6 * (d + 1) * p[0] * p[0];
        }, 1. / 8);
        pure[4 + d] = line[2];
    }
    for (int k = 0; k < 10; ++k) {
        EXPECT_NEAR(cell[k][0], mixed[k], 5e-13) << k;
        EXPECT_NEAR(cell[k][1], pure[k], 5e-13) << k;
    }
}

TEST(WenoVolume, FullStencilRespectsPhysicalAndAngularBoundaries) {
    Box const beams({4, 16, 4}, {1, 4, 1});
    p2::Stage<p2::Pair, true> pair(beams, nullptr);
    pair.u[0][0] = {1., 2.};
    EXPECT_EQ(pair.stencilMean({-1, 0, -1}), (p2::Pair{2., 1.}));
    pair.u[15 * pair.box.stride[1]][0] = {3., 4.};
    EXPECT_EQ(pair.stencilMean({0, 16, 0}), (p2::Pair{3., 4.}));
    pair.inlet[0] = .25 * p2::cosine;
    EXPECT_EQ(pair.stencilMean({0, -1, 0}), (p2::Pair{.25, 0.}));
    EXPECT_EQ(pair.stencilMean({-1, -1, -1}), (p2::Pair{0., .25}));

    Box const full({4, 4, 4}, {4, 4, 4});
    problems::volume::Setup const sphere("emitting_sphere", 2, 4);
    p2::Stage<M2, true> s(full, &sphere);
    s.u[0][0][0] = 1.;
    EXPECT_EQ(s.stencilMean({-1, 0, 0}), M2{});
    s.u.back()[0] = {1., .1, .2, .3, .4, .05, .06, .3, .08};
    EXPECT_EQ(s.stencilMean({2, 1, 2}), (M2{1., -.1, .2, -.3, .4, -.05, .06, .3, -.08}));
}

TEST(WenoVolume, ReconstructsEachSspStageFromUnmodifiedMeans) {
    // Equal beam intensities, varying only in y, advect with speed cos(pi/4).
    // Three stages reach six cells in either direction. Compare an interior
    // row to an independent 1D GLF finite-volume update with periodic ends.
    Box const full({4, 16, 4}, {1, 4, 1});
    p2::Stage<p2::Pair, true> s(full, nullptr);
    std::array<double, 16> row;
    for (int y = 0; y < 16; ++y)
        row[y] = .7 + .3 * std::cos(.78 * y);
    for (int i = 0; i < s.box.size(); ++i) {
        double const v = row[s.box.index(i)[1]];
        s.u[i][0] = {v, v};
    }
    double const dt = .01;
    auto const start = row;
    for (double const w : {1., .25, 2. / 3}) {
        std::array<double, 16> left, right, flux;
        for (int i = 0; i < 16; ++i) {
            auto const c = weno::reconstruct<double, 1, 3>(
                [&](auto const& p) { return row[(i + 16 + p[0]) % 16]; }, .25);
            left[i] = c[0] - c[1] + c[2];
            right[i] = c[0] + c[1] + c[2];
        }
        for (int i = 0; i < 16; ++i)
            flux[i] = .5 * ((1. + p2::cosine) * right[i] - (1. - p2::cosine) * left[(i + 1) % 16]);
        for (int i = 0; i < 16; ++i)
            row[i] = (1 - w) * start[i] + w * (row[i] - dt / full.h[1] * (flux[i] - flux[(i + 15) % 16]));
    }
    s.advance(dt);
    for (int y = 6; y < 10; ++y)
        for (double const value : s.u[y * s.box.stride[1]][0])
            EXPECT_NEAR(value, row[y], 5.e-14);
}

template <class U>
void checkSphere(int rank) {
    Box const full({4, 4, 4}, {4, 4, 4});
    problems::volume::Setup const sphere("emitting_sphere", rank, 4);
    p2::Stage<U, true> s(full, &sphere);
    long double const net = s.advance(.01);
    ASSERT_GT(net, 0.);
    std::vector<U> field(full.size());
    s.extract(field, full);
    long double sum = 0;
    for (int i = 0; i < full.size(); ++i) {
        EXPECT_TRUE(p2::valid(field[i])) << i;
        auto const pos = full.index(i);
        for (int d = 0; d < 3; ++d) {
            int const j = i + (3 - 2 * pos[d]) * full.stride[d];
            EXPECT_EQ(field[i], mirror(field[j], d));
        }
        sum += field[i][0];
    }
    EXPECT_NEAR(sum, net, 1.e-13);
}

TEST(WenoVolume, SphereEmissionPreservesRealizabilitySymmetryAndBudget) {
    checkSphere<M1>(1);
    checkSphere<M2>(2);
    checkSphere<M3>(3);
}

}    // namespace
