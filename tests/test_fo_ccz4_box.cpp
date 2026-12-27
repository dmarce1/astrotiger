#include <array>
#include <limits>
#include <stdexcept>

#include <gtest/gtest.h>

#include "fo_ccz4_dg.hpp"
#include "valencia_coupled.hpp"

namespace fo_ccz4 {
namespace {

TEST(FoCcz4Box, PhysicalCoordinatesWeightsGradientsAndElementHook) {
    using Grid = Dg<2, 3>;
    EXPECT_THROW(Grid(2, {}, Box{0, false}), std::invalid_argument);
    EXPECT_THROW(Grid(2, {}, Box{std::numeric_limits<double>::infinity()}), std::invalid_argument);
    Grid grid(2, {}, {4, false});
    int calls = 0;
    grid.initialize([](auto const &x) {
        auto u = minkowski();
        u[beta] = x[0] / 4;
        u[beta + 1] = x[1] / 2;
        return u;
    }, [&](auto &nodes) {
        ++calls;
        for (auto &u : nodes) {
            u[logAlpha] = u[beta] - u[beta + 1];
        }
    });
    EXPECT_EQ(calls, 4);
    double volume = 0, moment = 0;
    grid.forEachNodeWithGradient<beta>(
        [&](auto const &x, State const &u, double w, Gradient const &du, double div) {
            EXPECT_GE(x[0], 0);
            EXPECT_LE(x[0], 4);
            EXPECT_EQ(x[2], 0);
            EXPECT_DOUBLE_EQ(u[logAlpha], x[0] / 4 - x[1] / 2);
            EXPECT_NEAR(du[0][logAlpha], 0.25, 1e-14);
            EXPECT_NEAR(du[1][logAlpha], -0.5, 1e-14);
            EXPECT_NEAR(div, 0.75, 1e-14);
            volume += w;
            moment += w * x[0] * x[1];
        });
    EXPECT_NEAR(volume, 16, 1e-13);
    EXPECT_NEAR(moment, 64, 1e-12);
}

TEST(FoCcz4Box, FiniteVolumeAdmitsOnlyPhysicalBoundaryFlux) {
    valencia::Parameters const p{.fixedMetric = true};
    valencia::Dg<1, 1> grid(4, p, {8, false});
    auto const g = minkowski();
    auto const left = valencia::fromPrimitive(g, {1, {}, 1}, p.gamma);
    auto const right = valencia::fromPrimitive(g, {0.125, {}, 0.1}, p.gamma);
    grid.initialize([&](auto const &x) { return valencia::State{g, x[0] < 4 ? left : right}; });
    double const dt = grid.stableStep(0.25);
    EXPECT_DOUBLE_EQ(dt, 0.5);
    grid.step(dt);
    double momentum = 0;
    grid.forEachNode([&](auto const &x, valencia::State const &u, double w) {
        if (x[0] == 1 || x[0] == 7) {
            EXPECT_EQ(u.fluid, x[0] == 1 ? left : right);
        }
        momentum += w * u.fluid[0];
    });
    EXPECT_NEAR(momentum, dt * (1 - 0.1), 1e-13);
}

TEST(FoCcz4Box, OpenSubcellsScaleWithWidthAndDoNotMarkOppositeEnd) {
    valencia::Parameters const p{.fixedMetric = true};
    auto const g = minkowski();
    auto const left = valencia::fromPrimitive(g, {1, {}, 1}, p.gamma);
    auto const right = valencia::fromPrimitive(g, {0.125, {}, 0.1}, p.gamma);
    auto evolve = [&](double length) {
        valencia::Dg<1, 3> grid(8, p, {length, false});
        int node = 0;
        grid.initialize([&](auto const &) {
            return valencia::State{g, node++ < 3 ? left : right};
        });
        double const dt = grid.stableStep(0.25);
        grid.step(dt);
        EXPECT_EQ(grid.statistics().limitedCells, 3u);
        grid.step(dt);
        std::array<valencia::Conserved, 24> result;
        node = 0;
        grid.forEachNode([&](auto const &, valencia::State const &u, double) {
            result[node++] = u.fluid;
        });
        return result;
    };
    auto const unit = evolve(1), scaled = evolve(4);
    EXPECT_EQ(unit, scaled);
    EXPECT_GT(scaled[1][0], 0);
}

TEST(FoCcz4Box, AtmosphereChangesIntegrateOverPhysicalVolume) {
    valencia::Parameters const p{.gamma = 2, .fixedMetric = true,
        .atmosphere = {.density = 0.01, .pressure = 0.02}};
    valencia::Dg<2, 3> grid(2, p, {4, false});
    auto const g = minkowski();
    auto const low = valencia::fromPrimitive(g, {0.001, {}, 0.002}, p.gamma);
    grid.initialize([&](auto const &) { return valencia::State{g, low}; });
    auto const &stats = grid.statistics();
    EXPECT_EQ(stats.atmosphereResets, 36u);
    EXPECT_NEAR(stats.massChange, 16 * (0.01 - 0.001), 1e-14);
    EXPECT_NEAR(stats.energyChange, 16 * (0.02 - 0.002), 1e-14);
}

} // namespace
} // namespace fo_ccz4

