#include <algorithm>
#include <bit>
#include <cmath>
#include <cstdint>
#include <optional>

#include <gtest/gtest.h>

#include "amr_noh_fv.hpp"

namespace amr::noh {
namespace {

struct AirTubeFV : testing::Test {
    Options::Amr const saved = globalOptions.amr;
    void SetUp() override {
        globalOptions.amr = {};
        globalOptions.amr.layout = "octree";
    }
    void TearDown() override { globalOptions.amr = saved; }
};

TEST_F(AirTubeFV, EinfeldtFan) {
    // Carrillo et al., arXiv:2007.01416, Eq. (5.11) and Fig. 11.
    // In a centered expansion c* = sqrt(0.56) - 0.4 and u* = 0.
    EXPECT_DOUBLE_EQ(Air::kGamma, 1.4);
    reference::Tube<Air> const fan(true);
    EXPECT_NEAR(fan.sample(0.)[2], 0.02185211820681284, 1.e-14);
    EXPECT_NEAR(fan.pStar, 0.001893873420054764, 1.e-15);
    EXPECT_DOUBLE_EQ(fan.uStar, 0.);
    EXPECT_NEAR(fan.x0 - 0.15 * fan.aStar, 0.44775027839678, 1.e-13);
    EXPECT_NEAR(fan.x0 + 0.15 * (fan.u0 - fan.a0), 0.08775027839678, 1.e-13);
}

TEST_F(AirTubeFV, PureVelocityAndPressureJumpsTagBothSides) {
    auto& a = globalOptions.amr;
    a.levels = 2;
    for (int ratio : {2, 3}) {
        a.ratio = ratio;
        for (bool expansion : {false, true}) {
            AirMesh mesh(16, {{0, {{0}, {8}}}, {0, {{8}, {16}}}}, Problem::rarefaction);
            for (int i = 0; i < 2; ++i) {
                auto const u = expansion ? reference::gas<Air>(1, i ? 2 : -2, 0, 0.4) :
                    reference::gas<Air>(1, 0, 0, i ? 100 : 0.01);
                std::ranges::fill(mesh.cells[i], u);
            }
            auto const before = totals(mesh);
            History h;
            adapt(mesh, h);
            ASSERT_GT(h.refined, 0u);
            for (int side : {-1, 0}) {
                int const cell = 8 * ratio + side;
                EXPECT_TRUE(std::ranges::any_of(mesh.layout, [&](auto const& leaf) {
                    return leaf.level == 1 && leaf.box.lowerBound(0) <= cell && leaf.box.upperBound(0) > cell;
                }));
            }
            auto const after = totals(mesh);
            for (int k = 0; k < 4; ++k) EXPECT_NEAR(after[k], before[k], 1.e-12);
        }
    }
}

TEST_F(AirTubeFV, EveryAcceptedUniformStepMatchesReference) {
    // The 64-cell grid also exercises cut cells at the blast and inflow jumps.
    for (auto const problem : {Problem::rarefaction, Problem::blasts, Problem::shu}) {
        double const end = problem == Problem::shu ? 1.8 : problem == Problem::blasts ? 0.038 : 0.15;
        for (int order : {1, 2}) {
            auto mesh = initial<Air>(64, problem);
            ASSERT_GT(mesh.layout.size(), 1u);
            reference::Domain const d(name(problem), mesh.width);
            reference::Grid<Air> grid(d);
            History h;
            AirStepper step(mesh, order);
            while (h.time < end) {
                double const remaining = end - h.time;
                double const dt = grid.advance(h.time, remaining, order);
                ASSERT_EQ(step.advance(h, remaining), dt);
                for (std::size_t p = 0; p < mesh.layout.size(); ++p) {
                    auto const& box = mesh.layout[p].box;
                    for (int i = 0; i < box.volume(); ++i) {
                        auto const& u = mesh.cells[p][i];
                        auto const& other = grid.cells[box.lowerBound(0) + i];
                        for (int k = 0; k < Air::fieldCount(); ++k)
                            ASSERT_EQ(std::bit_cast<std::uint64_t>(u[k]), std::bit_cast<std::uint64_t>(other[k]))
                                << name(problem) << " order " << order << " cycle " << h.cycle;
                    }
                }
                ASSERT_EQ(h.samples, grid.balance.samples);
                ASSERT_EQ(h.tauUses, grid.balance.tauUses);
                ASSERT_EQ(h.retries, grid.retries);
            }
            EXPECT_NEAR(h.wall[2] - h.inlet[2], grid.balance.mass, 1.e-11);
            EXPECT_NEAR(h.wall[3] - h.inlet[3], grid.balance.energy, 1.e-11);
        }
    }
}

TEST_F(AirTubeFV, AdaptiveFanConverges) {
    auto& a = globalOptions.amr;
    a.levels = 2;
    reference::Tube<Air> const fan(true);
    for (int order : {1, 2}) {
        a.layout = order == 2 ? "octree" : "patch";
        double last = 1.;
        // Relative jumps across a smooth fan scale as dx. Compare at
        // one physical gradient threshold (Teyssier 2002, Eq. 21) so
        // refinement does not switch off as n increases. Anchor at
        // threshold 0.025 on the 192-cell base grid.
        for (int n : {48, 96, 192, 384}) {
            a.threshold = 0.025 * 192 / n;
            auto mesh = initial<Air>(n, Problem::rarefaction);
            std::optional<AirStepper> step;
            History h;
            while (h.time < 0.15) {
                if (!step) step.emplace(mesh, order);
                step->advance(h, 0.15 - h.time);
                if (h.cycle % a.regridInterval == 0) {
                    auto const count = h.regrids;
                    adapt(mesh, h);
                    if (h.regrids != count) step.reset();
                }
            }
            double density = 0.;
            for (std::size_t p = 0; p < mesh.layout.size(); ++p) {
                auto const& [level, box] = mesh.layout[p];
                reference::Domain const d(name(mesh.problem), n * refinementPower(level));
                for (int i = 0; i < box.volume(); ++i) {
                    auto const& u = mesh.cells[p][i];
                    ASSERT_GT(u.getDensity(), 0.);
                    ASSERT_GT(u.getPressure(), 0.);
                    auto const exact = fan.cell(d, box.lowerBound(0) + i, h.time);
                    density += d.dx * std::abs(u[2] - exact[2]);
                }
            }
            EXPECT_LT(density, last);
            last = density;
        }
    }
}

}    // namespace
}    // namespace amr::noh
