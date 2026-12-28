#include <algorithm>
#include <bit>
#include <cmath>
#include <cstdint>
#include <optional>
#include <utility>

#include <gtest/gtest.h>

#include "amr_noh_fv.hpp"

namespace amr::noh {
namespace {

class AcousticFV : public testing::Test {
    Options::Amr const saved = globalOptions.amr;

protected:
    void SetUp() override {
        globalOptions.amr = {};
        globalOptions.amr.layout = "octree";
        globalOptions.amr.threshold = 0.5;
    }
    void TearDown() override { globalOptions.amr = saved; }
};

TEST_F(AcousticFV, PeriodicReferenceEveryAcceptedStep) {
    // In particular compare the two seam-adjacent cells before one
    // period has elapsed. At t=1 the two directions coincide again.
    for (auto problem : {Problem::left, Problem::right, Problem::standing}) {
        for (int order : {1, 2}) {
            for (auto layout : {"patch", "octree"}) {
                globalOptions.amr.layout = layout;
                auto mesh = initial(32, problem);
                Uniform grid(reference::Domain(name(problem), mesh.width));
                Stepper step(mesh, order);
                History h;
                while (h.time < 1.) {
                    double const remaining = 1. - h.time;
                    double const dt = grid.advance(h.time, remaining, order);
                    ASSERT_EQ(step.advance(h, remaining), dt);
                    for (std::size_t p = 0; p < mesh.layout.size(); ++p) {
                        auto const& box = mesh.layout[p].box;
                        for (int i = 0; i < box.volume(); ++i) {
                            auto const& actual = mesh.cells[p][i];
                            auto const& ref = grid.cells[box.lowerBound(0) + i];
                            for (int f = 0; f < State::fieldCount(); ++f)
                                ASSERT_EQ(std::bit_cast<std::uint64_t>(actual[f]),
                                    std::bit_cast<std::uint64_t>(ref[f]))
                                    << name(problem) << " order " << order << " step " << h.cycle;
                        }
                    }
                }
                EXPECT_EQ(h.wall, Integral{});
                EXPECT_EQ(h.inlet, Integral{});
                EXPECT_EQ(h.samples, grid.balance.samples);
                EXPECT_EQ(h.tauUses, grid.balance.tauUses);
                EXPECT_EQ(h.retries, grid.retries);
            }
        }
    }
}

TEST_F(AcousticFV, CoarseFineSeamAndBudget) {
    auto& a = globalOptions.amr;
    a.levels = 1;
    for (int ratio : {2, 3}) {
        a.ratio = ratio;
        for (bool fineAtLeft : {true, false}) {
            Layout layout = fineAtLeft ? Layout{{1, {{0}, {4 * ratio}}}, {0, {{4}, {16}}}} :
                Layout{{0, {{0}, {12}}}, {1, {{12 * ratio}, {16 * ratio}}}};
            Mesh mesh(16, std::move(layout), Problem::right);
            int seam = 0;
            for (auto const& face : mesh.plan.interfaces) {
                if (face.left.patch == 1 && face.right.patch == 0) {
                    ++seam;
                    ASSERT_GE(face.half, 0);
                    EXPECT_EQ(face.right.index, 0);
                    EXPECT_EQ(face.left.index, int(mesh.cells[1].size()) - 1);
                }
            }
            ASSERT_EQ(seam, 1);
            for (int p = 0; p < 2; ++p) {
                auto const& [level, box] = mesh.layout[p];
                reference::Domain const d(name(mesh.problem), 16 * refinementPower(level));
                for (int i = 0; i < box.volume(); ++i)
                    mesh.cells[p][i] = reference::profile<State>(d, box.lowerBound(0) + i, 0);
            }
            auto const before = totals(mesh);
            History h;
            Stepper step(mesh, 2);
            while (h.time < 0.25) step.advance(h, 0.25 - h.time);
            auto const after = totals(mesh);
            for (int f = 0; f < 4; ++f) EXPECT_NEAR(before[f], after[f], 1.e-14);
            EXPECT_EQ(h.wall, Integral{});
            EXPECT_EQ(h.inlet, Integral{});
            EXPECT_LT(mesh.cells.front().front()[2], 1. - 0.8e-6);
            EXPECT_LT(mesh.cells.back().back()[2], 1. - 0.8e-6);
        }
    }
}

TEST_F(AcousticFV, CrestWrapsAndRefinementReducesError) {
    auto& a = globalOptions.amr;
    a.levels = 2;
    for (int order : {1, 2}) {
        a.layout = order == 2 ? "octree" : "patch";
        double last = 1.;
        for (int width : {64, 128, 256}) {
            auto mesh = initial(width, Problem::right);
            std::optional<Stepper> step;
            History h;
            bool wrapped = false;
            while (h.time < 1.) {
                if (!step) step.emplace(mesh, order);
                step->advance(h, 1. - h.time);
                if (h.cycle % a.regridInterval == 0) {
                    auto const old = h.regrids;
                    adapt(mesh, h);
                    if (old != h.regrids) step.reset();
                    if (h.time > 0.7 && h.time < 0.8) {
                        int ends = 0;
                        for (auto const& [level, box] : mesh.layout) {
                            if (level == 2) {
                                ends += box.lowerBound(0) == 0;
                                ends += box.upperBound(0) == width * 4;
                            }
                        }
                        wrapped |= ends == 2;
                    }
                }
            }
            EXPECT_TRUE(wrapped);
            EXPECT_GT(h.refined, 0u);
            EXPECT_GT(h.coarsened, 0u);
            double error = 0;
            for (std::size_t p = 0; p < mesh.layout.size(); ++p) {
                auto const& [level, box] = mesh.layout[p];
                reference::Domain const d(name(mesh.problem), width * refinementPower(level));
                for (int i = 0; i < box.volume(); ++i) {
                    auto const ref = reference::profile<State>(d, box.lowerBound(0) + i, 0, 1.);
                    error += d.dx * std::abs(mesh.cells[p][i][2] - ref[2]);
                }
            }
            EXPECT_LT(error, last);
            last = error;
        }
    }
}

}    // namespace
}    // namespace amr::noh
