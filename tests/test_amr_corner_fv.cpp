#include <algorithm>
#include <bit>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <numbers>
#include <optional>

#include <gtest/gtest.h>

#include "amr_corner_fv.hpp"

namespace {
using namespace amr::corner;
namespace ref = problems::literature_hydro;

class CornerFV : public testing::Test {
    Options::Amr saved = globalOptions.amr;

protected:
    void SetUp() override {
        globalOptions.amr = {};
        globalOptions.amr.blockSize = 4;
        globalOptions.amr.layout = "octree";
        globalOptions.amr.threshold = 0.08;
    }

    void TearDown() override { globalOptions.amr = saved; }
};

TEST_F(CornerFV, SplitUniformMatchesEveryAcceptedStep) {
    // The shock crosses cuts in both axes. Both walls and both inflow
    // boundaries intersect patch cuts, including the final short step.
    globalOptions.amr.levels = 0;
    for (int order : {1, 2}) {
        auto mesh = initial(24);
        ASSERT_GT(mesh.layout.size(), 1u);
        auto const& d = mesh.domains.front();
        Uniform grid(d);
        History h;
        Stepper step(mesh, order);
        while (h.time < 0.6) {
            double const remaining = 0.6 - h.time;
            double const dt = grid.advance(h.time, remaining, order);
            ASSERT_EQ(dt, step.advance(h, remaining));
            for (int p = 0; p < int(mesh.layout.size()); ++p) {
                for (int i = 0; i < int(mesh.cells[p].size()); ++i) {
                    auto const x = mesh.point({p, i});
                    auto const& u = mesh.cells[p][i];
                    auto const& v = grid.cells[d.index(x[0], x[1])];
                    for (int f = 0; f < State::fieldCount(); ++f) {
                        ASSERT_EQ(std::bit_cast<std::uint64_t>(u[f]), std::bit_cast<std::uint64_t>(v[f]))
                            << "order " << order << " cycle " << h.cycle << " at " << x[0] << ','
                            << x[1] << " field " << f << " got " << u[f] << " expected " << v[f];
                    }
                }
            }
            EXPECT_EQ(h.samples, grid.balance.samples);
            EXPECT_EQ(h.tauUses, grid.balance.tauUses);
            EXPECT_EQ(h.updates * order, h.samples);
            EXPECT_EQ(h.retries, grid.retries);
            EXPECT_NEAR(-h.inlet[2], grid.balance.mass, 2.e-13);
            EXPECT_NEAR(-h.inlet[3], grid.balance.energy, 2.e-13);
        }
        EXPECT_GT(h.tauUses, 0u);
        EXPECT_EQ(h.wall[2], 0.);
        EXPECT_EQ(h.wall[3], 0.);
        EXPECT_GT(h.wall[0], 0.);
        EXPECT_NEAR(h.wall[0], h.wall[1], 2.e-13);
    }
}

TEST_F(CornerFV, BoundaryStripUsesUnmodifiedEndState) {
    // Even when a boundary cell is alone on its line in a patch, its
    // interior trace must match the uniform physical endpoint exactly.
    Mesh mesh(8, {{0, {{0, 0}, {1, 8}}}, {0, {{1, 0}, {8, 8}}}});
    auto const& d = mesh.domains.front();
    Uniform grid(d);
    // The entropy switch makes conversion through pressure non-invertible.
    auto u = ref::gas<State>(1., 1., 0., 1.e-6);
    u.setEnergy(u.getEnergy() + 1.e-5);
    ASSERT_TRUE(u.useTau(u.energyResidual(1.)));
    std::ranges::fill(grid.cells, u);
    for (int p = 0; p < int(mesh.cells.size()); ++p) {
        for (int i = 0; i < int(mesh.cells[p].size()); ++i) {
            auto const x = mesh.point({p, i});
            mesh.cells[p][i] = grid.cells[d.index(x[0], x[1])];
        }
    }
    Stepper step(mesh, 2);
    History h;
    ASSERT_EQ(step.advance(h, 0.02), grid.advance(0., 0.02, 2));
    for (int i = 0; i < 8; ++i) {
        ASSERT_EQ(mesh.cells[0][i], grid.cells[d.index(0, i)]);
    }
}

TEST_F(CornerFV, RejectedStagesDiscardTrialBudgets) {
    auto mesh = initial(8);
    Uniform grid(mesh.domains.front());
    auto const cold = ref::gas<State>(1, 0, 0, 1.e-4);
    std::ranges::fill(grid.cells, cold);
    for (auto& patch : mesh.cells) std::ranges::fill(patch, cold);
    Stepper step(mesh, 2);
    History h;
    h.initial = totals(mesh);
    double const dt = grid.advance(0., 1., 2);
    ASSERT_GT(grid.retries, 0u);
    ASSERT_EQ(step.advance(h, 1.), dt);
    EXPECT_EQ(h.retries, grid.retries);
    EXPECT_EQ(h.cycle, 1);
    EXPECT_EQ(h.samples, 128u);
    EXPECT_EQ(h.updates, 64u);
    auto const finish = totals(mesh);
    for (std::size_t k = 0; k < finish.size(); ++k) {
        EXPECT_NEAR(finish[k] - h.initial[k], h.wall[k] - h.inlet[k], 2.e-13);
    }
}

TEST_F(CornerFV, TransverseContactAcrossMixedFaces) {
    // A stationary density variation transverse to the velocity reaches
    // each fine face at its own value. A shared coarse-center trace would
    // spuriously mix the fine cells while conserving coarse-face mass.
    globalOptions.amr.levels = 1;
    for (int ratio : {2, 3}) {
        globalOptions.amr.ratio = ratio;
        for (int axis : {0, 1}) {
            amr::Point lo{}, hi{16, 16};
            lo[axis] = 8 * ratio;
            hi[axis] = 8;
            Mesh mesh(16, {{0, {{0, 0}, hi}}, {1, {lo, {16 * ratio, 16 * ratio}}}});
            auto const state = [&](int p, int i) {
                double const dx = mesh.domains[p].dx;
                double const y = (mesh.point({p, i})[1 - axis] + 0.5) * dx;
                return ref::gas<State>(1 + y, axis ? 0. : 1., axis ? 1. : 0., 1.);
            };
            for (int p : {0, 1}) {
                for (int i = 0; i < int(mesh.cells[p].size()); ++i) mesh.cells[p][i] = state(p, i);
            }
            History h;
            Stepper step(mesh, 2);
            step.advance(h, 1.);
            for (int i = 0; i < int(mesh.cells[1].size()); ++i) {
                auto const x = mesh.point({1, i});
                int const cross = x[1 - axis];
                if (x[axis] == lo[axis] && cross >= 4 * ratio && cross < 12 * ratio) {
                    EXPECT_NEAR(mesh.cells[1][i].getDensity(), state(1, i).getDensity(), 2.e-14);
                }
            }
        }
    }
}

TEST_F(CornerFV, RegridsPreserveBoundaryBalance) {
    globalOptions.amr.levels = 1;
    for (int order : {1, 2}) {
        for (int ratio : {2, 3}) {
            auto& opts = globalOptions.amr;
            opts.ratio = ratio;
            opts.layout = order == 2 ? "octree" : "patch";
            Mesh mesh = initial(16);
            History h;
            h.initial = totals(mesh);
            std::optional<Stepper> step;
            constexpr double end = 0.4;
            while (h.time < end) {
                if (!step) step.emplace(mesh, order);
                step->advance(h, end - h.time);
                if (h.cycle % 4 == 0) {
                    auto const count = h.regrids;
                    adapt(mesh, h);
                    if (count != h.regrids) step.reset();
                }
            }
            EXPECT_GT(h.regrids, 0u);
            EXPECT_GT(h.refined, 0u);
            EXPECT_EQ(h.updates * order, h.samples);
            EXPECT_EQ(h.wall[2], 0.);
            EXPECT_EQ(h.wall[3], 0.);
            auto const finish = totals(mesh);
            for (std::size_t k = 0; k < finish.size(); ++k) {
                EXPECT_NEAR(finish[k] - h.initial[k], h.wall[k] - h.inlet[k], 2.e-12);
            }
            if (order == 2) {
                // Each high face admits asinh(1) + pi*t/4 mass per unit time.
                double const exact = 2 * end * std::asinh(1.) + std::numbers::pi * end * end / 4;
                EXPECT_NEAR(-h.inlet[2], exact, 2.e-12);
            }
            for (auto const& patch : mesh.cells) {
                for (auto const& u : patch) {
                    ASSERT_GT(u.getDensity(), 0.);
                    ASSERT_GT(u.getPressure(), 0.);
                    ASSERT_GT(u.getTau(), 0.);
                }
            }
        }
    }
}

}    // namespace
