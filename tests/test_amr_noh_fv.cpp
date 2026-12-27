#include <algorithm>
#include <cmath>
#include <stdexcept>

#include <gtest/gtest.h>

#include "amr_noh_fv.hpp"

namespace amr::noh {
namespace {

struct NohFV : testing::Test {
    Options::Amr saved = globalOptions.amr;

    void SetUp() override {
        globalOptions.amr = Options::Amr{};
    }

    void TearDown() override {
        globalOptions.amr = saved;
    }
};

TEST_F(NohFV, FirstWallImpulseIsTheMirroredRiemannFlux) {
    Mesh mesh(16, {{0, {{0}, {16}}}});
    auto const inlet = reference::nohWallInflow<State>();
    std::ranges::fill(mesh.cells.front(), inlet);
    auto mirror = inlet;
    mirror[0] *= -1;
    auto const flux = solveRiemannProblem(mirror, inlet, 0);
    History h;
    Stepper step(mesh, 1);
    double const dt = step.advance(h, 1.);
    EXPECT_GT(flux[0], inlet.getPressure());
    EXPECT_EQ(h.wall[0], dt * flux[0]);
    EXPECT_EQ(h.wall[1], 0.);
    EXPECT_EQ(h.wall[2], 0.);
    EXPECT_EQ(h.wall[3], 0.);
    auto const imposed = inlet.flux(0);
    for (size_t f = 0; f < h.inlet.size(); ++f) {
        EXPECT_EQ(h.inlet[f], dt * imposed[f]);
    }
    EXPECT_EQ(mesh.cells[0][0][0], std::fma(dt * 16, flux[0] - imposed[0], inlet[0]));
    EXPECT_EQ(mesh.cells[0].back(), inlet);
}

TEST_F(NohFV, RejectedStagesDoNotAccumulateImpulseOrSamples) {
    // A cold stationary interior gives a long first CFL step compared with
    // the imposed supersonic inflow. Two retries trigger the MC fallback.
    auto const cold = reference::gas<State>(1, 0, 0, 1.e-4);
    Uniform grid(reference::Domain("noh_wall", 4));
    std::ranges::fill(grid.cells, cold);
    Mesh mesh(4, {{0, {{0}, {2}}}, {0, {{2}, {4}}}});
    for (auto& patch : mesh.cells) {
        std::ranges::fill(patch, cold);
    }
    Stepper step(mesh, 2);
    History h;
    double const dt = grid.advance(0, 1., 2);
    ASSERT_EQ(grid.retries, 2u);
    EXPECT_EQ(dt, step.advance(h, 1.));
    EXPECT_EQ(h.retries, grid.retries);
    EXPECT_EQ(h.cycle, 1);
    EXPECT_EQ(h.samples, 8u);
    EXPECT_EQ(h.updates, 4u);
    EXPECT_EQ(h.wall[0], grid.balance.wallImpulse);
    EXPECT_EQ(h.inlet[0], grid.balance.inletMomentum);
    EXPECT_EQ(h.inlet[2], -dt);
    for (size_t i = 0; i < grid.cells.size(); ++i) {
        EXPECT_EQ(mesh.cells[i / 2][i % 2], grid.cells[i]);
    }
}

TEST_F(NohFV, SplitUniformMatchesEveryAcceptedStep) {
    // The shock crosses both artificial cuts. Limiting at patch endpoints
    // as if they were physical ones changes the solution at order two.
    for (int const order : {1, 2}) {
        Mesh mesh(32, {{0, {{0}, {2}}}, {0, {{2}, {5}}}, {0, {{5}, {32}}}});
        Uniform referenceGrid(reference::Domain("noh_wall", mesh.width));
        for (auto& patch : mesh.cells) {
            std::ranges::fill(patch, reference::nohWallInflow<State>());
        }
        History history;
        Stepper step(mesh, order);
        while (history.time < 0.6) {
            double const remaining = 0.6 - history.time;
            double const dt = referenceGrid.advance(history.time, remaining, order);
            ASSERT_EQ(dt, step.advance(history, remaining));
            size_t j = 0;
            for (auto const& patch : mesh.cells) {
                for (auto const& u : patch) {
                    ASSERT_EQ(u, referenceGrid.cells[j++]);
                }
            }
            ASSERT_EQ(j, referenceGrid.cells.size());
            auto const& b = referenceGrid.balance;
            EXPECT_EQ(history.wall[0], b.wallImpulse);
            EXPECT_EQ(history.inlet[0], b.inletMomentum);
            EXPECT_EQ(history.samples, b.samples);
            EXPECT_EQ(history.tauUses, b.tauUses);
            EXPECT_EQ(history.updates * order, history.samples);
            EXPECT_EQ(history.retries, referenceGrid.retries);
        }
        EXPECT_GT(history.tauUses, 0u);
        EXPECT_NEAR(history.wall[0], 0.6 * reference::nohWallPost<State>().getPressure(), 0.04);
    }
}

TEST_F(NohFV, LinearProfileAtBothRefinementTransitions) {
    // The MC half-slope must be exactly half a cell's variation for
    // either orientation of the two-to-one change in width.
    for (auto const h : {1., 2.}) {
        for (bool const coarseOnLeft : {false, true}) {
            double const dl = coarseOnLeft ? 3 - h : h;
            double const dr = coarseOnLeft ? h : 3 - h;
            auto const q = [](double x) {
                return Uniform::primitives(reference::gas<State>(4 + x, 0, 0, 1));
            };
            auto const faces = Uniform::reconstruct(q(-0.5 * (dl + h)), q(0),
                q(0.5 * (h + dr)), 0, h / (dl + 2 * h + dr));
            EXPECT_DOUBLE_EQ(faces.lo.getDensity(), 4 - 0.5 * h);
            EXPECT_DOUBLE_EQ(faces.hi.getDensity(), 4 + 0.5 * h);
        }
    }
}

TEST_F(NohFV, CoarseFineBudgetsAndOrderGuard) {
    globalOptions.amr.levels = 1;
    for (int const order : {1, 2}) {
        Mesh mesh(32, {{1, {{0}, {8}}}, {0, {{4}, {32}}}});
        for (auto& patch : mesh.cells) {
            std::ranges::fill(patch, reference::nohWallInflow<State>());
        }
        EXPECT_THROW(Stepper(mesh, 0), std::invalid_argument);
        EXPECT_THROW(Stepper(mesh, 3), std::invalid_argument);
        auto const start = totals(mesh);
        Stepper step(mesh, order);
        History h;
        while (h.time < 0.6) {
            step.advance(h, 0.6 - h.time);
        }
        auto const end = totals(mesh);
        for (size_t k = 0; k < end.size(); ++k) {
            EXPECT_NEAR(end[k] - start[k], h.wall[k] - h.inlet[k], 2e-14);
        }
        EXPECT_EQ(h.wall[2], 0);
        EXPECT_EQ(h.wall[3], 0);
        EXPECT_NEAR(h.inlet[2], -0.6, 2e-14);
        EXPECT_EQ(h.updates, 36u * h.cycle);
        EXPECT_EQ(h.samples, order * h.updates);
        EXPECT_GT(mesh.cells[1].front().getPressure(), 1.);
    }
}

}    // namespace
}    // namespace amr::noh
