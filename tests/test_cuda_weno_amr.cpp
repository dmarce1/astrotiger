#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <numbers>
#include <string>
#include <valarray>
#include <vector>

#include <gtest/gtest.h>

#include "amr_hydro.hpp"
#include "cuda_backend.hpp"
#include "cuda_hydro.hpp"
#include "cuda_weno.hpp"
#include "options.hpp"
#include "srhd_problems.hpp"

namespace {

using astro_cuda::Mode;
using astro_cuda::ScopedMode;

struct CudaWenoAmr : testing::Test {
    std::string const previous = globalOptions.hydro.reconstruction;
    int const ratio = globalOptions.amr.ratio;
    bool const parallel = globalOptions.amr.parallel;

    void SetUp() override {
        if (!astro_cuda::available())
            GTEST_SKIP();
        globalOptions.hydro.reconstruction = "weno";
        globalOptions.amr.ratio = 2;
        // ScopedMode applies to the calling thread.
        globalOptions.amr.parallel = false;
    }

    void TearDown() override {
        globalOptions.hydro.reconstruction = previous;
        globalOptions.amr.ratio = ratio;
        globalOptions.amr.parallel = parallel;
    }
};

template <class Mesh>
void checkHierarchy() {
    constexpr int D = Mesh::dimensions;
    constexpr int stages = std::max(1, Mesh::Grid::RungeKutta::stageCount());
    using Region = amr::Region<D>;
    // The outer seam wraps periodically. The intermediate ring supplies
    // fine siblings to the coarse mesh and predicts traces for the core.
    Region const corner(3);
    auto const ring = amr::refine(corner);
    auto const core = ring.shrink(2);
    typename Mesh::Layout layout{{2, amr::refine(core)}};
    for (auto const &box : amr::subtract(Region(4), corner))
        layout.push_back({0, box});
    for (auto const &box : amr::subtract(ring, core))
        layout.push_back({1, box});

    ScopedMode const cpu(Mode::cpu);
    Mesh reference(4, 2);
    reference.reset(layout);
    reference.initialize([](auto const &x) {
        double const phase = 2 * std::numbers::pi * (x[0] - x[1] + (D == 3 ? x[2] : 0.));
        double const rho = 1. + 0.13 * std::sin(phase);
        if constexpr (Mesh::isSrhd) {
            return Mesh::State::fromPrimitive(rho, {0.25, -0.125}, 0.65);
        } else {
            typename Mesh::State u;
            std::array<double, D> momentum;
            momentum.fill(0.125 * rho);
            momentum[1] *= -1;
            u.setDensity(rho);
            u.setMomentum(momentum);
            u.setEnergy(1.5 + 0.5 * D * 0.125 * 0.125 * rho);
            u.setTau(u.entropyTracer(1.5));
            return u;
        }
    });
    auto grid = reference;
    double time = 0;
    for (auto mode : {amr::TimeStepping::synchronized, amr::TimeStepping::subcycle}) {
        bool const local = mode == amr::TimeStepping::subcycle;
        SCOPED_TRACE(local ? "subcycled" : "synchronized");
        int const ticks = local ? 4 : 1;
        int const outer = 2 * D * (D == 2 ? 6 : 36);
        int const inner = 2 * D * (D == 2 ? 4 : 16);
        // Reuse both batches. The second step also exports the integrated
        // mass fluxes used by gravity, including both halves of each mortar.
        for (int step = 0; step < 2; ++step) {
            SCOPED_TRACE(step);
            typename Mesh::Kick kick;
            kick.recordMass = step == 1 && !Mesh::isSrhd;
            std::vector<std::valarray<double>> rho;
            if (kick.recordMass)
                for (size_t p = 0; p < grid.size(); ++p)
                    rho.push_back(grid.state(p)[D][0]);
            double const end = time + (step ? 1.e-4 : 2.e-4);
            auto const blocks = astro_cuda::weno::completedBlocks();
            auto const batches = astro_cuda::hydro::completedBatches();
            auto const mortars = astro_cuda::hydro::completedMortars();
            auto const limits = astro_cuda::hydro::completedLimits();
            ASSERT_EQ(reference.advance(time, end, mode, kick), end - time);
            EXPECT_EQ(astro_cuda::weno::completedBlocks(), blocks);
            EXPECT_EQ(astro_cuda::hydro::completedBatches(), batches);
            {
                ScopedMode const gpu(Mode::gpu);
                ASSERT_EQ(grid.advance(time, end, mode, kick), end - time);
            }
            EXPECT_EQ(grid.lastFineSteps(), ticks);
            EXPECT_GT(astro_cuda::weno::completedBlocks(), blocks);
            EXPECT_EQ(astro_cuda::hydro::completedBatches(), batches + stages * ticks);
            EXPECT_EQ(astro_cuda::hydro::completedMortars(),
                mortars + stages * (local ? 2 * outer + 4 * inner : outer + inner));
            EXPECT_EQ(astro_cuda::hydro::completedLimits(), limits);
            if (kick.recordMass)
                grid.visitMassFluxes([&](amr::Cell l, amr::Cell r, double dl, double dr) {
                    rho[l.patch][l.index] -= dl;
                    rho[r.patch][r.index] += dr;
                });
            for (size_t p = 0; p < grid.size(); ++p) {
                SCOPED_TRACE(p);
                auto const &expected = reference.state(p);
                auto const &actual = grid.state(p);
                for (size_t f = 0; f < actual.size(); ++f)
                    for (size_t m = 0; m < actual[f].size(); ++m)
                        for (size_t i = 0; i < actual[f][m].size(); ++i)
                            ASSERT_NEAR(actual[f][m][i], expected[f][m][i], 3.e-12)
                                << "field " << f << " mode " << m << " cell " << i;
                if (kick.recordMass)
                    EXPECT_LT(std::abs(actual[D][0] - rho[p]).max(), 3.e-13);
            }
            time = end;
        }
    }
}

TEST_F(CudaWenoAmr, RkStagesAndReflux) {
    checkHierarchy<amr::Hydro>();
    checkHierarchy<amr::Hydro3D>();
}

TEST_F(CudaWenoAmr, AderPredictorsAndReflux) {
    checkHierarchy<amr::AderHydro>();
    checkHierarchy<amr::AderHydro3D>();
}

TEST_F(CudaWenoAmr, RelativisticRkStagesAndReflux) {
    checkHierarchy<amr::HydroImpl<amr::Hydro::RK, 2, SRHDStateHLLC>>();
}

}    // namespace
