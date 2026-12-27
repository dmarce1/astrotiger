#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <stdexcept>

#include <gtest/gtest.h>

#include "mhd_measurements.hpp"
#include "options.hpp"

namespace {

using namespace mhd::literature;

struct LiteratureMHD : testing::Test {
    Options::Hydro const saved = globalOptions.hydro;
    void SetUp() override {
        globalOptions.hydro.gamma = 5. / 3;
        globalOptions.hydro.mhdCleaning = MhdCleaning::ct;
    }
    void TearDown() override {
        globalOptions.hydro = saved;
    }
};

TEST_F(LiteratureMHD, PhysicalStepMustAdvanceTheRestartClock) {
    // At 2^52 the next representable physical time is one unit away.
    constexpr double start = 0x1p52;
    for (auto problem : {Case::fast, Case::loop, Case::vortex}) {
        double const box = length(problem);
        EXPECT_THROW(stepEndTime(start, .25 / box, start + 1, box), std::runtime_error);
        EXPECT_EQ(stepEndTime(start, 1. / box, start + 1, box), start + 1);
        EXPECT_EQ(stepEndTime(1., .25 / box, 2., box), 1.25);
    }
    // Multiplying the rounded computational remainder by 20 misses the target.
    EXPECT_EQ(stepEndTime(0., .11 / 20, .11, length(Case::vortex)), .11);
}

TEST_F(LiteratureMHD, IsodensityVortexTranslatesWithoutChangingTotalPressure) {
    Point const x{0.54, 0.49};
    auto const u = initial(Case::vortex, x);
    EXPECT_NEAR(u.getPressure() + 0.5 * u.magneticSquared(), 1, 3e-15);
    EXPECT_GT(u.getMagnetic(1), 0.1);
    for (double time : {5., 20.}) {
        auto const translated = vortex({x[0] + time / 20, x[1] + time / 20}, time);
        for (int f = 0; f < State::kPsi; ++f)
            EXPECT_NEAR(u[f], translated[f], 4e-15);
    }
}

TEST_F(LiteratureMHD, EigenvectorsSatisfyTheRotatedFluxJacobian) {
    for (auto problem : {Case::fast, Case::slow}) {
        auto const mode = eigenvector(problem);
        auto plus = waveBase(), minus = plus;
        constexpr double epsilon = 1.e-5;
        for (int f = 0; f < State::kPsi; ++f) {
            plus[f] += epsilon * mode[f];
            minus[f] -= epsilon * mode[f];
        }
        auto const fx = plus.flux(0, 0), fy = plus.flux(1, 0);
        auto const gx = minus.flux(0, 0), gy = minus.flux(1, 0);
        for (int f = 0; f < State::kPsi; ++f) {
            double const derivative = (fx[f] - gx[f] + fy[f] - gy[f]) / (2 * root2 * epsilon);
            EXPECT_NEAR(derivative, speed(problem) * mode[f], 3.e-10);
        }
        Harmonic fit;
        for (int i = 0; i < 8; ++i) {
            for (int j = 0; j < 8; ++j) {
                Point const x{(i + 0.5) / 8, (j + 0.5) / 8};
                fit.add(problem, waveMean(problem, x, 0.123, 0.125), x, 0.125, 0.123);
            }
        }
        auto const [ratio, phaseError] = fit.fit();
        EXPECT_NEAR(ratio, 1, 5e-10);
        EXPECT_NEAR(phaseError, 0, 5e-10);
        EXPECT_LT(fit.error, 5e-10);
        EXPECT_LT(std::sqrt(fit.leakage) / amplitude, 1e-9);
    }
}

TEST_F(LiteratureMHD, PrescribedPotentialsMatchPhysicalFieldsOnTheUnitMesh) {
    constexpr double h = 1e-6;
    Point const x{0.56, 0.47};
    for (auto problem : {Case::vortex, Case::fast, Case::slow, Case::rotor, Case::loop, Case::blast,
             Case::alignedBlast, Case::sheet}) {
        auto const u = initial(problem, x);
        auto const bg = background(problem);
        for (int d = 0; d < 2; ++d) {
            auto hi = x, lo = x;
            hi[1 - d] += h;
            lo[1 - d] -= h;
            double const b = (potential(problem, hi)[0] - potential(problem, lo)[0]) / (2 * h);
            EXPECT_NEAR(bg[d] + (d ? -b : b), u.getMagnetic(d), 1e-10);
        }
    }
}

TEST_F(LiteratureMHD, RotorTaperBlastAnisotropyAndSheetReversals) {
    globalOptions.hydro.gamma = 1.4;
    auto const edge = initial(Case::rotor, {0.6, 0.5}).primitive();
    auto const taper = initial(Case::rotor, {0.6075, 0.5}).primitive();
    EXPECT_NEAR(edge.velocity[1], 2, 1e-14);
    EXPECT_NEAR(taper.velocity[1], 1, 1e-14);
    EXPECT_NEAR(taper.rho, 5.5, 1e-13);
    EXPECT_NEAR(edge.magnetic[0], 5 / std::sqrt(4 * pi), 1e-15);
    globalOptions.hydro.gamma = 5. / 3;
    for (auto p : {Case::blast, Case::alignedBlast}) {
        auto const inner = initial(p, {0.5, 0.5});
        EXPECT_NEAR(inner.getPressure(), 10, 1.e-13);
        EXPECT_NEAR(initial(p, {0.25, 0.25}).getPressure(), 0.1, 1.e-14);
        EXPECT_NEAR(inner.magneticSquared(), 1, 1e-15);
        EXPECT_DOUBLE_EQ(inner[6], p == Case::blast ? inner[5] : 0.);
    }
    for (double x : {0.1, 0.5, 0.9}) {
        auto const u = initial(Case::sheet, {x, 0.25});
        EXPECT_DOUBLE_EQ(u[6], x == 0.5 ? -fieldUnit : fieldUnit);
        EXPECT_NEAR(2 * u.getPressure() / u.magneticSquared(), 0.1, 1e-14);
        EXPECT_NEAR(u[0], 0.1, 1e-14);
    }
}

TEST_F(LiteratureMHD, RyuJonesSatisfiesAllSevenJumpConditionsAndBoundaryBudget) {
    auto const q = plateaus();
    ASSERT_TRUE(std::is_sorted(tubeSpeed.begin(), tubeSpeed.end()));
    for (std::size_t i = 0; i < tubeSpeed.size(); ++i) {
        auto const left = q[i].flux(0, 0), right = q[i + 1].flux(0, 0);
        for (int f = 0; f < Tube::kPsi; ++f) {
            EXPECT_NEAR(right[f] - left[f], tubeSpeed[i] * (q[i + 1][f] - q[i][f]), 3e-14);
        }
        EXPECT_DOUBLE_EQ(q[i][5], 2 * fieldUnit);
    }
    for (int i : {1, 5}) {
        auto const u = q[i].primitive();
        EXPECT_DOUBLE_EQ(u.rho, q[i + 1].getDensity());
        EXPECT_NEAR(tubeSpeed[i],
            u.velocity[0] + (i == 1 ? -1 : 1) * u.magnetic[0] / std::sqrt(u.rho), 1e-14);
        EXPECT_NEAR(q[i].magneticSquared(), q[i + 1].magneticSquared(), 1e-14);
    }
    for (int i : {0, 2, 4, 6}) {
        int const next = i < 3 ? i + 1 : i;
        int const previous = i < 3 ? i : i + 1;
        EXPECT_GT(q[next].getDensity(), q[previous].getDensity());
        EXPECT_GT(q[next].getPressure(), q[previous].getPressure());
    }
    EXPECT_NEAR(q[3].primitive().velocity[0], tubeSpeed[3], 1e-14);
    EXPECT_NEAR(q[3].getPressure(), q[4].getPressure(), 1e-14);
    auto const mean = tubeMean(q, 0, 1, 0.2);
    auto const left = Reservoir::flux(q.back(), 0, -1);
    auto const right = Reservoir::flux(q.front(), 0, 1);
    for (int f = 0; f < Tube::kPsi; ++f) {
        EXPECT_NEAR(
            mean[f], 0.5 * (q.front()[f] + q.back()[f]) + 0.2 * (left[f] - right[f]), 1e-14);
    }
    EXPECT_NEAR(mean.getDensity(), 1.04 + 0.2 * 1.08 * 1.2, 1e-14);
}

TEST_F(LiteratureMHD, LoopUsesTheCurlAndMovesRefinementWithoutLosingFlux) {
    constexpr auto problem = Case::loop;
    amr::MHD<2, 2> grid(16, 1, amr::LayoutMode::octree, 2);
    grid.initialize([](auto const& x) { return initial(Case::loop, x); },
        [](auto const& x) { return potential(Case::loop, x); }, {});
    auto const start = grid.totals();
    ASSERT_TRUE(refine(grid, problem, 0, 0.08));
    EXPECT_GT(grid.coarseFineFaces(), 0u);
    auto const d = measure(grid, problem, 0);
    EXPECT_GT(d.magnetic, 0.);
    EXPECT_LE(d.magnetic, 1e-7);
    EXPECT_GT(grid.advance(0, 0.0001), 0.);
    EXPECT_TRUE(refine(grid, problem, 0.5, 0.08));
    EXPECT_LT(grid.maxMagneticDivergence(), 1e-12);
    EXPECT_LT(grid.maxNormalJump(), 1e-12);
    auto const end = grid.totals();
    for (std::size_t i = 0; i < end.size(); ++i)
        EXPECT_NEAR(start[i], end[i], 2e-13);
}

TEST_F(LiteratureMHD, SamplesOldMeshOnlyBeforeChangedLayout) {
    constexpr auto problem = Case::fast;
    amr::MHD<2, 3> grid(16, 1, amr::LayoutMode::patch, 2);
    grid.initialize([](auto const& x) { return initial(problem, x); },
        [](auto const& x) { return potential(problem, x); }, background(problem));
    auto const base = grid.cells();
    int calls = 0;
    std::size_t oldCells = 0;
    auto const sample = [&] {
        ++calls;
        oldCells = grid.cells();
        auto const r = RegridState::sample(grid);
        EXPECT_GT(r.minPressure, 0.);
        EXPECT_LT(r.divergence, 1e-11);
        EXPECT_LT(r.normal, 1e-11);
    };
    ASSERT_TRUE(refine(grid, problem, 0., .08, sample));
    EXPECT_EQ(oldCells, base);
    auto const refined = grid.cells();
    ASSERT_GT(refined, base);
    EXPECT_FALSE(refine(grid, problem, 0., .08, sample));
    EXPECT_EQ(calls, 1);
    // Exercise the jump-based tagger as well. No wave jump reaches this threshold.
    EXPECT_TRUE(refine(grid, Case::rotor, 0., .08, sample));
    EXPECT_EQ(oldCells, refined);
    EXPECT_EQ(grid.cells(), base);
    EXPECT_FALSE(refine(grid, Case::rotor, 0., .08, sample));
    EXPECT_EQ(calls, 2);
}

TEST_F(LiteratureMHD, ColdObliqueCurlLimitsPressureWithoutChangingMeansOrTrace) {
    // A bilinear CT potential gives an affine field in each cell.
    // At p=0.01 a large corner field makes the flat-energy anchor invalid.
    auto const initialize = [](auto& grid, double pressure) {
        grid.initialize(
            [&](auto const& x) {
                double const u = 2 * pi * x[0], v = 2 * pi * x[1];
                return State::fromPrimitive(1., {}, pressure,
                    {1 + 0.02 * pi * std::sin(u) * std::cos(v),
                        -0.02 * pi * std::cos(u) * std::sin(v), 0.});
            },
            [](auto const& x) {
                return std::array{0.01 * std::sin(2 * pi * x[0]) * std::sin(2 * pi * x[1])};
            },
            {1., 0.}, true);
    };
    amr::MHD<2, 2> warm(4, 0), cold(4, 0);
    initialize(warm, 0.1);
    initialize(cold, 0.01);
    EXPECT_EQ(cold.potential(0), warm.potential(0));
    for (int f = 0; f < State::kPsi; ++f)
        for (int i = 0; i < 16; ++i) {
            double const offset = f == 4 ? 0.09 / (State::adiabaticIndex() - 1) : 0.;
            EXPECT_NEAR(cold.state(0)[f][0][i], warm.state(0)[f][0][i] - offset, 2e-15);
        }
    auto const start = cold.totals();
    EXPECT_GT(cold.advance(0, 1e-6), 0.);
    EXPECT_LT(cold.maxMagneticDivergence(), 1e-12);
    EXPECT_LT(cold.maxNormalJump(), 1e-12);
    auto const end = cold.totals();
    for (std::size_t i = 0; i < end.size(); ++i)
        EXPECT_NEAR(start[i], end[i], 2e-13);
    // This lower pressure gives an invalid projected cell mean.
    EXPECT_THROW(initialize(cold, 0.001), std::runtime_error);
}

TEST_F(LiteratureMHD, PeriodicControlsPreserveTheirEightPhysicalIntegrals) {
    for (auto cleaning : {MhdCleaning::ct, MhdCleaning::glm}) {
        globalOptions.hydro.mhdCleaning = cleaning;
        for (auto problem : {Case::rotor, Case::blast, Case::alignedBlast, Case::sheet}) {
            globalOptions.hydro.gamma = problem == Case::rotor ? 1.4 : 5. / 3;
            amr::MHD<2, 2> grid(16, 0);
            grid.initialize([&](auto const& x) { return initial(problem, x); },
                [&](auto const& x) { return potential(problem, x); }, background(problem), true);
            auto const start = grid.totals();
            auto const data = measure(grid, problem, 0);
            EXPECT_LT(data.symmetry, 1e-13);
            if (problem == Case::sheet) {
                EXPECT_NEAR(data.magnetic, 0.5 * fieldUnit * fieldUnit, 1e-14);
                EXPECT_LT(data.transverse, 1e-14);
            }
            double const dt = grid.advance(0, 0.0001);
            ASSERT_GT(dt, 0.);
            EXPECT_GT(measure(grid, problem, dt).minPressure, 0.);
            auto const end = grid.totals();
            for (std::size_t i = 0; i < end.size(); ++i)
                EXPECT_NEAR(start[i], end[i], 5e-13);
            if (grid.useCT()) {
                EXPECT_LT(grid.maxMagneticDivergence(), 1e-12);
                EXPECT_LT(grid.maxNormalJump(), 1e-12);
            }
        }
    }
}

}    // namespace
