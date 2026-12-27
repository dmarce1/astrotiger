#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <numbers>
#include <string>
#include <vector>

#include <gtest/gtest.h>

#include "amr_mhd.hpp"
#include "mhd_problems.hpp"
#include "options.hpp"
#include "weno.hpp"

namespace {

struct WenoMhd : testing::Test {
    std::string const reconstruction = globalOptions.hydro.reconstruction;
    std::string const integrator = globalOptions.hydro.integrator;
    MhdCleaning const cleaning = globalOptions.hydro.mhdCleaning;
    RiemannSolver const solver = globalOptions.hydro.mhdSolver;

    void SetUp() override {
        globalOptions.hydro.reconstruction = "weno";
        globalOptions.hydro.mhdSolver = RiemannSolver::hlld;
    }
    void TearDown() override {
        globalOptions.hydro.reconstruction = reconstruction;
        globalOptions.hydro.integrator = integrator;
        globalOptions.hydro.mhdCleaning = cleaning;
        globalOptions.hydro.mhdSolver = solver;
    }
};

void invariants(auto const &grid, std::array<double, 8> const &initial) {
    auto const total = grid.totals();
    for (size_t f = 0; f < total.size(); ++f)
        EXPECT_NEAR(total[f], initial[f], 3.e-12) << "field " << f;
    if (grid.useCT()) {
        EXPECT_LT(grid.maxNormalJump(), 3.e-12);
        EXPECT_LT(grid.maxMagneticDivergence(), 3.e-12);
    }
}

TEST_F(WenoMhd, SmoothTransportIgnoresOldFluidModesAndRebuildsMixedTerms) {
    using Grid = amr::MHD<2, 3>;
    constexpr int n = 8;
    for (auto const method : {"rk", "ader"}) {
        SCOPED_TRACE(method);
        globalOptions.hydro.integrator = method;
        globalOptions.hydro.mhdCleaning = MhdCleaning::ct;
        Grid grid(n, 0);
        grid.initialize([](auto const &x) {
            double const rho = 1. + 0.2 * std::sin(2 * std::numbers::pi * (x[0] + x[1]));
            return Grid::State::fromPrimitive(rho, {0.3, -0.1, 0.}, 1., {0.1, 0.2, 0.});
        }, [](auto const &) { return std::array<double, 1>{}; }, {0.1, 0.2});
        auto const initial = grid.totals();
        auto poisoned = grid;
        for (int m = 1; m < kModeSize<2, 3>; ++m)
            poisoned.state(0)[3][m] = -10.;
        double constexpr dt = 1.e-3;
        auto const old = grid.state(0)[3][0];
        ASSERT_DOUBLE_EQ(grid.advance(0., dt), dt);
        ASSERT_DOUBLE_EQ(poisoned.advance(0., dt), dt);
        invariants(grid, initial);
        auto const &rho = grid.state(0)[3];
        EXPECT_GT(std::abs(old[0] - rho[0][0]), 1.e-6);
        for (int i = 0; i < n * n; ++i) {
            auto const modes = weno::reconstruct<double, 2, 3>([&](auto const &offset) {
                int const a = (i / n + offset[0] + n) % n;
                int const b = (i % n + offset[1] + n) % n;
                return rho[0][a * n + b];
            }, 1. / n);
            for (size_t m = 0; m < modes.size(); ++m) {
                EXPECT_NEAR(rho[m][i], modes[m], 1.e-13);
                EXPECT_DOUBLE_EQ(poisoned.state(0)[3][m][i], rho[m][i]);
            }
        }
    }
}

amr::MHD<2, 3>::Layout refinedCorner(int n) {
    amr::Region<2> const domain(n), corner(n / 2);
    amr::MHD<2, 3>::Layout patches;
    for (auto const &box : amr::subtract(domain, corner))
        patches.push_back({0, box});
    patches.push_back({1, amr::refine(corner)});
    return patches;
}

TEST_F(WenoMhd, RegridReconstructsChildrenFromCurrentAverages) {
    using Grid = amr::MHD<2, 3>;
    constexpr int n = 8;
    globalOptions.hydro.mhdCleaning = MhdCleaning::ct;
    Grid grid(n, 1);
    grid.initialize([](auto const &x) {
        return Grid::State::fromPrimitive(1. + 0.25 * x[0], {}, 1., {});
    }, [](auto const &) { return std::array<double, 1>{}; }, {});
    auto const initial = grid.totals();
    auto poisoned = grid;
    for (int m = 1; m < kModeSize<2, 3>; ++m)
        poisoned.state(0)[3][m] = 0.1;
    auto const patches = refinedCorner(n);
    ASSERT_TRUE(grid.regrid(patches));
    ASSERT_TRUE(poisoned.regrid(patches));
    invariants(poisoned, initial);
    auto const p = patches.size() - 1;
    auto const &rho = grid.state(p)[3][0];
    auto const &other = poisoned.state(p)[3][0];
    for (size_t i = 0; i < rho.size(); ++i)
        EXPECT_DOUBLE_EQ(other[i], rho[i]);
    auto const c = patches[p].box.flatten({4, 4});
    EXPECT_NEAR(other[c], 1. + 0.25 * 4.5 / (2 * n), 1.e-13);
}

TEST_F(WenoMhd, ObliqueAffineContactKeepsStageTimeAcrossRefinementCorner) {
    // An affine density advected at constant pressure is exact on every
    // SSPRK stage. A stale sibling or coarse slope spoils this at the corner.
    using Grid = amr::MHD<2, 3>;
    constexpr int n = 32;
    constexpr double dt = 1.e-4;
    globalOptions.hydro.integrator = "rk";
    for (auto const mode : {MhdCleaning::ct, MhdCleaning::glm}) {
        SCOPED_TRACE(mode == MhdCleaning::ct ? "ct" : "glm");
        globalOptions.hydro.mhdCleaning = mode;
        Grid grid(n, 1);
        grid.initialize([](auto const &x) {
            return Grid::State::fromPrimitive(1. + 0.25 * x[0] + 0.125 * x[1],
                {0.5, 0.25, 0.}, 1., {0.25, 0.125, 0.});
        }, [](auto const &) { return std::array<double, 1>{}; }, {0.25, 0.125});
        ASSERT_TRUE(grid.regrid(refinedCorner(n)));
        auto const initial = grid.totals();
        ASSERT_DOUBLE_EQ(grid.advance(0., dt, amr::TimeStepping::subcycle), dt);
        invariants(grid, initial);
        // Stay clear of the periodic seam where the profile jumps.
        for (size_t p = 0; p < grid.size(); ++p) {
            auto const &[level, box] = grid.region(p);
            double const h = 1. / (n << level);
            forEach(box, [&](auto const &index) {
                double const x = h * (index[0] + 0.5);
                double const y = h * (index[1] + 0.5);
                if (std::abs(x - 0.5) <= 2. / n && std::abs(y - 0.5) <= 2. / n) {
                    double const exact = 1. + 0.25 * (x - 0.5 * dt) + 0.125 * (y - 0.25 * dt);
                    EXPECT_NEAR(grid.state(p)[3][0][box.flatten(index)], exact, 2.e-12)
                        << "level " << level << " x " << x << " y " << y;
                }
            });
        }
    }
}

template <int D, int N>
void mixedLevels(amr::TimeStepping stepping) {
    constexpr int n = D == 2 ? 8 : 4;
    amr::MHD<D, N> grid(n, 1);
    if constexpr (N == 2) {
        grid.initialize(mhd::orszagTang, mhd::orszagTangPotential, {}, true);
    } else {
        grid.initialize([](auto const &x) {
            if constexpr (D == 2)
                return mhd::alfvenWave(x);
            else
                return mhd::alfvenWave3D(x);
        }, [](auto const &x) { return mhd::alfvenPotential(x); }, mhd::alfvenBackground<D>);
    }
    auto const initial = grid.totals();
    amr::Region<D> const domain(n), corner(n / 2);
    typename amr::MHD<D, N>::Layout patches;
    for (auto const &box : amr::subtract(domain, corner))
        patches.push_back({0, box});
    patches.push_back({1, amr::refine(corner)});
    ASSERT_TRUE(grid.regrid(patches));
    ASSERT_GT(grid.coarseFineFaces(), 0u);
    invariants(grid, initial);
    ASSERT_DOUBLE_EQ(grid.advance(0., 1.e-4, stepping), 1.e-4);
    EXPECT_EQ(grid.lastFineSteps(), stepping == amr::TimeStepping::subcycle ? 2 : 1);
    invariants(grid, initial);
    ASSERT_TRUE(grid.regrid({{0, domain}}));
    invariants(grid, initial);
}

TEST_F(WenoMhd, RefluxConservesAcrossCoarseFineFacesAndPeriodicCorners) {
    for (auto const method : {"rk", "ader"}) {
        SCOPED_TRACE(method);
        globalOptions.hydro.integrator = method;
        for (auto const mode : {MhdCleaning::ct, MhdCleaning::glm}) {
            SCOPED_TRACE(mode == MhdCleaning::ct ? "ct" : "glm");
            globalOptions.hydro.mhdCleaning = mode;
            for (auto const step : {amr::TimeStepping::synchronized, amr::TimeStepping::subcycle}) {
                SCOPED_TRACE(step == amr::TimeStepping::subcycle ? "subcycled" : "synchronized");
                mixedLevels<2, 2>(step);
                mixedLevels<2, 3>(step);
                mixedLevels<3, 3>(step);
            }
        }
    }
}

TEST_F(WenoMhd, HpxWorkerReturnsOnlyFluidMeansAndCarriesPartialAderResidual) {
    using Grid = amr::MHD<2, 2>;
    globalOptions.hydro.mhdCleaning = MhdCleaning::ct;
    globalOptions.hydro.integrator = "ader";
    auto const u = Grid::State::fromPrimitive(1., {}, 1., {});
    amr::distributed::MagneticJob job{2, 2, 8, 1, 2, 1, 1.e-5, 0., {}, {0, 2, 2}, {}};
    constexpr size_t cells = 4, fields = 6, modes = kModeSize<2, 2>;
    size_t const magnetic = cells * Grid::Potential{}.size();
    size_t const input = cells * fields * modes + magnetic;
    job.data.resize(input + cells * fields);
    for (size_t f = 0; f < fields; ++f)
        std::fill_n(job.data.begin() + f * cells * modes, cells, u[f == 5 ? 7 : f]);
    job.data[input + 3 * cells] = 0.375;
    auto const result = Grid::remoteTerms(job);
    ASSERT_EQ(result.size(), cells * fields + magnetic);
    EXPECT_DOUBLE_EQ(result[3 * cells], 0.375);
    EXPECT_LT(result[0], 0.);
    EXPECT_DOUBLE_EQ(result[0], -result[2]);
}

}    // namespace
