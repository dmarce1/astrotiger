#include <algorithm>
#include <array>
#include <cmath>
#include <stdexcept>

#include <gtest/gtest.h>

#include "../src/mhd_volume_run.hpp"
#include "amr_mhd.hpp"
#include "mhd_volume_ct.hpp"
#include "options.hpp"

namespace {

namespace vol = mhd::volume;
using vol::Case;
using vol::Point;
using vol::Shock;
using vol::State;

struct VolumeMHD : testing::Test {
    Options::Hydro const saved = globalOptions.hydro;
    void SetUp() override {
        globalOptions.hydro.gamma = 5. / 3;
        globalOptions.hydro.mhdCleaning = MhdCleaning::ct;
        globalOptions.hydro.mhdSolver = RiemannSolver::hlld;
    }
    void TearDown() override {
        globalOptions.hydro = saved;
    }
};

TEST_F(VolumeMHD, BothDiagonalFamiliesSatisfyTheFluxJacobian) {
    for (Case kind : {Case::fast, Case::slow}) {
        auto const mode = vol::rotate(mhd::literature::eigenvector(kind));
        auto plus = vol::rotate(mhd::literature::waveBase()), minus = plus;
        constexpr double epsilon = 1.e-5;
        for (int f = 0; f < State::kPsi; ++f) {
            plus[f] += epsilon * mode[f];
            minus[f] -= epsilon * mode[f];
        }
        State derivative{};
        for (int d = 0; d < 3; ++d) {
            auto const high = plus.flux(d, 0), low = minus.flux(d, 0);
            for (int f = 0; f < State::kPsi; ++f)
                derivative[f] += (high[f] - low[f]) / (2 * vol::sqrt3 * epsilon);
        }
        double const speed = mhd::literature::speed(kind);
        for (int f = 0; f < State::kPsi; ++f)
            EXPECT_NEAR(derivative[f], mode[f] * speed, 4.e-10);
        Point const x{.3, .2, .7};
        auto const a = vol::waveMean(kind, x, 0., .125);
        auto const b = vol::waveMean(kind, x, 1 / (vol::sqrt3 * speed), .125);
        EXPECT_GT(std::abs(a[3] - 1), 1.e-8);
        for (int f = 0; f < State::kPsi; ++f)
            EXPECT_NEAR(a[f], b[f], 1.e-14);
    }
}

TEST_F(VolumeMHD, PotentialsGiveTheThreePhysicalFieldComponents) {
    double constexpr h = 1.e-6;
    Point const x{.54, .48, .51};
    for (Case kind : {Case::vortex, Case::loop, Case::fast, Case::slow}) {
        auto const initial = vol::smoothState(kind, x);
        auto b = vol::background(kind);
        int slot = 0;
        for (int a = 0; a < 3; ++a) {
            for (int c = a + 1; c < 3; ++c, ++slot) {
                for (int dir : {a, c}) {
                    auto lo = x, hi = x;
                    lo[dir] -= h;
                    hi[dir] += h;
                    double const derivative =
                        (vol::potential(kind, hi)[slot] - vol::potential(kind, lo)[slot]) / (2 * h);
                    b[dir == a ? c : a] += dir == a ? -derivative : derivative;
                }
            }
        }
        for (int d = 0; d < 3; ++d)
            EXPECT_NEAR(b[d], initial.getMagnetic(d), 2.e-10);
        if (kind == Case::vortex || kind == Case::loop) {
            auto const translated = vol::smoothState(kind, x, mhd::literature::length(kind));
            for (int f = 0; f < State::kPsi; ++f)
                EXPECT_NEAR(initial[f], translated[f], 1.e-13);
            EXPECT_GT(std::abs(initial[7]), 1.e-6);
        }
    }
}

TEST_F(VolumeMHD, ThreeDimensionalPatchAdvancePreservesTheCurl) {
    for (Case kind : {Case::vortex, Case::loop, Case::fast, Case::slow}) {
        amr::MHD<3, 3> grid(4, 0);
        grid.initialize([kind](Point const& x) { return vol::smoothState(kind, x); },
            [kind](Point const& x) { return vol::potential(kind, x); }, vol::background(kind));
        auto const start = grid.totals();
        EXPECT_GT(grid.advance(0, 1.e-4), 0);
        auto const end = grid.totals();
        for (int f = 0; f < State::kPsi; ++f)
            EXPECT_NEAR(start[f], end[f], 2.e-12);
        EXPECT_LT(grid.maxMagneticDivergence(), 1.e-11);
        EXPECT_LT(grid.maxNormalJump(), 1.e-11);
    }
}

TEST_F(VolumeMHD, MovingWaveSamplesTheOldLayoutOncePerMove) {
    constexpr auto kind = Case::fast;
    amr::MHD<3, 3> grid(8, 1, amr::LayoutMode::patch, 2);
    grid.initialize([](Point const& x) { return vol::smoothState(kind, x); },
        [](Point const& x) { return vol::potential(kind, x); }, vol::background(kind));
    auto const energy = grid.totals()[4];
    int calls = 0;
    auto const sample = [&] {
        if (calls == 0)
            EXPECT_EQ(grid.coarseFineFaces(), 0u);
        else
            EXPECT_GT(grid.coarseFineFaces(), 0u);
        ++calls;
        EXPECT_NEAR(grid.totals()[4], energy, 1e-12);
        EXPECT_LT(grid.maxMagneticDivergence(), 1e-11);
        EXPECT_LT(grid.maxNormalJump(), 1e-11);
    };
    for (double t : {0., .125}) {
        ASSERT_TRUE(vol::refine(grid, kind, t, sample));
        EXPECT_FALSE(vol::refine(grid, kind, t, sample));
    }
    EXPECT_EQ(calls, 2);
    EXPECT_NEAR(grid.totals()[4], energy, 1e-12);
}

TEST_F(VolumeMHD, CtReusesBothUnclippedSpeedsEvenWhenTheFanFallsBack) {
    for (auto solver : {RiemannSolver::hll, RiemannSolver::hlld}) {
        globalOptions.hydro.mhdSolver = solver;
        for (double drift : {-8., 0., 8.}) {
            for (double expansion : {0., 3.}) {
                // At zero drift the expansion gives negative star pressure.
                Point const b{.25, .5, 0.};
                auto const l = State::fromPrimitive(1., {0., drift - expansion, 0.}, .6, b);
                auto const r = State::fromPrimitive(2., {0., drift + expansion, 0.}, .6, b);
                auto const sl = l.eigenvalues(1), sr = r.eigenvalues(1);
                auto const reference = solveRiemannProblem(l, r, 1, 0., solver);
                for (double prior : {0., 100.}) {
                    double speed = prior;
                    auto const flux = State::ctFlux(l, r, 1, speed);
                    EXPECT_DOUBLE_EQ(speed,
                        std::max({prior, -sl.lower(), sl.upper(), -sr.lower(), sr.upper()}));
                    for (int f = 0; f < State::fieldCount(); ++f)
                        EXPECT_DOUBLE_EQ(flux[f], reference[f]);
                }
            }
        }
    }
}

TEST_F(VolumeMHD, ShockTubesReduceToNormalRiemannFluxWithPhysicalEnds) {
    constexpr int n = 8;
    for (Shock kind : {Shock::brio, Shock::ryu}) {
        globalOptions.hydro.gamma = kind == Shock::brio ? 2. : 5. / 3;
        vol::ConstrainedGrid grid(kind, n);
        auto const left = grid.state(0), right = grid.state(grid.size() - 1);
        auto const fl = left.flux(0, 0), fr = right.flux(0, 0);
        auto const middle = solveRiemannProblem(left, right, 0, 0.);
        double const dt = grid.advance(.001);
        ASSERT_GT(dt, 0);
        for (int p = 0; p < grid.size(); ++p) {
            int const i = p / (n * n);
            auto const& u = grid.state(p);
            for (int f = 0; f < State::kPsi; ++f) {
                double const expected = i == n / 2 - 1 ? left[f] + dt * n * (fl[f] - middle[f]) :
                    i == n / 2 ? right[f] + dt * n * (middle[f] - fr[f]) :
                    i < n / 2 ? left[f] : right[f];
                EXPECT_NEAR(expected, u[f], 1.e-13);
            }
        }
        auto const total = grid.totals();
        for (int f = 0; f < State::kPsi; ++f)
            EXPECT_NEAR(total[f], grid.expected()[f], 2.e-13);
        EXPECT_LT(grid.maxDivergence(), 1.e-13);
    }
}

TEST_F(VolumeMHD, AllPeriodicVolumesEvolveWithoutMagneticMonopoles) {
    EXPECT_THROW(vol::ConstrainedGrid(Shock::sheet, 6), std::invalid_argument);
    EXPECT_THROW(vol::ConstrainedGrid(Shock::brio, 5), std::invalid_argument);
    for (auto solver : {RiemannSolver::hll, RiemannSolver::hlld}) {
        globalOptions.hydro.mhdSolver = solver;
        for (Shock kind : {Shock::ot, Shock::rotor, Shock::blast, Shock::axial, Shock::sheet}) {
            globalOptions.hydro.gamma = kind == Shock::rotor ? 1.4 : 5. / 3;
            vol::ConstrainedGrid grid(kind, 8);
            auto const start = grid.totals();
            EXPECT_LT(grid.maxDivergence(), 1.e-13);
            EXPECT_GT(grid.advance(.001), 0);
            EXPECT_GT(grid.advance(.001), 0);
            double zDifference = 0;
            for (int p = 0; p < grid.size(); ++p) {
                auto const& u = grid.state(p);
                EXPECT_TRUE(u.sanityCheck());
                for (int f = 0; f < State::kPsi; ++f)
                    zDifference = std::max(zDifference, std::abs(u[f] - grid.state(p / 8 * 8)[f]));
            }
            EXPECT_GT(zDifference, 1.e-6);
            EXPECT_LT(grid.maxDivergence(), 1.e-12);
            auto const end = grid.totals();
            for (int f = 0; f < State::kPsi; ++f)
                EXPECT_NEAR(start[f], end[f], 2.e-13);
        }
    }
}

}    // namespace
