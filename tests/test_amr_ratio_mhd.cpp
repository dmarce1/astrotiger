#include <array>
#include <cmath>
#include <cstddef>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include <gtest/gtest.h>

#include "amr_layout.hpp"
#include "amr_magnetic_launch.hpp"
#include "amr_mhd.hpp"
#include "amr_potential.hpp"
#include "mhd_problems.hpp"
#include "options.hpp"

namespace {

using amr::TimeStepping;

struct MhdSettings {
    int const ratio;
    MhdCleaning const cleaning;
    RiemannSolver const solver = std::exchange(globalOptions.hydro.mhdSolver, RiemannSolver::hll);
    std::string const reconstruction = std::exchange(globalOptions.hydro.reconstruction, "modal");
    std::string const integrator = globalOptions.hydro.integrator;

    explicit MhdSettings(int r, MhdCleaning mode = MhdCleaning::glm)
      : ratio(std::exchange(globalOptions.amr.ratio, r))
      , cleaning(std::exchange(globalOptions.hydro.mhdCleaning, mode)) {}
    ~MhdSettings() {
        globalOptions.amr.ratio = ratio;
        globalOptions.hydro.mhdCleaning = cleaning;
        globalOptions.hydro.mhdSolver = solver;
        globalOptions.hydro.reconstruction = reconstruction;
        globalOptions.hydro.integrator = integrator;
    }
};

// Refine a periodic corner. In 2D also refine one interior fine cell so
// that its direct transfer from the original root uses two base-r digits.
template <int D>
auto mixedLayout() {
    amr::PointD<D> hi;
    hi.fill(D == 2 ? 2 : 1);
    amr::Region<D> const corner({}, hi);
    std::vector<amr::PatchBox<D>> layout;
    for (auto const &box : amr::subtract(amr::Region<D>(4), corner))
        layout.push_back({0, box});
    if constexpr (D == 2) {
        amr::Region<D> const inner({1, 1}, {2, 2});
        for (auto const &box : amr::subtract(amr::refine(corner), inner))
            layout.push_back({1, box});
        layout.push_back({2, amr::refine(inner)});
    } else {
        layout.push_back({1, amr::refine(corner)});
    }
    return layout;
}

void conserved(auto const &grid, std::array<double, 8> const &initial) {
    auto const totals = grid.totals();
    for (std::size_t f = 0; f < totals.size(); ++f)
        EXPECT_NEAR(totals[f], initial[f], 2.e-12) << "field " << f;
}

template <int D, int N>
void exercise(int r, TimeStepping stepping) {
    SCOPED_TRACE(D);
    SCOPED_TRACE(N);
    SCOPED_TRACE(stepping == TimeStepping::subcycle ? "subcycle" : "synchronized");
    using Grid = amr::MHD<D, N>;
    using State = typename Grid::State;
    Grid grid(4, D == 2 ? 2 : 1);
    // Every normal B component varies linearly along its face, and is
    // independent of the normal coordinate even across the periodic seam.
    grid.initialize(
        [](auto const &x) {
            std::array<double, 3> b{};
            for (int d = 0; d < D; ++d)
                for (int j = 0; j < D; ++j)
                    if (d != j)
                        b[d] += (j + 1) * x[j] / 16;
            return State::fromPrimitive(1 + x[0] / 8, {.1, -.25, .05}, 1., b);
        },
        {}, {});
    auto const initial = grid.totals();
    ASSERT_TRUE(grid.regrid(mixedLayout<D>()));
    ASSERT_GT(grid.coarseFineFaces(), 0u);
    EXPECT_LT(grid.maxNormalJump(), 3.e-13);
    EXPECT_LT(grid.maxMagneticDivergence(), 3.e-12);
    conserved(grid, initial);

    bool const local = stepping == TimeStepping::subcycle;
    std::size_t updates = 0;
    for (std::size_t p = 0; p < grid.size(); ++p) {
        auto const &[level, box] = grid.region(p);
        int const scale = level == 0 ? 1 : (level == 1 ? r : r * r);
        updates += std::size_t(box.volume()) * (local ? scale : 1);
        auto const &rho = grid.state(p).getDensity()[0];
        forEach(box, [&](auto const &x) {
            EXPECT_NEAR(rho[box.flatten(x)], 1 + (x[0] + .5) / (32 * scale), 4.e-14);
        });
    }
    if constexpr (N == 2)
        grid.setLimited(true);
    double const dt = grid.advance(0., 1.e-4, stepping);
    ASSERT_DOUBLE_EQ(dt, 1.e-4);
    EXPECT_EQ(grid.lastFineSteps(), local ? (D == 2 ? r * r : r) : 1);
    EXPECT_EQ(grid.lastCellUpdates(), updates);
    EXPECT_TRUE(std::isfinite(grid.maxNormalJump()));
    conserved(grid, initial);
    ASSERT_TRUE(grid.regrid({{0, amr::Region<D>(4)}}));
    conserved(grid, initial);
}

TEST(AmrRatioMHD, ConservativeGlmMortarsAndNestedClocks) {
    for (int r : {2, 3, 4}) {
        SCOPED_TRACE(r);
        MhdSettings const settings(r);
        for (auto const *integrator : {"rk", "ader"}) {
            SCOPED_TRACE(integrator);
            globalOptions.hydro.integrator = integrator;
            for (auto stepping : {TimeStepping::synchronized, TimeStepping::subcycle}) {
                exercise<2, 2>(r, stepping);
                exercise<2, 3>(r, stepping);
                exercise<3, 3>(r, stepping);
            }
        }
    }
}

TEST(AmrRatioMHD, ConstantStateSurvivesAllOverlapIntervals) {
    using Grid = amr::MHD<2, 3>;
    for (int r : {2, 3, 4}) {
        SCOPED_TRACE(r);
        MhdSettings const settings(r);
        auto const u = Grid::State::fromPrimitive(1., {.25, -.125, 0.}, 1., {.5, .25, 0.});
        for (auto const *integrator : {"rk", "ader"}) {
            SCOPED_TRACE(integrator);
            globalOptions.hydro.integrator = integrator;
            Grid grid(4, 2);
            grid.initialize([&](auto const &) { return u; }, {}, {});
            ASSERT_TRUE(grid.regrid(mixedLayout<2>()));
            ASSERT_GT(grid.advance(0., 1.e-3, TimeStepping::subcycle), 0.);
            for (std::size_t p = 0; p < grid.size(); ++p)
                for (int f = 0; f < Grid::State::fieldCount(); ++f)
                    for (int m = 0; m < kModeSize<2, 3>; ++m)
                        for (double v : grid.state(p)[f][m])
                            EXPECT_NEAR(v, m ? 0. : u[f], 2.e-12);
        }
    }
}

TEST(AmrRatioMHD, WenoAcrossHangingFaces) {
    using Grid = amr::MHD<2, 3>;
    for (int r : {2, 3, 4}) {
        SCOPED_TRACE(r);
        MhdSettings const settings(r);
        globalOptions.hydro.reconstruction = "weno";
        for (auto const *integrator : {"rk", "ader"}) {
            globalOptions.hydro.integrator = integrator;
            Grid grid(4, 2);
            grid.initialize([](auto const &x) {
                return Grid::State::fromPrimitive(1. + x[0] / 8, {.1, -.2, 0.}, 1., {.1, .25, 0.});
            }, {}, {});
            auto const initial = grid.totals();
            ASSERT_TRUE(grid.regrid(mixedLayout<2>()));
            ASSERT_GT(grid.advance(0., 1.e-4, TimeStepping::subcycle), 0.);
            EXPECT_EQ(grid.lastFineSteps(), r * r);
            conserved(grid, initial);
        }
    }
}

TEST(AmrRatioMHD, RemotePatchSpacingAndClockValidation) {
    using Grid = amr::MHD<2, 2>;
    constexpr int modes = kModeSize<2, 2>;
    for (int r : {2, 3, 4}) {
        SCOPED_TRACE(r);
        MhdSettings const settings(r);
        auto const u = Grid::State::fromPrimitive(1., {}, 1., {});
        amr::distributed::MagneticJob job{
            2, 2, 4, 2, r * r, -1, 0., 1., {}, {0, 2, 2, 2, 2, 2}, {}};
        for (int p = 0; p < 2; ++p)
            for (int f = 0; f < Grid::State::fieldCount(); ++f) {
                job.data.insert(job.data.end(), 4, u[f]);
                job.data.insert(job.data.end(), 4 * (modes - 1), 0.);
            }
        auto const result = Grid::remoteTerms(job);
        std::size_t const stride = 4 * modes * Grid::State::fieldCount();
        ASSERT_EQ(result.size(), 2 * stride);
        EXPECT_LT(result[0], 0.);
        EXPECT_NEAR(result[stride], r * r * result[0], 1.e-12);
        for (int steps : {0, r + 1, r * r * r}) {
            job.fineSteps = steps;
            EXPECT_THROW(Grid::remoteTerms(job), std::invalid_argument);
        }
        job.fineSteps = r;
        job.shape[4] = job.width * r * r + 1;
        EXPECT_THROW(Grid::remoteTerms(job), std::invalid_argument);
    }
}

template <int D, int N>
void checkPotentialTransfer(int r) {
    using Basis = amr::PotentialBasis<D, N>;
    using Potential = typename Basis::Potential;
    Potential parent{}, sum{};
    for (std::size_t i = 0; i < parent.size(); ++i)
        parent[i] = std::sin(1. + i);
    std::vector<typename Basis::ChildMap> maps;
    for (int part = 0; part < r; ++part)
        maps.emplace_back(part, r);
    for (int child = 0; child < (D == 2 ? r * r : r * r * r); ++child) {
        SCOPED_TRACE(child);
        auto const fine = Basis::prolong(parent, child, maps);
        auto const coarse = Basis::restrictChild(fine, child, maps);
        for (std::size_t i = 0; i < sum.size(); ++i)
            sum[i] += coarse[i];
        // Exterior trace-only prolongation must recover the full map.
        // Interior siblings must share all edge and face moments.
        for (int axis = 0, scale = 1; axis < D; ++axis, scale *= r) {
            int const digit = child / scale % r;
            Potential neighbor{};
            if (digit + 1 < r)
                neighbor = Basis::prolong(parent, child + scale, maps);
            for (int j = 0; j < D; ++j) {
                if (j == axis)
                    continue;
                auto const slot = [&](int side, int m, int k) {
                    return axis < j ? Basis::index(axis, j, side, m, k) :
                                      Basis::index(j, axis, m, side, k);
                };
                if (digit == 0 || digit + 1 == r) {
                    auto const trace = Basis::prolongTrace(parent, axis, j, child);
                    int const side = digit == 0 ? 0 : N;
                    for (int m = 0; m <= N; ++m)
                        for (int k = 0; k < Basis::depth; ++k)
                            EXPECT_NEAR(trace[m * Basis::depth + k], fine[slot(side, m, k)], 1.e-14);
                }
                if (digit + 1 < r) {
                    for (int m = 0; m <= N; ++m)
                        for (int k = 0; k < Basis::depth; ++k)
                            EXPECT_EQ(fine[slot(N, m, k)], neighbor[slot(0, m, k)]);
                }
            }
        }
    }
    for (std::size_t i = 0; i < sum.size(); ++i)
        EXPECT_NEAR(sum[i], parent[i], 5.e-14) << "mode " << i;
}

TEST(AmrRatioMHD, CompatiblePotentialRoundTripsAndSharedEndpoints) {
    for (int r : {2, 3, 4, 5}) {
        SCOPED_TRACE(r);
        MhdSettings const settings(r, MhdCleaning::ct);
        checkPotentialTransfer<2, 2>(r);
        checkPotentialTransfer<2, 3>(r);
        checkPotentialTransfer<3, 3>(r);
    }
}

template <int D, int N>
void constrainedWave(int r, TimeStepping stepping) {
    SCOPED_TRACE(D);
    SCOPED_TRACE(N);
    SCOPED_TRACE(stepping == TimeStepping::subcycle ? "subcycle" : "synchronized");
    amr::MHD<D, N> grid(4, D == 2 ? 2 : 1);
    grid.initialize(
        [](auto const &x) {
            if constexpr (D == 2)
                return mhd::alfvenWave(x);
            else
                return mhd::alfvenWave3D(x);
        },
        [](auto const &x) { return mhd::alfvenPotential(x); }, mhd::alfvenBackground<D>, N == 2);
    auto const initial = grid.totals();
    auto const verify = [&] {
        conserved(grid, initial);
        EXPECT_LT(grid.maxMagneticDivergence(), 1.e-11);
        EXPECT_LT(grid.maxNormalJump(), 2.e-12);
    };
    ASSERT_TRUE(grid.regrid(mixedLayout<D>()));
    ASSERT_GT(grid.coarseFineFaces(), 0u);
    verify();
    double time = 0;
    for (int step = 0; step < 2; ++step) {
        double const dt = grid.advance(time, time + 2.e-4, stepping);
        ASSERT_GT(dt, 0.);
        time += dt;
        int const local = D == 2 ? r * r : r;
        EXPECT_EQ(grid.lastFineSteps(), stepping == TimeStepping::subcycle ? local : 1);
        verify();
    }
    ASSERT_TRUE(grid.regrid({{0, amr::Region<D>(4)}}));
    verify();
}

TEST(AmrRatioMHD, ConstrainedAlfvenWavesAcrossPeriodicSeams) {
    for (int r : {2, 3, 4}) {
        SCOPED_TRACE(r);
        MhdSettings const settings(r, MhdCleaning::ct);
        for (auto const *integrator : {"rk", "ader"}) {
            SCOPED_TRACE(integrator);
            globalOptions.hydro.integrator = integrator;
            for (auto stepping : {TimeStepping::synchronized, TimeStepping::subcycle}) {
                constrainedWave<2, 2>(r, stepping);
                constrainedWave<2, 3>(r, stepping);
                constrainedWave<3, 3>(r, stepping);
            }
        }
    }
}

// A constant, nonzero electric field exercises the split-edge weights.
// An erroneous quadrature can still give a solenoidal but nonuniform curl.
TEST(AmrRatioMHD, SplitElectricEdgesPreserveUniformField) {
    using Grid = amr::MHD<3, 3>;
    std::array<double, 3> const field{.5, .25, -.125};
    for (int r : {2, 3, 4}) {
        SCOPED_TRACE(r);
        MhdSettings const settings(r, MhdCleaning::ct);
        auto const u = Grid::State::fromPrimitive(1., {.25, -.125, .375}, 1., field);
        for (auto const *integrator : {"rk", "ader"}) {
            SCOPED_TRACE(integrator);
            globalOptions.hydro.integrator = integrator;
            Grid grid(4, 1);
            grid.initialize([&](auto const &) { return u; },
                [](auto const &) { return std::array<double, 3>{}; }, field);
            ASSERT_TRUE(grid.regrid(mixedLayout<3>()));
            ASSERT_GT(grid.advance(0., 1.e-3, TimeStepping::subcycle), 0.);
            for (std::size_t p = 0; p < grid.size(); ++p)
                for (int d = 0; d < 3; ++d)
                    for (int m = 0; m < kModeSize<3, 3>; ++m)
                        for (double value : grid.state(p)[5 + d][m])
                            EXPECT_NEAR(value, m ? 0. : field[d], 2.e-12);
            EXPECT_LT(grid.maxMagneticDivergence(), 1.e-11);
            EXPECT_LT(grid.maxNormalJump(), 2.e-12);
        }
    }
}

}    // namespace
