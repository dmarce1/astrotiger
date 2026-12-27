#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <vector>

#include <gtest/gtest.h>

#include "amr_layout.hpp"
#include "amr_mhd.hpp"
#include "cuda_backend.hpp"
#include "cuda_mhd.hpp"
#include "mhd_problems.hpp"
#include "options.hpp"

namespace {

using amr::TimeStepping;
using astro_cuda::Mode;
using astro_cuda::ScopedMode;

struct Settings {
    Options::Hydro saved = globalOptions.hydro;

    Settings(bool ader, MhdCleaning cleaning, RiemannSolver flux) {
        globalOptions.hydro.integrator = ader ? "ader" : "rk";
        globalOptions.hydro.mhdCleaning = cleaning;
        globalOptions.hydro.mhdSolver = flux;
    }
    ~Settings() {
        globalOptions.hydro = saved;
    }
};

double difference(double x, double y) {
    return std::isfinite(x - y) ? std::abs(x - y) : std::numeric_limits<double>::infinity();
}

template <int D, int N>
void compare(amr::MHD<D, N> const &cpu, amr::MHD<D, N> const &gpu) {
    ASSERT_EQ(cpu.size(), gpu.size());
    for (std::size_t p = 0; p < gpu.size(); ++p) {
        SCOPED_TRACE(::testing::Message() << "patch " << p << " level " << gpu.region(p).level);
        auto const &a = cpu.state(p);
        auto const &b = gpu.state(p);
        for (int f = 0; f < 9; ++f) {
            double worst = 0.;
            for (int m = 0; m < kModeSize<D, N>; ++m) {
                ASSERT_EQ(a[f][m].size(), b[f][m].size());
                for (std::size_t c = 0; c < a[f][m].size(); ++c)
                    worst = std::max(worst, difference(a[f][m][c], b[f][m][c]));
            }
            EXPECT_LT(worst, 2.e-11) << "field " << f;
        }
        for (std::size_t c = 0; c < b[0][0].size(); ++c) {
            MHDState<double, D> mean;
            for (int f = 0; f < 9; ++f)
                mean[f] = b[f][0][c];
            ASSERT_TRUE(mean.sanityCheck()) << "cell " << c;
        }
        if (gpu.useCT()) {
            // Projected B omits the top curl modes. Check the evolved
            // potential too, including shared and hanging traces.
            auto const &x = cpu.potential(p);
            auto const &y = gpu.potential(p);
            ASSERT_EQ(x.size(), y.size());
            double worst = 0.;
            for (std::size_t c = 0; c < x.size(); ++c)
                for (std::size_t k = 0; k < x[c].size(); ++k)
                    worst = std::max(worst, difference(x[c][k], y[c][k]));
            EXPECT_LT(worst, 2.e-11) << "potential";
        }
    }
    if (gpu.useCT()) {
        EXPECT_LT(gpu.maxMagneticDivergence(), 3.e-12);
        EXPECT_LT(gpu.maxNormalJump(), 3.e-12);
    }
}

template <int D, int N>
void advancePair(amr::MHD<D, N> &cpu, amr::MHD<D, N> &gpu, TimeStepping stepping,
    double &time, double end, bool warm) {
    using Device = astro_cuda::mhd::Device<D, N>;
    bool const local = stepping == TimeStepping::subcycle;
    SCOPED_TRACE(::testing::Message() << globalOptions.hydro.integrator << " D=" << D
        << " N=" << N << " CT=" << gpu.useCT() << " subcycle=" << local << " warm=" << warm);
    auto const totals = gpu.totals();
    auto const steps = astro_cuda::mhd::completedSteps();
    double dt;
    {
        ScopedMode const host(Mode::cpu);
        dt = cpu.advance(time, end, stepping);
    }
    ASSERT_GT(dt, 0.);
    EXPECT_EQ(astro_cuda::mhd::completedSteps(), steps);
    ScopedMode const device(Mode::gpu);
    auto const before = astro_cuda::transfers();
    auto const elapsed = gpu.advance(time, end, stepping);
    auto const after = astro_cuda::transfers();
    ASSERT_NEAR(elapsed, dt, std::min(1.e-14, dt * 1.e-11));
    EXPECT_EQ(astro_cuda::mhd::completedSteps() - steps, 1u);

    // The CFL pass uploads the entire host state, even on a warm layout.
    // Downloads contain D speeds plus an aligned status word, and one
    // accepted state with its own trailing status double.
    auto const words = gpu.cells() * (gpu.useCT() ? Device::ctSize : Device::glmSize);
    if (warm) {
        EXPECT_EQ(after.uploads - before.uploads, 1u);
        EXPECT_EQ(after.bytesToDevice - before.bytesToDevice, words * sizeof(double));
    } else {
        EXPECT_GT(after.uploads - before.uploads, 1u);
    }
    EXPECT_EQ(after.downloads - before.downloads, 2u);
    EXPECT_EQ(after.bytesToHost - before.bytesToHost, (words + D + 2) * sizeof(double));

    int first = gpu.maxLevel(), last = 0;
    for (std::size_t p = 0; p < gpu.size(); ++p) {
        first = std::min(first, gpu.region(p).level);
        last = std::max(last, gpu.region(p).level);
    }
    std::size_t updates = 0;
    for (std::size_t p = 0; p < gpu.size(); ++p) {
        auto const &[level, box] = gpu.region(p);
        updates += std::size_t(box.volume()) << (local ? level - first : 0);
    }
    EXPECT_EQ(gpu.lastFineSteps(), local ? 1 << (last - first) : 1);
    EXPECT_EQ(gpu.lastCellUpdates(), updates);
    auto const current = gpu.totals();
    for (std::size_t f = 0; f < totals.size(); ++f)
        EXPECT_NEAR(current[f], totals[f], 2.e-12) << "integral " << f;
    compare(cpu, gpu);
    time += dt;
}

void twoSteps(auto &gpu, TimeStepping stepping) {
    ASSERT_GT(gpu.coarseFineFaces(), 0u);
    auto cpu = gpu;
    double time = 0.;
    ASSERT_NO_FATAL_FAILURE(advancePair(cpu, gpu, stepping, time, .001, false));
    ASSERT_NO_FATAL_FAILURE(advancePair(cpu, gpu, stepping, time, .00175, true));
    EXPECT_NEAR(time, .00175, 1.e-15);
}

template <int D>
void wave(bool ader, MhdCleaning cleaning, TimeStepping stepping) {
    Settings const options(ader, cleaning, RiemannSolver::hlld);
    amr::MHD<D, 3> grid(4, 1);
    grid.initialize([](auto const &x) {
        if constexpr (D == 2)
            return mhd::alfvenWave(x);
        else
            return mhd::alfvenWave3D(x);
    }, [](auto const &x) { return mhd::alfvenPotential(x); }, mhd::alfvenBackground<D>);

    // Split siblings across unequal patches, straddling periodic seams
    // and interleaving levels in the host's patch order.
    amr::Region<D> const corner(2);
    auto const [thin, wide] = amr::refine(corner).split(D - 1, 1);
    typename amr::MHD<D, 3>::Layout layout{{1, thin}};
    for (auto const &box : amr::subtract(amr::Region<D>(4), corner))
        layout.push_back({0, box});
    layout.push_back({1, wide});
    ASSERT_TRUE(grid.regrid(layout));
    twoSteps(grid, stepping);
}

TEST(CudaMhdSubcycle, RungeKuttaWaveOnUnevenPatches) {
    if (!astro_cuda::available()) GTEST_SKIP();
    for (auto cleaning : {MhdCleaning::ct, MhdCleaning::glm}) {
        wave<2>(false, cleaning, TimeStepping::subcycle);
        wave<3>(false, cleaning, TimeStepping::subcycle);
    }
}

TEST(CudaMhdSubcycle, AderWaveOnUnevenPatches) {
    if (!astro_cuda::available()) GTEST_SKIP();
    for (auto cleaning : {MhdCleaning::ct, MhdCleaning::glm})
        for (auto stepping : {TimeStepping::synchronized, TimeStepping::subcycle}) {
            wave<2>(true, cleaning, stepping);
            wave<3>(true, cleaning, stepping);
        }
}

TEST(CudaMhdSubcycle, LimitedOrszagTangOnThreeLevels) {
    if (!astro_cuda::available()) GTEST_SKIP();
    constexpr auto tree = amr::LayoutMode::octree;
    std::vector<std::vector<amr::PointD<2>>> tags(2);
    tags[0].push_back({3, 3});
    tags[1].push_back({6, 6});
    auto const layout = amr::makeLayout<2>(16, tags, tree, 2);
    for (bool ader : {false, true})
        for (auto cleaning : {MhdCleaning::ct, MhdCleaning::glm}) {
            Settings const options(ader, cleaning, RiemannSolver::hll);
            amr::MHD<2, 2> grid(16, 2, tree, 2);
            grid.initialize(mhd::orszagTang, mhd::orszagTangPotential, {}, true);
            ASSERT_TRUE(grid.regrid(layout));
            twoSteps(grid, TimeStepping::subcycle);
            EXPECT_EQ(grid.lastFineSteps(), 4);
        }
}

TEST(CudaMhdSubcycle, AderRescalesNearVacuumFineTrace) {
    if (!astro_cuda::available()) GTEST_SKIP();
    using Grid = amr::MHD<2, 2>;
    auto const [left, right] = amr::Region<2>(4).split(0, 2);
    auto const fine = amr::refine(right);
    for (auto cleaning : {MhdCleaning::ct, MhdCleaning::glm})
        for (auto stepping : {TimeStepping::synchronized, TimeStepping::subcycle}) {
            Settings const options(true, cleaning, RiemannSolver::hll);
            Grid grid(4, 1);
            grid.initialize([](auto const &) {
                return Grid::State::fromPrimitive(1., {}, 1., {});
            }, [](auto const &) { return std::array{0.}; }, {});
            ASSERT_TRUE(grid.regrid({{0, left}, {1, fine}}));
            auto cpu = grid;
            double time = 0.;
            for (bool warm : {false, true}) {
                // Move the troubled node on the second step. The fine
                // face is physical but below the density margin. Isolate
                // rescaling from transport with a short integration time.
                auto const c = fine.flatten({4, warm ? 5 : 2});
                grid.state(1)[3][2][c] = cpu.state(1)[3][2][c] = 1. - 1.e-12;
                ASSERT_NO_FATAL_FAILURE(advancePair(cpu, grid, stepping, time, time + 1.e-21, warm));
                auto const &rho = grid.state(1).getDensity();
                EXPECT_GT(rho[0][c] - std::abs(rho[1][c]) - std::abs(rho[2][c]), 1.e-8);
                EXPECT_GT(rho[2][c], .99);
            }
        }
}

TEST(CudaMhdSubcycle, ThreeDimensionalSplitEdgePreservesUniformCurl) {
    if (!astro_cuda::available()) GTEST_SKIP();
    using Grid = amr::MHD<3, 3>;
    using Box = amr::Region<3>;
    // Keep two complete level-one cells between the nested box and
    // level zero, so each coarse neighbor has a full sibling group.
    Box const corner(3), inner(2, 4);
    Grid::Layout layout{{2, amr::refine(inner)}};
    for (auto const &box : amr::subtract(Box(4), corner))
        layout.push_back({0, box});
    for (auto const &box : amr::subtract(amr::refine(corner), inner))
        layout.push_back({1, box});
    for (bool ader : {false, true}) {
        Settings const options(ader, MhdCleaning::ct, RiemannSolver::hll);
        // All three electric components are nonzero. Losing a quadrant
        // can change the curl without breaking the divergence constraint.
        std::array<double, 3> const b{.41, -.32, .65};
        auto const u = Grid::State::fromPrimitive(1.1, {.3, -.1, -.2}, .9, b);
        Grid grid(4, 2);
        grid.initialize([&](auto const &) { return u; },
            [](auto const &) { return std::array<double, 3>{}; }, b);
        ASSERT_TRUE(grid.regrid(layout));
        twoSteps(grid, TimeStepping::subcycle);
        EXPECT_EQ(grid.lastFineSteps(), 4);
        double worst = 0.;
        for (std::size_t p = 0; p < grid.size(); ++p)
            for (int f = 0; f < u.fieldCount(); ++f)
                for (std::size_t m = 0; m < grid.state(p)[f].size(); ++m)
                    for (double value : grid.state(p)[f][m])
                        worst = std::max(worst, difference(value, m ? 0. : u[f]));
        EXPECT_LT(worst, 2.e-12);
    }
}

TEST(CudaMhdSubcycle, GlmDampingWithEmptyBaseLevelAndWarmHostEdit) {
    if (!astro_cuda::available()) GTEST_SKIP();
    using Grid = amr::MHD<2, 3>;
    for (bool ader : {false, true}) {
        Settings const options(ader, MhdCleaning::glm, RiemannSolver::hll);
        Grid grid(4, 2);
        grid.initialize([](auto const &) {
            return Grid::State::fromPrimitive(1., {}, 1., {}, .25);
        }, [](auto const &) { return std::array{0.}; }, {});
        ASSERT_TRUE(grid.regrid({{1, amr::Region<2>(8)}}));
        auto cpu = grid;
        double time = 0.;
        double const speed = std::sqrt(Grid::State::adiabaticIndex());
        double const dt = .125 / ((10 + Grid::State::kDamping) * speed);
        double const z = dt * Grid::State::kDamping * speed * 8;
        double const decay = 1 - z + z * z * (.5 - z / 6);
        for (bool warm : {false, true}) {
            double const psi = warm ? -.125 : .25;
            if (warm) {
                grid.state(0)[Grid::State::kPsi][0] = psi;
                cpu.state(0)[Grid::State::kPsi][0] = psi;
            }
            double const start = time;
            advancePair(cpu, grid, TimeStepping::subcycle, time, 1., warm);
            EXPECT_NEAR(time - start, dt, 1.e-14);
            EXPECT_EQ(grid.lastFineSteps(), 1);
            for (double value : grid.state(0).getPsi()[0])
                EXPECT_NEAR(value, psi * decay, 3.e-14);
        }
    }
}

}    // namespace
