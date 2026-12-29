#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <stdexcept>
#include <utility>
#include <vector>

#include <gtest/gtest.h>

#include "../src/cuda_mhd_basis.hpp"
#include "../src/cuda_mhd_schedule.hpp"
#include "amr_mhd.hpp"
#include "cuda_backend.hpp"
#include "cuda_mhd_faces.hpp"
#include "mhd_problems.hpp"

namespace {
TEST(CudaMhd, ExactDyadicInverseWidths) {
    using astro_cuda::mhd::Geometry;
    static_assert(sizeof(Geometry<2>) == 20 && sizeof(Geometry<3>) == 28);
    for (int root = 2; root <= 32768; ++root) {
        double const inverseRoot = 1. / (1. / root);
        for (int scale = 1; root * scale <= 32768; scale *= 2) {
            Geometry<3> cell{};
            cell.scale = std::uint16_t(scale);
            double const h = 1. / (root * scale);
            ASSERT_EQ(std::bit_cast<std::uint64_t>(cell.inverseH(inverseRoot)),
                std::bit_cast<std::uint64_t>(1. / h)) << root << ' ' << scale;
        }
    }
}

TEST(CudaMhd, HangingTracePassesPreserveConflicts) {
    astro_cuda::mhd::StagePlan plan;
    plan.hanging = {{0, 12, 1, 0, 0}, {0, 24, 1, 1, 0}, {14, 36, 2, 0, 0},
        {42, 26, 1, 1, 0}, {50, 0, 1, 0, 0}, {36, 60, 1, 0, 0}, {72, 84, 1, 0, 0}};
    astro_cuda::mhd::scheduleTraces<2>(plan);
    // Sibling reads of 0 and the independent final face run together.
    // Pass two waits on a read of 14 and overwrites at 26 and 0.
    // The third pass reads the strided result of the second at 36.
    EXPECT_EQ(plan.hangingEnds, (std::vector<int>{3, 6, 7}));
    std::vector<int> targets;
    for (auto const &f : plan.hanging)
        targets.push_back(f.to);
    EXPECT_EQ(targets, (std::vector<int>{12, 24, 84, 36, 26, 0, 60}));
}

TEST(CudaMhd, InteriorEnergyProjectionMatchesHostStage) {
    using A = amr::PotentialBasis<3, 3>;
    auto const op = astro_cuda::mhd::makeInteriorProjection();
    ASSERT_EQ(op.count, op.rows);
    A::Potential p{};
    for (int j = 0; j < int(p.size()); ++j)
        p[j] = std::sin(1.7 * (j + 1));
    auto projected = p;
    for (int r = 0; r < op.count; ++r) {
        double delta = 0;
        for (int k = 0; k < op.length[r]; ++k)
            delta = std::fma(op.coefficient[k][r], p[op.source[k][r]], delta);
        projected[op.target[r]] += delta;
    }
    for (double h : {1., .125, 1. / 19}) {
        auto expected = p;
        A::minimizeInteriorEnergy(expected, A::curl(p, {1., -.25, .5}, h), h);
        for (int i = 0; i < int(p.size()); ++i)
            EXPECT_NEAR(projected[i], expected[i], 3.e-15);
    }
}

template <int D, int N>
void compare(MhdCleaning cleaning, RiemannSolver solver, bool refine, int width = 4) {
    struct Restore {
        Options::Hydro saved = globalOptions.hydro;
        ~Restore() {
            globalOptions.hydro = saved;
        }
    } restore;
    globalOptions.hydro.integrator = "rk";
    globalOptions.hydro.mhdCleaning = cleaning;
    globalOptions.hydro.mhdSolver = solver;
    auto run = [&](astro_cuda::Mode mode) {
        astro_cuda::ScopedMode const scope(mode);
        amr::MHD<D, N> grid(width, 1);
        grid.initialize([](auto const &x) {
            if constexpr (D == 2)
                return mhd::alfvenWave(x);
            else
                return mhd::alfvenWave3D(x);
        }, [](auto const &x) { return mhd::alfvenPotential(x); }, mhd::alfvenBackground<D>);
        if (refine) {
            amr::Region<D> const corner(2);
            typename amr::MHD<D, N>::Layout layout;
            for (auto const &box : amr::subtract(amr::Region<D>(width), corner))
                layout.push_back({0, box});
            layout.push_back({1, amr::refine(corner)});
            grid.regrid(layout);
        }
        auto const before = grid.totals();
        auto const count = astro_cuda::mhd::completedSteps();
        auto dt = grid.advance(0, 1, refine ? amr::TimeStepping::subcycle :
                                             amr::TimeStepping::synchronized);
        if (refine)
            dt += grid.advance(dt, 1, amr::TimeStepping::subcycle);
        EXPECT_EQ(astro_cuda::mhd::completedSteps() - count,
            mode == astro_cuda::Mode::gpu ? (refine ? 2u : 1u) : 0u);
        auto const after = grid.totals();
        for (std::size_t f = 0; f < after.size(); ++f)
            EXPECT_NEAR(before[f], after[f], 2.e-12);
        if (cleaning == MhdCleaning::ct) {
            EXPECT_LT(grid.maxMagneticDivergence(), 2.e-12);
            EXPECT_LT(grid.maxNormalJump(), 2.e-12);
        }
        return std::pair(dt, std::move(grid));
    };
    auto const [dt, reference] = run(astro_cuda::Mode::cpu);
    auto const [step, actual] = run(astro_cuda::Mode::gpu);
    ASSERT_GT(dt, 0.);
    ASSERT_NEAR(dt, step, 1.e-14);
    ASSERT_EQ(reference.size(), actual.size());
    double largest = 0;
    for (std::size_t p = 0; p < reference.size(); ++p) {
        if (cleaning == MhdCleaning::ct) {
            // The projected magnetic modes omit the highest curl modes.
            // Compare every evolved potential DOF, including edge traces.
            auto const &x = reference.potential(p);
            auto const &y = actual.potential(p);
            ASSERT_EQ(x.size(), y.size());
            for (std::size_t c = 0; c < x.size(); ++c)
                for (std::size_t k = 0; k < x[c].size(); ++k) {
                    ASSERT_TRUE(std::isfinite(y[c][k]));
                    largest = std::max(largest, std::abs(x[c][k] - y[c][k]));
                }
        }
        for (int f = 0; f < 9; ++f)
            for (std::size_t m = 0; m < reference.state(p)[f].size(); ++m) {
                auto const &x = reference.state(p)[f][m];
                auto const &y = actual.state(p)[f][m];
                for (std::size_t c = 0; c < x.size(); ++c) {
                    ASSERT_TRUE(std::isfinite(y[c]));
                    largest = std::max(largest, std::abs(x[c] - y[c]));
                }
            }
    }
    EXPECT_LT(largest, 2.e-11);
}

auto twoCellDevice() {
    using namespace astro_cuda::mhd;
    auto const basis = makeBasis<2, 2>([](std::array<double, 9> modes, int) {
        using Mat = dg_detail::QuadratureMatrices<3, 3, Quadrature::gaussLobatto>;
        dg_detail::sweep<Mat::synthesis>(1, 3, modes.data(), modes.data());
        dg_detail::sweep<Mat::synthesis>(3, 1, modes.data(), modes.data());
        return modes;
    });
    return Device<2, 2>::create(basis, 2);
}

TEST(CudaMhd, DirectBatchAcceptsPhysicalStatesAndMatchesFaceSolver) {
    if (!astro_cuda::available())
        GTEST_SKIP();
    using namespace astro_cuda::mhd;
    using Gas = MHDState<double, 2>;
    auto device = twoCellDevice();
    auto const check = [&](Gas const &left, Gas const &right, int axis, double ch) {
        Input<2, 2> input[2]{};
        Result<2, 2> output[2];
        for (auto &cell : input) {
            cell.inverseH = 1;
            cell.neighbor[0] = cell.neighbor[1] = -1;
        }
        input[0].neighbor[axis] = 1;
        for (int f = 0; f < 9; ++f) {
            input[0].modal[f][0] = left[f];
            input[1].modal[f][0] = right[f];
        }
        Parameters p{Gas::adiabaticIndex(), ch, Gas::kDamping, {left[5], left[6], 0}, ch == 0, true};
        double bounds[2];
        // Direct calls cannot silently recover by repeating the batch on the CPU.
        ASSERT_TRUE(device->apply(input, 2, p, nullptr, bounds));
        for (int d = 0; d < 2; ++d) {
            auto const l = left.eigenvalues(d), r = right.eigenvalues(d);
            double const expected = std::max({-l.lower(), l.upper(), -r.lower(), r.upper()});
            EXPECT_NEAR(bounds[d], expected, 1.e-13 * expected);
        }
        for (auto solver : {RiemannSolver::hlld, RiemannSolver::hll}) {
            p.hlld = solver == RiemannSolver::hlld;
            ASSERT_TRUE(device->apply(input, 2, p, output, nullptr));
            auto const expected = solveRiemannProblem(left, right, axis, ch, solver);
            for (int f = 0; f < 9; ++f)
                for (double value : output[0].flux[axis][f])
                    EXPECT_NEAR(value, expected[f], 1.e-13 * std::max(1., std::abs(expected[f])));
        }
        input[1].modal[4][0] = 0;
        EXPECT_FALSE(device->apply(input, 2, p, nullptr, bounds));
    };
    // Coincident fast and rotational waves at a stationary CT contact.
    check(Gas::fromPrimitive(1, {}, .6, {2, 0, 0}), Gas::fromPrimitive(4, {}, .6, {2, 0, 0}), 0, 0);
    // Strong expansion requires local HLL fallback.
    check(Gas::fromPrimitive(1, {0, -3, 0}, .6, {.25, .5, 0}),
        Gas::fromPrimitive(2, {0, 3, 0}, .6, {.25, .5, 0}), 1, 8);
    // The physical wave speed fits even though its square would overflow.
    check(Gas::fromPrimitive(0x1p-600, {}, 0x1p450, {}),
        Gas::fromPrimitive(0x1p-599, {}, 0x1p450, {}), 0, 0x1p526);
}

TEST(CudaMhd, CflHandoffAndCompactGatherMatchRawTerms) {
    if (!astro_cuda::available())
        GTEST_SKIP();
    using namespace astro_cuda::mhd;
    using Gas = MHDState<double, 2>;
    auto device = twoCellDevice();
    // Keep the first CFL batch intact while the excess batches stream.
    using Gpu = Device<2, 2>;
    Geometry<2> const geometry[2]{{{1, 0}, {}}, {{}, {1, 0}}};
    Parameters p{Gas::adiabaticIndex(), 0., Gas::kDamping, {}, false, true};
    std::array<double, 2 * Gpu::glmSize> packed{};
    std::array<double, 2 * Gpu::glmSize + 1> output{};
    double speeds[2];
    auto const initial = Gas::fromPrimitive(1., {.125, 0., 0.}, 1., {.25, .5, 0.});
    for (int b = 0; b < 16; ++b) {
        // A later upload must not change the retained first batch's scale.
        device->addBatch(geometry, 2, false, 1. + b);
        for (int i = 0; i < 2; ++i) {
            for (int f = 0; f < 9; ++f)
                packed[i * Gpu::glmSize + 3 * f] = initial[f];
            packed[i * Gpu::glmSize + 12] += b * .1;
        }
        ASSERT_TRUE(device->applyPacked(b, 0, 2, packed.data(), p, nullptr, speeds));
    }
    ASSERT_TRUE(device->retained(0));
    EXPECT_FALSE(device->retained(15));
    p.ch = 2.;
    auto const before = astro_cuda::transfers();
    ASSERT_TRUE(device->applyPacked(0, 0, 2, nullptr, p, output.data(), nullptr));
    EXPECT_EQ(astro_cuda::transfers().uploads, before.uploads);
    EXPECT_EQ(astro_cuda::transfers().downloads - before.downloads, 1u);
    EXPECT_FALSE(device->retained(0));
    EXPECT_THROW(device->applyPacked(0, 0, 2, nullptr, p, output.data(), nullptr), std::logic_error);
    ASSERT_TRUE(device->retained(1));
    device->invalidate();
    EXPECT_FALSE(device->retained(1));
    packed[12] = 0.;
    EXPECT_FALSE(device->applyPacked(0, 0, 2, packed.data(), p, nullptr, speeds));
    EXPECT_FALSE(device->retained(0));

    // Compare both sides of the compact gather to the independently
    // exported raw volume and Riemann solve plus the host DG lifts.
    Input<2, 2> input[2]{};
    Result<2, 2> raw[2];
    for (int i = 0; i < 2; ++i) {
        input[i].inverseH = 1.;
        input[i].neighbor[0] = i ? -1 : 1;
        input[i].neighbor[1] = -1;
        for (int f = 0; f < 9; ++f)
            input[i].modal[f][0] = initial[f];
    }
    ASSERT_TRUE(device->apply(input, 2, p, raw, nullptr));
    for (int f = 0; f < 9; ++f) {
        std::array<double, 3> flux;
        std::copy_n(raw[0].flux[0][f], 3, flux.begin());
        auto const modal = dgAnalyze<double, 1, 2, Quadrature::gaussLobatto>(flux);
        for (int i = 0; i < 2; ++i) {
            int const sign = i ? -1 : 1;
            auto const lift = dgLift<double, 2, 2>(dg::toFace(0, sign), modal);
            for (int m = 0; m < 3; ++m)
                EXPECT_NEAR(output[i * Gpu::glmSize + 3 * f + m],
                    raw[i].residual[f][m] - (2 * sign) * lift[m], 1.e-13);
        }
    }
}

TEST(CudaMhd, RejectedStagesConsumeOnlyTheirOwnCflInput) {
    if (!astro_cuda::available())
        GTEST_SKIP();
    using namespace astro_cuda::mhd;
    using Gas = MHDState<double, 2>;
    auto device = twoCellDevice();
    // This isolated face drains the entire left cell for a large step.
    // There is no host recovery in the direct device interface.
    Geometry<2> const geometry[2]{{{1, 0}, {}}, {{}, {1, 0}}};
    device->addBatch(geometry, 2, false, 1.);
    device->prepare({}, FacePlan<2, 2>{});
    Parameters p{Gas::adiabaticIndex(), 2., Gas::kDamping, {}, false, false};
    constexpr int width = Device<2, 2>::glmSize;
    std::array<double, 2 * width> packed{};
    std::array<double, 2 * width + 1> out{};
    auto const initial = Gas::fromPrimitive(1., {1., 0., 0.}, 1., {});
    for (int f = 0; f < 9; ++f)
        packed[3 * f] = packed[width + 3 * f] = initial[f];
    double speed[2];
    auto const count = completedSteps();
    ASSERT_TRUE(device->applyPacked(0, 0, 2, packed.data(), p, nullptr, speed));
    EXPECT_FALSE(device->advance(p, 2., false, out.data()));
    EXPECT_EQ(completedSteps(), count);
    EXPECT_FALSE(device->retained(0));
    EXPECT_THROW(device->advance(p, .001, false, out.data()), std::logic_error);
    ASSERT_TRUE(device->applyPacked(0, 0, 2, packed.data(), p, nullptr, speed));
    EXPECT_TRUE(device->advance(p, .001, false, out.data()));
    EXPECT_EQ(completedSteps(), count + 1);
}

TEST(CudaMhd, PositivityRescalesPhysicalNearVacuumSlope) {
    if (!astro_cuda::available())
        GTEST_SKIP();
    struct Restore {
        Options::Hydro saved = globalOptions.hydro;
        ~Restore() {
            globalOptions.hydro = saved;
        }
    } restore;
    using Grid = amr::MHD<2, 2>;
    using astro_cuda::Mode;
    using astro_cuda::ScopedMode;
    globalOptions.hydro.integrator = "rk";
    globalOptions.hydro.mhdSolver = RiemannSolver::hll;
    for (auto const cleaning : {MhdCleaning::ct, MhdCleaning::glm}) {
        globalOptions.hydro.mhdCleaning = cleaning;
        Grid grid(4, 0);
        grid.initialize([](auto const &) {
            return Grid::State::fromPrimitive(1., {}, 1., {});
        }, [](auto const &) { return std::array{0.}; }, {});
        // Positive at every node, but below the interior density margin.
        // A tiny step isolates the bisection from the transport update.
        grid.state(0)[3][1][0] = 1. - 1.e-12;
        auto reference = grid;
        {
            ScopedMode const cpu(Mode::cpu);
            ASSERT_DOUBLE_EQ(reference.advance(0., 1.e-20), 1.e-20);
        }
        ScopedMode const gpu(Mode::gpu);
        auto const count = astro_cuda::mhd::completedSteps();
        ASSERT_DOUBLE_EQ(grid.advance(0., 1.e-20), 1.e-20);
        ASSERT_EQ(astro_cuda::mhd::completedSteps(), count + 1);
        auto const &rho = grid.state(0)[3];
        EXPECT_GT(rho[0][0] - std::abs(rho[1][0]) - std::abs(rho[2][0]), 1.e-8);
        for (int f = 0; f < 9; ++f)
            for (int m = 0; m < 3; ++m)
                for (size_t i = 0; i < grid.cells(); ++i)
                    EXPECT_NEAR(grid.state(0)[f][m][i], reference.state(0)[f][m][i], 2.e-12);
    }
}

TEST(CudaMhd, WarmAdvanceKeepsLayoutAndReadsCurrentLimitedState) {
    if (!astro_cuda::available())
        GTEST_SKIP();
    struct Restore {
        Options::Hydro saved = globalOptions.hydro;
        ~Restore() {
            globalOptions.hydro = saved;
        }
    } restore;
    using Grid = amr::MHD<2, 2>;
    using Gpu = astro_cuda::mhd::Device<2, 2>;
    using astro_cuda::Mode;
    using astro_cuda::ScopedMode;
    ScopedMode const gpu(Mode::gpu);
    globalOptions.hydro.integrator = "rk";
    globalOptions.hydro.mhdSolver = RiemannSolver::hll;
    for (auto const cleaning : {MhdCleaning::ct, MhdCleaning::glm}) {
        globalOptions.hydro.mhdCleaning = cleaning;
        Grid grid(4, 0);
        grid.initialize([](auto const &) {
            return Grid::State::fromPrimitive(1., {.125, 0., 0.}, 1., {.125, .25, .125});
        }, [](auto const &) { return std::array{0.}; }, {.125, .25}, true);
        auto const step = [&](Grid &mesh, bool cold) {
            auto const before = astro_cuda::transfers();
            auto const completed = astro_cuda::mhd::completedSteps();
            EXPECT_DOUBLE_EQ(mesh.advance(0., .001), .001);
            auto const after = astro_cuda::transfers();
            EXPECT_EQ(astro_cuda::mhd::completedSteps(), completed + 1);
            // One CFL upload feeds every RK stage. Only the speed bound
            // and accepted final state cross back to the host.
            std::size_t const values = mesh.useCT() ? Gpu::ctSize : Gpu::glmSize;
            EXPECT_EQ(after.downloads - before.downloads, 2u);
            if (cold) {
                EXPECT_GT(after.uploads - before.uploads, 1u);
            } else {
                EXPECT_EQ(after.uploads - before.uploads, 1u);
                EXPECT_EQ(after.bytesToDevice - before.bytesToDevice,
                    mesh.cells() * values * sizeof(double));
            }
        };
        auto &state = grid.state(0);
        step(grid, true);
        {
            ScopedMode const cpu(Mode::cpu);
            EXPECT_DOUBLE_EQ(grid.advance(0., .001), .001);
        }
        // A reference predating both advances can still modify the host data.
        state[4][0][0] += .2;
        state[7][0][1] -= .05;
        auto reference = grid;
        auto copy = grid;
        {
            ScopedMode const cpu(Mode::cpu);
            EXPECT_DOUBLE_EQ(reference.advance(0., .001), .001);
        }
        step(grid, false);
        step(copy, true);
        for (int f = 0; f < 9; ++f)
            for (int m = 0; m < 3; ++m)
                for (size_t i = 0; i < grid.cells(); ++i) {
                    double const expected = reference.state(0)[f][m][i];
                    EXPECT_NEAR(grid.state(0)[f][m][i], expected, 2.e-12);
                    EXPECT_NEAR(copy.state(0)[f][m][i], expected, 2.e-12);
                }
        // An equal-sized replacement can have different face connectivity.
        auto const [a, b] = amr::Region<2>(4).split(0, 2);
        ASSERT_TRUE(grid.regrid({{0, a}, {0, b}}));
        step(grid, true);
    }
}

TEST(CudaMhd, ResidentLayoutAboveStreamingBatchLimit) {
    if (!astro_cuda::available())
        GTEST_SKIP();
    // A complete resident layout bypasses the streaming cut at cell 4096.
    compare<2, 2>(MhdCleaning::glm, RiemannSolver::hlld, false, 68);
}

TEST(CudaMhd, AlfvenVolumeFluxAndDivergence) {
    if (!astro_cuda::available())
        GTEST_SKIP();
    compare<2, 2>(MhdCleaning::ct, RiemannSolver::hll, false);
    compare<2, 3>(MhdCleaning::glm, RiemannSolver::hlld, false);
    compare<3, 3>(MhdCleaning::ct, RiemannSolver::hlld, false);
}

TEST(CudaMhd, SubcyclingAcrossMortars) {
    if (!astro_cuda::available())
        GTEST_SKIP();
    compare<2, 3>(MhdCleaning::ct, RiemannSolver::hlld, true);
    compare<3, 3>(MhdCleaning::glm, RiemannSolver::hll, true);
}
}    // namespace
