#include <algorithm>
#include <cmath>
#include <cstddef>
#include <stdexcept>
#include <vector>

#include <gtest/gtest.h>

#include "cuda_backend.hpp"
#include "cuda_gravity.hpp"
#include "gravity.hpp"

namespace {

using astro_cuda::Mode;
using astro_cuda::ScopedMode;
using gravity::Boundary;

TEST(CudaGravity, RejectsUnsupportedHierarchyBeforeAllocation) {
    for (bool periodic : {false, true}) {
        EXPECT_THROW(astro_cuda::Gravity(6, 2, periodic), std::invalid_argument);
        EXPECT_THROW(astro_cuda::Gravity(4, 3, periodic), std::invalid_argument);
        EXPECT_THROW(astro_cuda::Gravity(2, 4, periodic), std::invalid_argument);
        EXPECT_THROW(astro_cuda::Gravity(0, 2, periodic), std::invalid_argument);
        EXPECT_THROW(astro_cuda::Gravity(-4, 4, periodic), std::invalid_argument);
        EXPECT_THROW(astro_cuda::Gravity(8192, 4, periodic), std::invalid_argument);
        EXPECT_THROW(astro_cuda::Gravity(1 << 30, 2, periodic), std::invalid_argument);
    }
}

void compareGravity(int n, int order, Boundary boundary, int fixed) {
    SCOPED_TRACE(::testing::Message() << n << "^3, order=" << order
                                     << ", boundary=" << int(boundary) << ", cycles=" << fixed);
    gravity::Options const options{.boundary = boundary,
        .order = order,
        .tolerance = fixed ? 0.75 : 1.e-10,
        .symmetricCycles = fixed,
        .simdSmoother = false};
    ScopedMode const cpu(Mode::cpu);
    gravity::Solver reference(n, 1., options);
    ScopedMode const gpu(Mode::gpu);
    gravity::Solver device(n, 1., options);

    // Exercise all colors, wraparound and a second solve on the same buffers.
    std::vector<double> rho(std::size_t(n) * n * n);
    rho[(n / 2 * n + n / 2) * n + n / 2] = 1;
    rho[(n / 2 - 1) * n * n + n / 2] = .625;
    if (boundary != Boundary::multipole)
        rho.front() = .25;
    for (int run = 0; run < 2; ++run) {
        auto const expected = reference.solve(rho);
        auto const before = astro_cuda::transfers();
        auto const result = device.solve(rho);
        auto const after = astro_cuda::transfers();
        // One source per solve, one exterior shell for isolated boundaries.
        // A James screen adds an interior face download but no volume copy.
        std::size_t const p = boundary == Boundary::periodic ? n : n + order;
        std::size_t const screen = boundary == Boundary::james ? 3 * order * n * n : 0;
        std::size_t const checks = fixed ? 1 + (boundary == Boundary::james)
                                         : result.final.cycles + result.screening.cycles;
        EXPECT_EQ(after.uploads - before.uploads, boundary == Boundary::periodic ? 1u : 2u);
        EXPECT_EQ(after.downloads - before.downloads, 1 + (screen != 0) + checks);
        EXPECT_EQ(after.bytesToDevice - before.bytesToDevice, sizeof(double) * p * p * p);
        EXPECT_EQ(after.bytesToHost - before.bytesToHost,
            sizeof(double) * (p * p * p + screen + checks));
        EXPECT_EQ(result.outsideExpansion, expected.outsideExpansion);
        EXPECT_EQ(result.final.cycles, expected.final.cycles);
        EXPECT_EQ(result.screening.cycles, expected.screening.cycles);
        EXPECT_NEAR(result.final.relativeResidual, expected.final.relativeResidual, 2.e-12);
        EXPECT_NEAR(result.screening.relativeResidual, expected.screening.relativeResidual, 2.e-12);
        double maxError = 0, maxForceError = 0;
        int const halo = order / 2;
        for (int i = -halo; i < n + halo; ++i)
            for (int j = -halo; j < n + halo; ++j)
                for (int k = -halo; k < n + halo; ++k) {
                    double const delta = device.potential(i, j, k) - reference.potential(i, j, k);
                    ASSERT_TRUE(std::isfinite(delta));
                    maxError = std::max(maxError, std::abs(delta));
                    if (i < 0 || j < 0 || k < 0 || i >= n || j >= n || k >= n)
                        continue;
                    auto const a = reference.acceleration(i, j, k);
                    auto const b = device.acceleration(i, j, k);
                    for (int d = 0; d < 3; ++d)
                        maxForceError = std::max(maxForceError, std::abs(a[d] - b[d]));
                }
        EXPECT_LT(maxError, 2.e-12);
        EXPECT_LT(maxForceError, 2.e-11);
        if (run == 0) {
            // A vanishing source between two nonzero solves must discard
            // the previous result, including periodic corners, on the host.
            auto input = device.scalarSource();
            std::fill(input.begin(), input.end(), boundary == Boundary::periodic ? 1. : 0.);
            auto const empty = device.solve(input);
            EXPECT_EQ(empty.final.cycles, 0);
            EXPECT_EQ(empty.screening.cycles, 0);
            EXPECT_EQ(astro_cuda::transfers().uploads, after.uploads);
            EXPECT_EQ(astro_cuda::transfers().downloads, after.downloads);
            for (int i = -halo; i < n + halo; ++i)
                for (int j = -halo; j < n + halo; ++j)
                    for (int k = -halo; k < n + halo; ++k)
                        ASSERT_EQ(device.potential(i, j, k), 0.);
        }
        std::reverse(rho.begin(), rho.end());
    }
}

TEST(CudaGravity, AdaptiveMultigridMatchesScalarIncludingHalos) {
    if (!astro_cuda::available())
        GTEST_SKIP() << "CUDA device unavailable";
    compareGravity(2, 2, Boundary::periodic, 0);
    compareGravity(4, 4, Boundary::multipole, 0);
#ifdef OCTOII_JAMES
    compareGravity(4, 4, Boundary::james, 0);
#endif
    for (int order : {2, 4}) {
        compareGravity(32, order, Boundary::periodic, 0);
        compareGravity(16, order, Boundary::multipole, 0);
#ifdef OCTOII_JAMES
        compareGravity(16, order, Boundary::james, 0);
#endif
    }
}

TEST(CudaGravity, SymmetricTransferMatchesBeforeConvergence) {
    if (!astro_cuda::available())
        GTEST_SKIP() << "CUDA device unavailable";
    for (int order : {2, 4}) {
        compareGravity(16, order, Boundary::periodic, 1);
        compareGravity(32, order, Boundary::periodic, 3);
#ifdef OCTOII_JAMES
        compareGravity(16, order, Boundary::james, 2);
#endif
    }
}

TEST(CudaGravity, ZeroNormReportsZeroAfterCheckingTheResidual) {
    if (!astro_cuda::available())
        GTEST_SKIP() << "CUDA device unavailable";
    using Pass = astro_cuda::Gravity::Pass;
    constexpr int n = 4;
    std::vector<double> const rhs(n * n * n, 0.);
    for (int order : {2, 4}) {
        SCOPED_TRACE(order);
        astro_cuda::Gravity periodic(n, order, true);
        int const side = n + order;
        std::vector<double> phi(side * side * side, 17.);
        for (int fixed : {0, 2}) {
            SCOPED_TRACE(fixed);
            std::fill(phi.begin(), phi.end(), 17.);
            auto const [cycles, relative] = periodic.solvePass(
                Pass::compactPeriodic, phi.data(), rhs.data(), 0., 1.e-10, 2, fixed);
            EXPECT_EQ(cycles, fixed ? fixed : 1);
            EXPECT_EQ(relative, 0.);
            EXPECT_TRUE(std::all_of(phi.begin(), phi.begin() + rhs.size(),
                [](double x) { return x == 0.; }));
            EXPECT_EQ(phi[rhs.size()], 17.);
        }

        // A zero volume source alone does not imply a zero exterior problem.
        astro_cuda::Gravity isolated(n, order, false);
        std::fill(phi.begin(), phi.end(), 0.);
        int const h = order / 2;
        phi[((h - 1) * side + h) * side + h] = 1.;
        EXPECT_THROW(isolated.solve(phi.data(), rhs.data(), 0., 1.e-10, 1, 0),
            std::runtime_error);
        std::fill(phi.begin(), phi.end(), 0.);
        auto const [cycles, relative] = isolated.solve(phi.data(), rhs.data(), 0., 1.e-10, 1, 0);
        EXPECT_EQ(cycles, 1);
        EXPECT_EQ(relative, 0.);
        EXPECT_TRUE(std::all_of(phi.begin(), phi.end(), [](double x) { return x == 0.; }));
    }
}

TEST(CudaGravity, FailedCycleLimitAndSubsequentReuse) {
    if (!astro_cuda::available())
        GTEST_SKIP() << "CUDA device unavailable";
    constexpr int n = 16;
    std::vector<double> phi((n + 4) * (n + 4) * (n + 4)), rhs(n * n * n);
    rhs[13] = 1;
    rhs[97] = -1;
    astro_cuda::Gravity solver(n, 4, true);
    EXPECT_THROW(solver.solve(phi.data(), rhs.data(), std::sqrt(2.), 1.e-12, 1, 0),
        std::runtime_error);
    auto const [cycles, relative] = solver.solve(phi.data(), rhs.data(), std::sqrt(2.), 1.e-10, 50, 0);
    EXPECT_GT(cycles, 1);
    EXPECT_LE(relative, 1.e-10);
}

TEST(CudaGravity, HermitePlanesAndAllGhostCorners) {
    if (!astro_cuda::available())
        GTEST_SKIP() << "CUDA device unavailable";
    constexpr int n = 8, cells = n * n * n;
    for (auto const boundary : {Boundary::periodic, Boundary::multipole}) {
        SCOPED_TRACE(::testing::Message() << "boundary=" << int(boundary));
        gravity::Options const options{.boundary = boundary, .order = 4, .hermiteDegree = 1};
        ScopedMode const cpu(Mode::cpu);
        gravity::Solver reference(n, 1., options);
        ScopedMode const gpu(Mode::gpu);
        gravity::Solver device(n, 1., options);
        // Several empty planes have nonzero harmonic forcing only in the
        // isolated case. Reuse the caller's input as output for both paths.
        auto const solve = [](gravity::Solver &solver) {
            auto source = solver.hermiteSources();
            std::fill(source.begin(), source.end(), 0.);
            source[(3 * n + 3) * n + 4] = 1.;
            source[(5 * n + 3) * n + 3] = .25;
            source[2 * cells + 17] = -.5;
            source[7 * cells + 23] = 1.5;
            return solver.solve(source);
        };
        auto const expected = solve(reference);
        auto const result = solve(device);
        EXPECT_EQ(result.final.cycles, expected.final.cycles);
        EXPECT_NEAR(result.final.relativeResidual, expected.final.relativeResidual, 2.e-12);
        for (int i = -1; i < n; i += 2)
            for (int j = -1; j < n; j += 2)
                for (int k = -1; k < n; k += 2) {
                    auto const a = reference.hermiteCell(i, j, k, 1);
                    auto const b = device.hermiteCell(i, j, k, 1);
                    for (int x = 0; x < 2; ++x)
                        for (int y = 0; y < 2; ++y)
                            for (int z = 0; z < 2; ++z)
                                for (int q = 0; q < 8; ++q) {
                                    double const value = a(x, y, z, q);
                                    ASSERT_NEAR(b(x, y, z, q), value,
                                        2.e-11 * std::max(1., std::abs(value)));
                                }
                }
    }
}

TEST(CudaGravity, ScreenedPassRequiresFreshGroundedState) {
    if (!astro_cuda::available())
        GTEST_SKIP() << "CUDA device unavailable";
    using Pass = astro_cuda::Gravity::Pass;
    constexpr int n = 8;
    std::vector<double> phi((n + 4) * (n + 4) * (n + 4)), rhs(n * n * n);
    rhs[13] = 1.;
    astro_cuda::Gravity solver(n, 4, false);
    auto const run = [&](Pass pass) {
        return solver.solvePass(pass, phi.data(), rhs.data(), 1., 1.e-10, 50, 0);
    };
    EXPECT_THROW(run(Pass::screened), std::logic_error);
    run(Pass::grounded);
    run(Pass::screened);
    EXPECT_THROW(run(Pass::screened), std::logic_error);
    run(Pass::grounded);
    run(Pass::exterior);
    EXPECT_THROW(run(Pass::screened), std::logic_error);
}

TEST(CudaGravity, FailedGroundedCheckDiscardsFeedbackAndReusesReductionBuffers) {
    if (!astro_cuda::available())
        GTEST_SKIP() << "CUDA device unavailable";
    using Pass = astro_cuda::Gravity::Pass;
    // Only two residual blocks. The last pass has 254 zero inputs.
    constexpr int n = 8;
    std::vector<double> rhs(n * n * n);
    rhs[13] = 1.;
    rhs[259] = -.625;
    for (int order : {2, 4}) {
        auto const p = n + order;
        std::vector<double> phi(p * p * p, 17.);
        auto const original = phi;
        astro_cuda::Gravity solver(n, order, false);
        double const norm = std::hypot(1., .625);
        auto const before = astro_cuda::transfers();
        EXPECT_THROW(solver.solvePass(Pass::grounded, phi.data(), rhs.data(), norm, 1.e-14, 1, 0),
            std::runtime_error);
        EXPECT_THROW(solver.solvePass(Pass::screened, phi.data(), rhs.data(), norm, 1.e-10, 50, 0),
            std::logic_error);
        auto const after = astro_cuda::transfers();
        EXPECT_EQ(after.uploads - before.uploads, 1u);
        EXPECT_EQ(after.bytesToDevice - before.bytesToDevice, sizeof(double) * rhs.size());
        EXPECT_EQ(after.downloads - before.downloads, 1u);
        EXPECT_EQ(after.bytesToHost - before.bytesToHost, sizeof(double));
        EXPECT_EQ(phi, original);

        for (int fixed : {0, 3}) {
            astro_cuda::Gravity fresh(n, order, false);
            auto const run = [&](astro_cuda::Gravity &g, std::vector<double> &output) {
                return g.solvePass(Pass::grounded, output.data(), rhs.data(), norm,
                    fixed ? .75 : 1.e-10, 50, fixed);
            };
            phi = original;
            auto expected = original;
            auto const reference = run(fresh, expected);
            auto const actual = run(solver, phi);
            EXPECT_EQ(actual, reference);
            EXPECT_EQ(phi, expected);
        }
    }
}

}    // namespace
