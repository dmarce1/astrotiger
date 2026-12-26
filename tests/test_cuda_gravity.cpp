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
        auto const result = device.solve(rho);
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
        std::reverse(rho.begin(), rho.end());
    }
}

TEST(CudaGravity, AdaptiveMultigridMatchesScalarIncludingHalos) {
    if (!astro_cuda::available())
        GTEST_SKIP() << "CUDA device unavailable";
    compareGravity(2, 2, Boundary::periodic, 0);
    for (int order : {2, 4}) {
        compareGravity(32, order, Boundary::periodic, 0);
        compareGravity(16, order, Boundary::multipole, 0);
#ifdef ASTROTIGER_JAMES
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
#ifdef ASTROTIGER_JAMES
        compareGravity(16, order, Boundary::james, 2);
#endif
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

}    // namespace
