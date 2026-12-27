// Compare direct limiter reads with the public padded-grid reference.
#include <array>
#include <cstddef>
#include <experimental/simd>

#include <gtest/gtest.h>
#include <hpx/hpx_init.hpp>

#include "hyper_subgrid.hpp"

namespace {

// A prescribed continuation keeps a nonzero one-sided slope even for
// a one-cell grid. Depend on the physical mode, not its packed offset.
struct DensityBoundary {
    int mask;
    bool physical(int dim) const {
        return (mask & (1 << dim)) != 0;
    }

    void ghost(auto &edge, int dim, int side, double dx, int modes, auto powers) const {
        auto density = edge.getDensity();
        for (int m = 0; m < modes; ++m) {
            auto const p = powers(m);
            density[m] += side * dx * 0.019 * (1 + p[dim] + 3 * p[1 - dim]);
        }
        edge.setDensity(density);
    }
};

template <int width, Degree degree, typename Domain>
void checkUniformLimiter(Domain domain) {
    constexpr int order = 3;
    using Grid = HyperSubgrid<double, 2, width, order, Rk3Stage3<double>, EulerStateHLLC, degree,
        void, TransverseShocks<2>, Domain>;
    using Table = DgModeTable<double, 2, order, degree>;
    Grid grid;
    grid.domain = domain;
    // At rest with constant energy, density varies in the contact wave only.
    grid.initialize([](auto const &x) {
        EulerStateHLLC<double, 2> u(0.);
        u.setDensity(1. + 0.15 * x[0] * (1. + x[0]) * (1. + x[1] * (1. + x[1])) + .11 * x[1]);
        u.setEnergy(2.);
        u.setTau(1.);
        return u;
    });
    Box<2, int> const box(width);
    auto const &rho = grid.state().getDensity();
    auto expected = rho;
    for (std::size_t m = 1; m < expected.size(); ++m) expected[m] = 0.;
    for (int dim = 0; dim < 2; ++dim) {
        auto const padded = grid.createDoublePaddedSubgrid(dim);
        auto const layout = box.pad(dim, 1);
        auto const stride = layout.strides()[dim];
        forEach(box, [&](auto const &x) {
            auto const i = box.flatten(x);
            auto const j = layout.flatten(x);
            for (int low = 0; low < kDerivativeSize<2, order, degree>; ++low) {
                auto const [high, scale] = Table::pairs[dim][low];
                auto const &u = padded.getDensity()[Table::lowIndex(dim, low)];
                double const diff = minmod(u[j + stride] - u[j], u[j] - u[j - stride]);
                expected[high][i] += minmod(rho[high][i], scale * diff) / Table::directionCount[high];
            }
        });
    }
    grid.template applyLimiter<false>();
    for (std::size_t m = 0; m < expected.size(); ++m) {
        for (int i = 0; i < width * width; ++i) {
            EXPECT_NEAR(rho[m][i], expected[m][i], 2.e-13)
                << "width " << width << " mode " << m << " cell " << i;
        }
    }
}

TEST(Subgrid, UniformLimiterMatchesPaddedFaces) {
    char name[] = "uniform_limiter_test";
    char binding[] = "--hpx:use-process-mask";
    char *argv[] = {name, binding, nullptr};
    hpx::init_params params;
    params.cfg = {"hpx.os_threads=1", "hpx.stacks.small_size=1048576"};
    auto const run = [](int, char **) {
        constexpr int width = std::experimental::native_simd<double>::size() + 3;
        checkUniformLimiter<width, Degree::total>(PeriodicDomain{});
        for (int mask = 0; mask < 4; ++mask) {
            checkUniformLimiter<1, Degree::tensor>(DensityBoundary{mask});
            checkUniformLimiter<2, Degree::total>(DensityBoundary{mask});
            checkUniformLimiter<width, Degree::tensor>(DensityBoundary{mask});
        }
        return hpx::local::finalize();
    };
    EXPECT_EQ(hpx::init(run, 2, argv, params), 0);
}

}    // namespace
