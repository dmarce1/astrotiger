// Compare direct limiter reads with the public padded-grid reference.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <experimental/simd>
#include <limits>

#include <gtest/gtest.h>
#include <hpx/hpx_init.hpp>

#include "hyper_subgrid.hpp"
#include "limiter_range.hpp"
#include "options.hpp"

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
    // Enumerate Legendre modes by degree independently of the derivative
    // table, and read both modes from the padded snapshot.
    std::array const padded{grid.createDoublePaddedSubgrid(0).getDensity(),
        grid.createDoublePaddedSubgrid(1).getDensity()};
    forEach(box, [&](auto const &x) {
        auto const i = box.flatten(x);
        constexpr int highest = degree == Degree::total ? order - 1 : 2 * (order - 1);
        for (int power = highest; power > 0; --power) {
            bool changed = false;
            for (int px = 0; px < order; ++px) {
                int const py = power - px;
                if (py < 0 || py >= order) continue;
                auto const index = [=](int a, int b) {
                    if constexpr (degree == Degree::tensor) return a * order + b;
                    return dg_detail::gradedIndex(std::array{a, b});
                };
                int const high = index(px, py);
                double const original = rho[high][i];
                double means = original, faces = original;
                for (int d = 0; d < 2; ++d) {
                    int const k = d == 0 ? px : py;
                    if (k == 0) continue;
                    int const low = index(px - (d == 0), py - (d == 1));
                    auto const layout = box.pad(d, 1);
                    auto const j = layout.flatten(x);
                    for (int side : {-1, 1}) {
                        auto const neighbor = j + side * layout.strides()[d];
                        double const diff = side * (padded[d][low][neighbor] - rho[low][i]) *
                            (1. / (2 * k - 1));
                        means = minmod(means, diff);
                        faces = minmod(faces, diff - padded[d][high][neighbor]);
                    }
                }
                double const kept = std::abs(means) > std::abs(faces) ? means : faces;
                expected[high][i] = kept;
                changed |= std::abs(kept - original) > std::numeric_limits<double>::epsilon() *
                    std::max(std::abs(original), rho[0][i]);
            }
            if (!changed) break;
        }
    });
    grid.template applyLimiter<false>();
    for (std::size_t m = 0; m < expected.size(); ++m) {
        for (int i = 0; i < width * width; ++i) {
            EXPECT_NEAR(rho[m][i], expected[m][i], 2.e-13)
                << "width " << width << " mode " << m << " cell " << i;
        }
    }
}

class DgLimiter : public testing::Test {
    double const saved = getOptions().hydro.fuShuThreshold;
    void TearDown() override { globalOptions.hydro.fuShuThreshold = saved; }

protected:
    using Grid = HyperSubgrid<double, 1, 18, 4, Rk10Stage4<double>, EulerStateHLLC>;

    static auto &uniform(Grid &grid, double threshold, double speed = 0.) {
        globalOptions.hydro.fuShuThreshold = threshold;
        auto &u = grid.prepareStage(0);
        u[0][0] = 2 * speed;
        u[1][0] = 2.;
        u[2][0] = 3. + speed * speed;
        u[3][0] = 1.;
        return u;
    }
};

TEST_F(DgLimiter, KineticHalfSquareKeepsConstantStatesAndSubnormalCorrections) {
    globalOptions.hydro.fuShuThreshold = 0.;
    limiter_range::check([](auto &grid, auto &) {
        grid.template applyLimiter<false>();
        return true;
    });
}

template <typename T>
void checkHalfSquares(T tiny) {
    using Pack = std::experimental::fixed_size_simd<T, 4>;
    using State = EulerStateHLLC<Pack, 1>;
    T const large = std::ldexp(T(1), std::numeric_limits<T>::max_exponent / 2);
    T const below = std::nextafter(large, T(0));
    std::array const speed{large, -below, tiny, T(-1.125)};
    State mean;
    mean[0] = Pack([&](auto i) { return speed[i]; });
    mean[1] = Pack(1);
    typename State::PrimitiveJumps const frame(mean);
    std::array const expected{(T(.5) * large) * large, T(.5) * (below * below),
        2 * std::numeric_limits<T>::denorm_min(), T(.5) * (speed[3] * speed[3])};
    auto const jump = frame.recompose(frame.decompose(State{}));
    using Scalar = EulerStateHLLC<T, 1>;
    for (int i = 0; i < 4; ++i) {
        Scalar cell;
        cell[0] = speed[i];
        cell[1] = T(1);
        typename Scalar::PrimitiveJumps const one(cell);
        EXPECT_EQ(one.kinetic, expected[i]);
        EXPECT_EQ(frame.kinetic[i], expected[i]);
        EXPECT_EQ(jump[2][i], T(0));
    }
}

TEST(DgPrimitiveJumps, LargeAndSubnormalSquaresShareOnePack) {
    checkHalfSquares(0x1.2p-536);
    checkHalfSquares(0x1.ap-74f);
}

TEST_F(DgLimiter, CubicPrimitiveJumpsCommuteWithGalileanBoost) {
    for (double threshold : {0., .03}) {
        for (double v : {0., 64., -64.}) {
            SCOPED_TRACE(threshold);
            SCOPED_TRACE(v);
            Grid grid;
            auto &u = uniform(grid, threshold, v);
            constexpr int i = 4;
            // The two neighboring quadratics support only rho*dv and tau.
            // The cubic density perturbation also triggers the optional gate.
            for (int sign : {-1, 1}) {
                u[0][2][i + sign] = sign / 8.;
                u[2][2][i + sign] = sign * v / 8.;
                u[3][2][i + sign] = -sign / 4.;
            }
            u[0][3][i] = v / 32 + 1. / 64;
            u[1][3][i] = 1. / 32;
            u[2][3][i] = v * v / 64 + v / 64 + 1. / 128;
            u[3][3][i] = -1. / 32;
            grid.applyLimiter<false>();
            EXPECT_EQ(u[0][3][i], 1. / 64);
            EXPECT_EQ(u[1][3][i], 0.);
            EXPECT_EQ(u[2][3][i], v / 64);
            EXPECT_EQ(u[3][3][i], -1. / 32);
        }
    }
}

TEST_F(DgLimiter, FuShuPredictsNeighborMeansAndDetectsEitherJump) {
    for (double threshold : {0., .03, .031}) {
        SCOPED_TRACE(threshold);
        Grid grid;
        auto &u = uniform(grid, threshold);
        constexpr int smooth = 2, density = 5, energy = 8, small = 11;
        // The means of P1, P2 and P3 on the adjacent intervals are
        // (+/-2, 6, +/-22). Use the translated cubic on all three cells.
        for (int s : {-1, 0, 1}) {
            int const j = smooth + s;
            u[1][0][j] = 2. + (8 * s + 12 * s * s + 22 * s) / 256.;
            u[1][1][j] = (4 + 12 * s + 30 * s * s) / 256.;
            u[1][2][j] = (2 + 10 * s) / 256.;
            u[1][3][j] = 1. / 256;
        }
        u[1][0][density + 1] = 4.;
        u[2][0][energy + 1] = 6.;
        // Each error alone is subthreshold. Their absolute sum divided by
        // the largest mean is 2/65, between .03 and .031.
        u[1][0][small - 1] -= 1. / 32;
        u[1][0][small + 1] += 1. / 32;
        // Unsupported tracer modes expose exactly where the hierarchy ran.
        for (int i : {smooth, density, energy, small}) u[3][3][i] = 1. / 32;
        grid.applyLimiter<false>();
        EXPECT_EQ(u[3][3][smooth], threshold > 0 ? 1. / 32 : 0.);
        EXPECT_EQ(u[3][3][density], 0.);
        EXPECT_EQ(u[3][3][energy], 0.);
        EXPECT_EQ(u[3][3][small], threshold > .03 ? 1. / 32 : 0.);
        EXPECT_EQ(u[1][3][smooth], 1. / 256);
        EXPECT_EQ(u[1][0][density + 1], 4.);
        EXPECT_EQ(u[2][0][energy + 1], 6.);
    }
}

TEST_F(DgLimiter, FuShuExtendsTheTargetAndClearsOldCorrections) {
    Grid grid;
    auto &u = uniform(grid, .03);
    constexpr int i = 5;
    // At the first call only the right cell predicts the jump correctly.
    // A reverse sensor would use that polynomial and miss the discrepancy.
    u[1][0][i + 1] = 2.5;
    u[1][1][i + 1] = .25;
    u[3][3][i] = 1. / 32;
    grid.applyLimiter<false>();
    EXPECT_EQ(u[3][3][i], 0.);

    // Match the means, keeping the neighbor slope. Now the target predicts
    // both neighbors exactly, but the neighbor predicts a jump into it.
    u[1][0][i + 1] = 2.;
    u[1][1][i + 1] = .25;
    u[3][3][i] = u[3][3][i + 1] = 1. / 32;
    grid.applyLimiter<false>();
    EXPECT_EQ(u[3][3][i], 1. / 32);
    EXPECT_EQ(u[3][3][i + 1], 0.);

    // A completely smooth SIMD pack must also clear a preceding correction.
    u[1][1][i + 1] = 0.;
    u[3][3][i + 1] = 1. / 32;
    grid.applyLimiter<false>();
    EXPECT_EQ(u[3][3][i + 1], 1. / 32);
}

TEST_F(DgLimiter, FuShuCannotBypassBernsteinPositivity) {
    for (double threshold : {0., .03}) {
        SCOPED_TRACE(threshold);
        Grid grid;
        auto &u = uniform(grid, threshold);
        // Both neighboring means are predicted exactly since 2*(-11)+22 = 0.
        // The right trace is negative, so all modes must still fall back.
        u[1][1][3] = -11. / 4;
        u[1][3][3] = 1. / 4;
        u[0][1][3] = .125;
        // A separate smooth cell needs a tracer rescaling only.
        u[3][1][9] = 1.25;
        grid.applyLimiter<false>();
        EXPECT_EQ(u[1][0][3], 2.);
        EXPECT_EQ(u[1][1][3], 0.);
        EXPECT_EQ(u[1][3][3], 0.);
        EXPECT_EQ(u[0][1][3], 0.);
        EXPECT_EQ(u[3][0][9], 1.);
        EXPECT_NEAR(1. - u[3][1][9], std::sqrt(std::numeric_limits<double>::epsilon()), 1.e-14);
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
