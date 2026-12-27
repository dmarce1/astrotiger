#include <array>
#include <cmath>
#include <cstddef>
#include <stdexcept>

#include <gtest/gtest.h>

#include "dg/dg_matrices.hpp"
#include "m2_closure.hpp"

namespace {

using radiation::closeM2;
using radiation::closeM2Slab;
using radiation::M2;
using radiation::m2Flux;

constexpr M2 isotropic{3, 0, 0, 0, 1, 0, 0, 1, 0};

TEST(M2Closure, VacuumAndIsotropicFlux) {
    for (int d = 0; d < 3; ++d) {
        EXPECT_EQ(m2Flux(M2{}, d), M2{});
        M2 expected{};
        expected[d + 1] = 1;
        EXPECT_EQ(m2Flux(isotropic, d), expected);
    }
}

TEST(M2Closure, DiffusionAndGrayMixedDerivativeAtIsotropy) {
    M2 u = isotropic;
    for (double flux : {1e-15, 1e-200, -1e-200}) {
        u[1] = flux;
        auto const q = closeM2(u);
        EXPECT_NEAR(q(0, 0, 0) / flux, 3.0 / 5, 1e-12);
        EXPECT_NEAR(q(0, 1, 1) / flux, 1.0 / 5, 1e-12);
        EXPECT_NEAR(q(0, 2, 2) / flux, 1.0 / 5, 1e-12);
    }

    // Expand (1 + b x + a yz)^-4. At leading order F_x/(cE) = -4b/3,
    // P_yz/E = -4a/15 and Q_xyz/E = 20 ab/105.
    u[1] = u[8] = 3e-5;
    EXPECT_NEAR(closeM2(u)(0, 1, 2) * u[0] / (u[1] * u[8]), 15.0 / 28, 2e-8);
}

TEST(M2Closure, AnisotropicGrayReferenceAndTrace) {
    // Independent spherical integration, refined to agreement at 1e-9.
    // I proportional to [1 + sum_i k_i (n_i - a_i)^2]^-4, where
    // a = (0.5472376997486029, 0.3021765221408350, 0.7805256238207221),
    // k = (0.5343328166429714, 0.5876487248909253, 1.2349572030999498).
    M2 const state{1, 0.3154885686768791, 0.1829830685712574, 0.6304640099559472,
        0.2858942465783352, 0.04720757313835867, 0.1709222107532844, 0.2247117826870702,
        0.09952977325099041};
    std::array<double, 10> const expected{0.1502996003079619, 0.03653458127924064,
        0.1383011442238755, 0.04875528232960882, 0.02340899724522829, 0.1164336860393078,
        0.07839681462501216, 0.1084914119277333, 0.06805167266700436, 0.3836714538043387};
    for (double const energy : {1e-100, 1.0, 1e100}) {
        auto u = state;
        for (auto& entry : u) {
            entry *= energy;
        }
        auto const q = closeM2(u);
        for (int k = 0; k < 10; ++k) {
            EXPECT_NEAR(q.q[k] / energy, expected[k], 1e-9);
        }
        for (int i = 0; i < 3; ++i) {
            double const trace = q(i, 0, 0) + q(i, 1, 1) + q(i, 2, 2);
            EXPECT_NEAR(trace, u[i + 1], 1e-15 * energy);
        }
    }
}

TEST(M2Closure, SingleAndCrossingObliqueBeams) {
    auto const beam = [](double x, double y, double z) {
        return M2{1, x, y, z, x * x, x * y, x * z, y * y, y * z};
    };
    auto const a = beam(0.6, 0, -0.8);
    auto const b = beam(-2.0 / 3, 2.0 / 3, 1.0 / 3);
    for (double const w : {0.0, 0.25, 1.0}) {
        M2 u{};
        for (int i = 0; i < 9; ++i) {
            u[i] = w * a[i] + (1 - w) * b[i];
        }
        auto const q = closeM2(u);
        for (int d = 0; d < 3; ++d) {
            auto const flux = m2Flux(u, q, d);
            for (int i = 0; i < 9; ++i) {
                EXPECT_NEAR(flux[i], w * a[1 + d] * a[i] + (1 - w) * b[1 + d] * b[i], 2e-15);
            }
        }
    }
}

TEST(M2Closure, RejectsUnrealizableAndUnresolvedStates) {
    M2 invalid = isotropic;
    invalid[1] = 2;    // |F| < c E but C_xx < 0.
    EXPECT_THROW(closeM2(invalid), std::domain_error);
    invalid[0] = 0;
    EXPECT_THROW(closeM2(invalid), std::domain_error);
    // Positive covariance, yet Pzz/E is below every node's squared z.
    M2 const narrow{1, 0, 0, 0, 0.499999, 0, 0, 0.499999, 0};
    EXPECT_THROW(closeM2(narrow), std::domain_error);
    EXPECT_THROW(m2Flux(isotropic, 3), std::out_of_range);
}

TEST(M2Closure, SlabMatchesThreeDimensionalGrayInversion) {
    // Use the polar axis in both quadratures. Include nonsymmetric data
    // to exercise rotation of all ten third-moment components.
    for (M2 const& u :
        {M2{1, 0.25, 0, 0, 0.45, 0, 0, 0.275, 0}, M2{1, -0.9, 0, 0, 0.83, 0, 0, 0.085, 0},
            M2{1, -0.1, 0.2, -0.3, 0.35, 0.01, -0.03, 0.24, 0.04}}) {
        auto const actual = closeM2Slab(u);
        auto const rotated =
            closeM2({u[0], u[2], u[3], u[1], u[7], u[8], u[5], u[0] - u[4] - u[7], u[6]});
        for (int i = 0; i < 3; ++i) {
            for (int j = 0; j < 3; ++j) {
                for (int k = 0; k < 3; ++k) {
                    EXPECT_NEAR(
                        actual((i + 1) % 3, (j + 1) % 3, (k + 1) % 3), rotated(i, j, k), 2e-12);
                }
            }
        }
    }
}

TEST(M2Closure, NarrowDustShellPeakPreservesFluxAndPressure) {
    // 512-shell run. The last unnormalized mass error was 3.14e-13
    // although the angular moment ratios already agreed within 1e-15.
    double const f = 0.97444186534244948;
    double const p = 0.94981552563890137;
    for (double const h : {f, -f}) {
        auto const q = closeM2Slab({1, h, 0, 0, p, 0, 0, (1 - p) / 2, 0});
        // Positive (1 +/- mu) times the angular intensity has a
        // positive semidefinite two-by-two moment matrix.
        for (double const s : {-1., 1.}) {
            double const first = h + s * p;
            EXPECT_GE((1 + s * h) * (p + s * q.q[0]), first * first);
        }
        EXPECT_NEAR(q.q[0] + 2 * q.q[3], h, 2e-15);
        auto const left = radiation::outgoingM2Slab(1, h, p, -1);
        auto const right = radiation::outgoingM2Slab(1, h, p, 1);
        EXPECT_NEAR(left[0] + right[0], h, 1e-11);
        EXPECT_NEAR(left[1] + right[1], p, 1e-11);
        EXPECT_NEAR(left[2] + right[2], q.q[0], 1e-11);
    }
}

TEST(M2Closure, SlabVacuumRaysAndSmallFlux) {
    EXPECT_EQ(closeM2Slab(M2{}).q, radiation::ThirdMoment{}.q);
    for (double const hx : {-3.0, 0.0, 1.1, 3.0}) {
        for (double const p : {std::nextafter(3., 0.), 3., std::nextafter(3., 4.)}) {
            M2 const u{3, hx, 0, 0, p, 0, 0, 0, 0};
            radiation::ThirdMoment expected;
            expected.q[0] = hx;
            EXPECT_NEAR(closeM2(u).q[0], hx, 2e-14);
            EXPECT_NEAR(m2Flux(u, 0)[4], hx, 2e-14);
            for (int side : {-1, 1}) {
                auto const out = radiation::outgoingM2Slab(3, hx, p, side);
                EXPECT_EQ(out[1], .5 * (3 + side * hx));
                EXPECT_EQ(out[0], side * out[1]);
                EXPECT_EQ(out[2], out[0]);
            }
            EXPECT_EQ(closeM2Slab(u).q, expected.q);
        }
    }
    EXPECT_EQ(radiation::outgoingM2Slab(3, std::nextafter(3., 4.), 3, -1)[1], 0);
    EXPECT_THROW(radiation::outgoingM2Slab(3, 3.01, 3, -1), std::domain_error);
    EXPECT_THROW(closeM2({3, 1.1, 0, 0, 3.01}), std::domain_error);
    // A ring of rays with one direction cosine, mu = -1/2.
    auto const ring = closeM2Slab({1, -0.5, 0, 0, 0.25, 0, 0, 0.375, 0});
    EXPECT_EQ(ring(0, 0, 0), -0.125);
    EXPECT_EQ(ring(0, 1, 1), -0.1875);
    EXPECT_EQ(ring(0, 2, 2), -0.1875);
    for (double const f : {-1e-18, 1e-18}) {
        auto u = isotropic;
        u[1] = f;
        u[7] = std::nextafter(1.0, 0.0);
        auto const q = closeM2Slab(u);
        EXPECT_NEAR(q(0, 0, 0) / f, 0.6, 1e-13);
        EXPECT_NEAR(q(0, 1, 1) / f, 0.2, 1e-13);
        EXPECT_NEAR(q(0, 2, 2) / f, 0.2, 1e-13);
        u[2] = -f;
        EXPECT_NEAR(closeM2Slab(u)(1, 1, 1) / f, -0.6, 1e-12);
    }
    EXPECT_THROW(closeM2Slab({1, 0.9, 0, 0, 0.25, 0, 0, 0.375, 0}), std::domain_error);
    EXPECT_THROW(closeM2Slab({1, 0, 0, 0, 1e-8, 0, 0, 0.499999995, 0}), std::domain_error);
}

TEST(M2Closure, GraySlabQuadratureAndReflection) {
    // Construct target moments directly from a smooth angular intensity.
    // Integrate both signs independently in extended precision. Include
    // anisotropies on both sides of the predictor's variance window.
    using Rule = dg_detail::Rule<32, Quadrature::gaussLegendre>;
    for (long double b : {.02L, .17L, .42L, .59L}) {
        for (long double c : {-.12L, 0.L, .13L, .32L, .74L, 1.2L}) {
            std::array<long double, 4> u{};
            for (std::size_t j = 0; j < Rule::nodes.size(); ++j) {
                long double const mu = Rule::nodes[j];
                long double const a = 1 - b * mu + c * mu * mu;
                long double mass = Rule::weights[j] / (a * a * a * a);
                for (auto& value : u) {
                    value += mass;
                    mass *= mu;
                }
            }
            double const f = u[1] / u[0], p = u[2] / u[0], q = u[3] / u[0];
            double const third = radiation::closeAxialM2({1, f, p});
            EXPECT_NEAR(third / f, q / f, 5.e-13);
            EXPECT_EQ(radiation::closeAxialM2({1, -f, p}), -third);
        }
    }
}

TEST(M2Closure, SlabPredictionWindowAndDiffusion) {
    for (double const f : {1.e-200, 1.e-30, 1.e-7, .03, .3, .68, .84852, .84854}) {
        for (double const variance : {.16999, .17, .17001, .25, 1. / 3, .45999, .46, .46001}) {
            double const p = f * f + (1 - f * f) * variance;
            auto const third = radiation::closeAxialM2({1, f, p});
            EXPECT_EQ(radiation::closeAxialM2({1, -f, p}), -third);
            // The outgoing fluxes require the original nonlinear multiplier
            // fit, independent of the predictor used in the interior.
            auto const left = radiation::outgoingM2Slab(1, f, p, -1);
            auto const right = radiation::outgoingM2Slab(1, f, p, 1);
            EXPECT_NEAR(third, left[2] + right[2], 5.e-13);
            if (f < 1.e-15) {
                auto const larger = radiation::closeAxialM2({1, 1.e-9, p});
                EXPECT_NEAR(third / f, larger / 1.e-9, 5.e-13);
            }
        }
    }
}

}    // namespace
