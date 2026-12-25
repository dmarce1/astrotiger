#include <array>
#include <stdexcept>

#include <gtest/gtest.h>

#include "m2_closure.hpp"

namespace {

using radiation::closeM2;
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
    u[1] = 1e-15;
    auto const q = closeM2(u);
    EXPECT_NEAR(q(0, 0, 0) / u[1], 3.0 / 5, 1e-12);
    EXPECT_NEAR(q(0, 1, 1) / u[1], 1.0 / 5, 1e-12);
    EXPECT_NEAR(q(0, 2, 2) / u[1], 1.0 / 5, 1e-12);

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

}    // namespace
