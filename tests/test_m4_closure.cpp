#include <array>
#include <cmath>
#include <limits>
#include <numbers>
#include <stdexcept>

#include <gtest/gtest.h>

#include "dg/dg_matrices.hpp"
#include "m4_closure.hpp"
#include "periodic_radiation.hpp"

namespace {
using radiation::M4;

M4 monomials(double x, double y, double z) {
    return {1, x, y, z, x * x, x * y, x * z, y * y, y * z, x * x * x, x * x * y, x * x * z,
        x * y * y, x * y * z, y * y * y, y * y * z, x * x * x * x, x * x * x * y, x * x * x * z,
        x * x * y * y, x * x * y * z, x * y * y * y, x * y * y * z, y * y * y * y, y * y * y * z};
}

TEST(M4Closure, QuarticPhotonLawRecoversAllFluxesAndTraces) {
    // Independent y-polar quadrature, odd azimuth count and no antipodal pairing.
    using Rule = dg_detail::Rule<25, Quadrature::gaussLegendre>;
    constexpr int angles = 53;
    M4 u{}, expected[3]{};
    for (int i = 0; i < 25; ++i) {
        double const y = Rule::nodes[i], radius = std::sqrt(1 - y * y);
        for (int j = 0; j < angles; ++j) {
            double const phi = j * 2 * std::numbers::pi / angles;
            double const x = radius * std::cos(phi), z = radius * std::sin(phi);
            double const den = 1 + .11 * x - .05 * y + .1 * z - .04 * x * y + .12 * x * y * z +
                .23 * x * x * y * z - .14 * x * y * y * y + .07 * z * z * z * z;
            double const mass = Rule::weights[i] / (2 * angles * std::pow(den, 4));
            auto const m = monomials(x, y, z);
            for (int f = 0; f < 25; ++f) {
                u[f] += mass * m[f];
                for (int d = 0; d < 3; ++d)
                    expected[d][f] += mass * m[1 + d] * m[f];
            }
        }
    }
    auto const q = radiation::thirdMoment(u);
    auto const r = radiation::fourthMoment(u);
    for (bool slab : {false, true}) {
        ASSERT_TRUE(radiation::m4Realizable(u, slab));
        auto const s = slab ? radiation::closeM4Slab(u) : radiation::closeM4(u);
        for (int i = 0; i < 3; ++i) {
            auto const flux = radiation::m4Flux(u, s, i);
            for (int f = 0; f < 25; ++f)
                EXPECT_NEAR(flux[f], expected[i][f], 2.e-11) << i << " " << f;
            for (int j = 0; j < 3; ++j) {
                EXPECT_NEAR(
                    r(i, j, 0, 0) + r(i, j, 1, 1) + r(i, j, 2, 2), expected[i][1 + j], 1.e-14);
                for (int k = 0; k < 3; ++k) {
                    EXPECT_NEAR(
                        s(i, j, k, 0, 0) + s(i, j, k, 1, 1) + s(i, j, k, 2, 2), q(i, j, k), 1.e-14);
                }
            }
        }
    }
}

TEST(M4Closure, FourthMomentIndependentlyDrivesCubicFlux) {
    M4 u{1, .03, 0, 0, 1. / 3, 0, 0, 1. / 3, 0, .02, 0, 0, .005};
    radiation::setIsotropicFourth(u);
    auto const before = radiation::m4Flux(u, 0);
    u[16] += .015;
    auto const after = radiation::m4Flux(u, 0);
    EXPECT_NEAR(after[9] - before[9], .015, 1.e-15);
    EXPECT_GT(std::abs(after[16] - before[16]), 1.e-6);
    EXPECT_EQ(radiation::closeM4Slab(u)(0, 0, 0, 0, 1), 0.);
}

TEST(M4Closure, WeakTransverseSkewnessSurvivesSlabReduction) {
    M4 u{1, 0, 0, 0, 1. / 3, 0, 0, 1. / 3};
    radiation::setIsotropicFourth(u);
    u[12] = 1.e-14;
    auto const s = radiation::closeM4Slab(u);
    EXPECT_NEAR(s(0, 1, 1, 0, 0) + s(0, 1, 1, 1, 1) + s(0, 1, 1, 2, 2), u[12], 1.e-28);
}

TEST(M4Closure, VacuumBeamsReflectionAndMalformedStates) {
    auto u = monomials(2. / 7, -3. / 7, 6. / 7);
    for (int d = 0; d < 3; ++d) {
        EXPECT_EQ(radiation::m4Flux(M4{}, d), M4{});
        auto const flux = radiation::m4Flux(u, d);
        auto reflected = u;
        problems::periodic::reflectTensor(reflected, d);
        auto n = std::array{u[1], u[2], u[3]};
        n[d] = -n[d];
        EXPECT_EQ(reflected, monomials(n[0], n[1], n[2]));
        for (int f = 0; f < 25; ++f)
            EXPECT_NEAR(flux[f], u[f] * u[1 + d], 2.e-14);
    }
    EXPECT_THROW(radiation::m4Flux(u, 3), std::out_of_range);
    u[20] += 1.e-5;
    EXPECT_FALSE(radiation::m4Realizable(u));
    EXPECT_THROW(radiation::closeM4(u), std::domain_error);
    u[20] = std::numeric_limits<double>::quiet_NaN();
    EXPECT_FALSE(radiation::m4Realizable(u));
    EXPECT_THROW(radiation::closeM4Slab(u), std::domain_error);
}

TEST(M4Closure, DirectionalTestsAloneCannotCertifyJointSupport) {
    M4 u{1, 0, 0, 0, 1. / 3, 0, 0, 1. / 3};
    radiation::setIsotropicFourth(u);
    EXPECT_TRUE(radiation::detail::positiveP4(u));
    EXPECT_EQ(radiation::closeM4(u).s, (std::array<double, 21>{}));
    // E[x²yz]² <= E[x²y²] E[x²z²]. All three axial marginals are unchanged.
    u[20] = .08;
    EXPECT_FALSE(radiation::detail::positiveP4(u));
    EXPECT_FALSE(radiation::m4Realizable(u));
    EXPECT_THROW(radiation::closeM4(u), std::domain_error);
}
}    // namespace
