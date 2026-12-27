#include <array>
#include <cfenv>
#include <cmath>
#include <limits>
#include <numbers>
#include <stdexcept>

#include <gtest/gtest.h>

#include "dg/dg_matrices.hpp"
#include "m3_closure.hpp"

namespace {

using radiation::closeM3;
using radiation::closeM3Slab;
using radiation::M3;
using radiation::m3Flux;

M3 ray(double x, double y, double z) {
    return {1, x, y, z, x * x, x * y, x * z, y * y, y * z, x * x * x, x * x * y, x * x * z,
        x * y * y, x * y * z, y * y * y, y * y * z};
}

TEST(M3Closure, OutgoingAxialRaysStayFiniteAndOutward) {
    for (int side : {-1, 1}) {
        for (double const e : {1., 1.e308}) {
            double const f = side * e;
            auto const full = radiation::outgoingM3Slab(e, f, e, f, side);
            EXPECT_EQ(full, (std::array{f, e, f, e}));
            double const rounded = std::nextafter(f, side * std::numeric_limits<double>::infinity());
            EXPECT_EQ(radiation::outgoingM3Slab(e, rounded, e, rounded, -side),
                (std::array<double, 4>{}));
        }
    }
}

TEST(M3Closure, SplitEndpointAndObliqueRayWithoutOverflow) {
    // 3/4 of the energy at mu=1, the remainder at mu=-1/2.
    double const e = 0x1.ep1023;
    std::feclearexcept(FE_ALL_EXCEPT);
    auto const out = radiation::outgoingM3Slab(e, .625 * e, .8125 * e, .71875 * e, 1);
    for (double const moment : out)
        EXPECT_DOUBLE_EQ(moment, .75 * e);
    double const large = std::numeric_limits<double>::max();
    EXPECT_TRUE(radiation::m3Realizable({large, 0, 0, 0, large / 3, 0, 0, large / 3}));
    EXPECT_EQ(std::fetestexcept(FE_OVERFLOW | FE_INVALID), 0);
}

TEST(M3Closure, WeaklyScatteredOpposingBeamsBetweenAzimuths) {
    // At 30 degrees the beam misses the half-step azimuths for any even
    // latitude count. The coordinate pressures alone are well resolved.
    constexpr double s = 1 / (1 + 1e-8), a = (1 - s) / 3;
    for (int side : {-1, 1}) {
        M3 const u{1, 0, 0, 0, .5 * s + a, side * s / std::sqrt(12.), s / std::sqrt(6.),
            s / 6 + a, side * s / std::sqrt(18.)};
        EXPECT_FALSE(radiation::m3Realizable(u));
        EXPECT_THROW(radiation::closeM3MeanExtended(u), std::domain_error);
        EXPECT_THROW(radiation::m3Realizable(u, false, radiation::M3Check::mean),
            std::domain_error);
        auto invalid = u;
        invalid[9] = 1;
        EXPECT_FALSE(radiation::m3Realizable(invalid, false, radiation::M3Check::mean));
    }
}

TEST(M3Closure, VacuumIsotropyAndObliqueBeam) {
    auto const r = closeM3({3, 0, 0, 0, 1, 0, 0, 1});
    M3 const beam = ray(2.0 / 7, -3.0 / 7, 6.0 / 7);
    for (int i = 0; i < 3; ++i) {
        EXPECT_EQ(m3Flux(M3{}, i), M3{});
        auto const flux = m3Flux(beam, i);
        for (int f = 0; f < 16; ++f) {
            EXPECT_NEAR(flux[f], beam[1 + i] * beam[f], 2e-14);
        }
        for (int j = 0; j < 3; ++j) {
            EXPECT_NEAR(r(i, j, i, j), i == j ? 0.6 : 0.2, 2e-14);
            EXPECT_NEAR(r(i, i, i, j), i == j ? 0.6 : 0.0, 2e-14);
        }
    }
}

TEST(M3Closure, CubicGrayIntensityReproducesFullTensorAndDirectionalFluxes) {
    // Monreal & Frank (2008), Eqs. 14–15. Integrate a positive cubic
    // denominator to power -4 with an independent x-polar angular rule.
    using Rule = dg_detail::Rule<23, Quadrature::gaussLegendre>;
    constexpr int angles = 47;
    M3 u{}, flux[3]{};
    std::array<double, 15> fourth{};
    auto const components = [](auto visit) {
        int f = 0;
        for (int i = 0; i < 3; ++i) {
            for (int j = i; j < 3; ++j) {
                for (int k = j; k < 3; ++k) {
                    for (int l = k; l < 3; ++l) {
                        visit(f++, i, j, k, l);
                    }
                }
            }
        }
    };
    for (int a = 0; a < 23; ++a) {
        double const x = Rule::nodes[a], radius = std::sqrt(1 - x * x);
        for (int b = 0; b < angles; ++b) {
            double const phi = 2 * std::numbers::pi * b / angles;
            double const y = radius * std::cos(phi), z = radius * std::sin(phi);
            double const d = 1 + 0.1 * x - 0.05 * z + 0.13 * y * z + 0.1 * x * x * y -
                0.11 * x * y * z + 0.07 * z * z * z;
            double const w = Rule::weights[a] / (2 * angles * d * d * d * d);
            auto const basis = ray(x, y, z);
            for (int f = 0; f < 16; ++f) {
                u[f] += w * basis[f];
                for (int i = 0; i < 3; ++i) {
                    flux[i][f] += w * basis[1 + i] * basis[f];
                }
            }
            double const n[]{x, y, z};
            components([&](int f, int i, int j, int k, int l) {
                fourth[f] += w * n[i] * n[j] * n[k] * n[l];
            });
        }
    }
    auto const r = closeM3(u);
    auto const wide = radiation::closeM3MeanExtended(u);
    for (int i = 0; i < 3; ++i) {
        auto const actual = m3Flux(u, r, i);
        for (int f = 0; f < 16; ++f) {
            EXPECT_NEAR(actual[f], flux[i][f], 2e-11) << i << ' ' << f;
        }
    }
    components([&](int f, int i, int j, int k, int l) {
        EXPECT_NEAR(r(l, j, i, k), fourth[f], 2e-11) << i << j << k << l;
        EXPECT_NEAR(wide(l, j, i, k), fourth[f], 2e-11) << i << j << k << l;
    });
}

TEST(M3Closure, TransverseCubicBoundWithIsotropicPressure) {
    M3 u{1, 0, 0, 0, 1.0 / 3, 0, 0, 1.0 / 3};
    // |Re (x + i y)^3| <= x^2 + y^2 implies |Qxxx - 3 Qxyy| <= 2/3.
    u[9] = 0.2;
    u[12] = -u[9];
    EXPECT_FALSE(radiation::m3Realizable(u, false));
    EXPECT_THROW(radiation::closeM3MeanExtended(u), std::domain_error);
    u[9] = 1.0 / 12;
    u[12] = -u[9];
    EXPECT_TRUE(radiation::m3Realizable(u, false));
}

TEST(M3Closure, PureMixedSkewnessChangesTheFourthMoment) {
    // Normalize (1 +/- xyz)^-4. The binomial series through power 41
    // uses <(xyz)^(2k)> = ((2k-1)!!)^3/(6k+1)!! on the sphere.
    constexpr double a = 0.19538548126953806, b = 0.06897392603189764;
    constexpr std::array<double, 15> expected{a, 0, 0, b, 0, b, 0, 0, 0, 0, a, 0, b, 0, a};
    M3 u{1, 0, 0, 0, 1.0 / 3, 0, 0, 1.0 / 3};
    for (double const sign : {-1., 1.}) {
        u[13] = sign * 0.03845007933160597;
        auto const r = closeM3(u);
        for (int f = 0; f < 15; ++f) {
            EXPECT_NEAR(r.r[f], expected[f], 2e-12) << f;
        }
    }
}

M3 slab(double h, double p, double q) {
    return {1, h, 0, 0, p, 0, 0, (1 - p) / 2, 0, q, 0, 0, (h - q) / 2};
}

TEST(M3Closure, ReflectionSymmetrySurvivesPolarRotation) {
    M3 u = slab(0.12, 0.41, 0.08);
    u[7] += 0.015;
    auto const r = closeM3Slab(u);
    EXPECT_EQ(r(0, 0, 0, 1), 0);
    EXPECT_EQ(r(0, 0, 0, 2), 0);
    EXPECT_EQ(r(0, 0, 1, 2), 0);
    EXPECT_GT(std::abs(r(0, 0, 1, 1) - r(0, 0, 2, 2)), 0.001);
}

TEST(M3Closure, SlabPressureAndSkewnessBounds) {
    // Schneider (2016), Lemma 3.4. At E=1, H=0, Pxx=1/2 the two
    // Hankel determinants require |Qxxx| <= 1/4.
    EXPECT_THROW(closeM3Slab(slab(0.75, 0.5, 0.375)), std::domain_error);
    for (double const sign : {-1., 1.}) {
        EXPECT_THROW(closeM3Slab(slab(0, 0.5, sign * 0.251)), std::domain_error);
        // A small negative determinant can still be a large violation
        // when divided by the vanishing endpoint weight.
        auto const bad = slab(sign * 0.99999999, 0.999999985, sign * 0.999999985);
        EXPECT_FALSE(radiation::m3Realizable(bad, true));
        EXPECT_THROW(closeM3Slab(bad), std::domain_error);
        // Equality puts 1/3 of the mass at sign and 2/3 at -sign/2.
        auto const limit = closeM3Slab(slab(0, 0.5, sign * 0.25));
        EXPECT_NEAR(limit(0, 0, 0, 0), 0.375, 2e-14);
        EXPECT_NEAR(limit(0, 0, 1, 1), 0.0625, 2e-14);
        auto const u = slab(0.15, 0.41, sign * 0.07);
        auto const exact = closeM3(u);
        auto const reduced = closeM3Slab(u);
        for (int f = 0; f < 15; ++f) {
            EXPECT_NEAR(reduced.r[f], exact.r[f], 2e-11);
        }
    }
}

}    // namespace
