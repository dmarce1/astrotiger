#include <array>
#include <cfenv>
#include <cmath>
#include <limits>
#include <stdexcept>

#include <gtest/gtest.h>

#include "dg/dg_matrices.hpp"
#include "m4_closure.hpp"

namespace {

using radiation::closeM4Slab;
using radiation::M3Check;
using radiation::M4;
using radiation::m4Realizable;
using radiation::outgoingM4Slab;

M4 axial(double e, double f, double p, double q, double r) {
    M4 u{e, f, 0, 0, p, 0, 0, (e - p) / 2, 0, q, 0, 0, (f - q) / 2};
    u[16] = r;
    u[19] = (p - r) / 2;
    u[23] = .75 * (u[7] - u[19]);
    return u;
}

TEST(M4Slab, VacuumIsotropyAndTinyFlux) {
    EXPECT_EQ(closeM4Slab({}).s, (std::array<double, 21>{}));
    EXPECT_TRUE(m4Realizable({}, true));
    EXPECT_FALSE(m4Realizable({}, true, M3Check::interior));
    EXPECT_THROW(outgoingM4Slab(0, 0, 0, 0, 0, 0), std::invalid_argument);
    EXPECT_THROW(outgoingM4Slab(0, 0, 0, 0, .2, 1), std::domain_error);
    for (int side : {-1, 1}) {
        EXPECT_EQ(outgoingM4Slab(0, 0, 0, 0, 0, side), (std::array<double, 5>{}));
        auto const out = outgoingM4Slab(60, 0, 20, 0, 12, side);
        EXPECT_EQ(out, (std::array{15. * side, 10., 7.5 * side, 6., 5. * side}));
        // The first variation at isotropy is a polynomial of degree four.
        // Orthogonality to P5 gives S = (70 Q - 15 H) / 63.
        double const f = side * 1.e-18;
        auto const s = closeM4Slab(axial(1, f, 1. / 3, 0, .2));
        EXPECT_NEAR(s.s[0], -5. / 21 * f, 1.e-30);
    }
}

TEST(M4Slab, CounterstreamingFluxStaysExactlyOnThePoles) {
    for (double h : {-29., 29.}) {
        auto const state = axial(100, h, 100, h, 100);
        std::array<double, 21> const expected{h};
        EXPECT_EQ(closeM4Slab(state).s, expected);
    }
}

TEST(M4Slab, RejectExtremeRatiosWithoutOverflow) {
    double const big = std::numeric_limits<double>::max();
    double const small = std::numeric_limits<double>::min();
    std::feclearexcept(FE_ALL_EXCEPT);
    for (M4 const& bad : {M4{small, big}, M4{big, 0, 0, 0, -big, 0, 0, big}}) {
        EXPECT_FALSE(m4Realizable(bad, true));
        EXPECT_THROW(closeM4Slab(bad), std::domain_error);
    }
    EXPECT_THROW(outgoingM4Slab(small, big, 0, 0, 0, 1), std::domain_error);
    EXPECT_EQ(std::fetestexcept(FE_OVERFLOW | FE_INVALID | FE_DIVBYZERO), 0);
}

TEST(M4Slab, AxialClosureMatchesSlabIncludingBoundaryAndWeakMoments) {
    for (radiation::AxialM4 const& u : {
             radiation::AxialM4{}, radiation::AxialM4{1., 1.e-18, 1. / 3, 0., .2},
             radiation::AxialM4{100., -28.75, 100., -28.75, 100.},
             radiation::AxialM4{1., .375, .15625, .0703125, .033203125},
             radiation::AxialM4{1., .2, .4, .12, .25}}) {
        auto const full = axial(u[0], u[1], u[2], u[3], u[4]);
        for (auto const check : {M3Check::admissible, M3Check::interior, M3Check::mean}) {
            EXPECT_EQ(radiation::axialM4Realizable(u, check), m4Realizable(full, true, check));
        }
        EXPECT_EQ(radiation::closeAxialM4(u), closeM4Slab(full).s[0]);
    }
    radiation::AxialM4 const bad{std::numeric_limits<double>::min(), 0., 0., 0.,
        std::numeric_limits<double>::max()};
    EXPECT_FALSE(radiation::axialM4Realizable(bad));
    EXPECT_THROW(radiation::closeAxialM4(bad), std::domain_error);
}

TEST(M4Slab, FourthMomentBoundsAndDiscreteGap) {
    // For H=Q=0 the continuous interval is P^2 <= R <= P.
    for (double r : {.24999, .50001}) {
        auto const u = axial(1, 0, .5, 0, r);
        EXPECT_FALSE(m4Realizable(u, true, M3Check::mean));
        EXPECT_THROW(closeM4Slab(u), std::domain_error);
    }
    // Near a pole the weighted mass 1-P is tiny. An absolute determinant
    // tolerance would admit this violation of (1-P)(P-R) >= (H-Q)^2.
    auto const invalid = axial(1, 0, 1 - 1.e-8, 5.e-9, 1 - 1.1e-8);
    EXPECT_FALSE(m4Realizable(invalid, true));
    // A weak isotropic admixture to two rings at +/-sqrt(1/2) is
    // continuous-interior but falls between the Gaussian polar nodes.
    constexpr double mix = 1.e-9;
    auto const unresolved = axial(1, 0, .5 - mix / 6, 0, .25 - mix / 20);
    EXPECT_FALSE(m4Realizable(unresolved, true));
    EXPECT_THROW(m4Realizable(unresolved, true, M3Check::mean), std::domain_error);
    EXPECT_THROW(closeM4Slab(unresolved), std::domain_error);

    // A distribution at +/-1 and zero, mixed with a little isotropic
    // radiation. Far above the lower bound but R > max(mu_i^2) * P,
    // so the wraparound facets still rule it out.
    radiation::AxialM4 const poles{1, 0, .5 - mix / 6, 0, .5 - .3 * mix};
    EXPECT_FALSE(radiation::axialM4Realizable(poles));
    EXPECT_THROW(radiation::axialM4Realizable(poles, M3Check::mean), std::domain_error);
    EXPECT_THROW(radiation::closeAxialM4(poles), std::domain_error);
}

TEST(M4Slab, SingularSupportsAndHemisphereSplits) {
    auto const check = [](std::array<double, 3> const& mu, std::array<double, 3> const& weights) {
        std::array<double, 6> u{};
        std::array<double, 5> left{}, right{};
        for (int i = 0; i < 3; ++i) {
            double w = weights[i];
            u[0] += w;
            for (int j = 0; j < 5; ++j) {
                w *= mu[i];
                u[j + 1] += w;
                (mu[i] < 0 ? left : right)[j] += w;
            }
        }
        auto const state = axial(u[0], u[1], u[2], u[3], u[4]);
        EXPECT_TRUE(m4Realizable(state, true));
        EXPECT_FALSE(m4Realizable(state, true, M3Check::interior));
        auto const s = closeM4Slab(state);
        EXPECT_NEAR(s.s[0], u[5], 2.e-14);
        EXPECT_NEAR(s(0, 0, 0, 1, 1), (u[3] - u[5]) / 2, 2.e-14);
        EXPECT_NEAR(s(0, 1, 1, 2, 2), (u[1] - 2 * u[3] + u[5]) / 8, 2.e-14);
        for (int side : {-1, 1}) {
            auto const out = outgoingM4Slab(u[0], u[1], u[2], u[3], u[4], side);
            for (int i = 0; i < 5; ++i) {
                EXPECT_NEAR(out[i], (side < 0 ? left : right)[i], 2.e-14);
            }
        }
    };
    check({-.25, 0, 0}, {1, 0, 0});
    check({-.5, .75, 0}, {.25, .75, 0});
    check({.125, .875, 0}, {.25, .75, 0});
    check({-1, .25, 1}, {.125, .5, .375});
    check({-1, -.25, 1}, {.125, .5, .375});
    check({-1, 0, 1}, {.25, .5, .25});
    check({-1, 0, 1}, {.25, 0, .75});
    double const e = std::numeric_limits<double>::max();
    EXPECT_EQ(outgoingM4Slab(e, e, e, e, e, 1), (std::array{e, e, e, e, e}));
    EXPECT_EQ(outgoingM4Slab(e, e, e, e, e, -1), (std::array<double, 5>{}));
}

TEST(M4Slab, QuarticPhotonIntensityAndOutgoingHemispheres) {
    // Independent half-range integration of (alpha.m)^-4 on each side.
    using Rule = dg_detail::Rule<31, Quadrature::gaussLegendre>;
    std::array<double, 6> u{};
    std::array<double, 5> left{}, right{};
    for (int side : {-1, 1}) {
        for (int i = 0; i < 31; ++i) {
            double const x = .5 * side * (1 + Rule::nodes[i]);
            double const d = 1 + x * (.21 + x * (.08 + x * (-.12 + x * .17)));
            double w = .25 * Rule::weights[i] / (d * d * d * d);
            u[0] += w;
            for (int j = 0; j < 5; ++j) {
                w *= x;
                u[j + 1] += w;
                (side < 0 ? left : right)[j] += w;
            }
        }
    }
    auto const state = axial(u[0], u[1], u[2], u[3], u[4]);
    EXPECT_TRUE(m4Realizable(state, true, M3Check::interior));
    auto const s = closeM4Slab(state);
    EXPECT_NEAR(s.s[0], u[5], 2.e-12);
    EXPECT_NEAR(s(1, 0, 1, 1, 1), 3 * (u[1] - 2 * u[3] + u[5]) / 8, 2.e-12);
    auto const full = radiation::closeM4(state);
    for (int i = 0; i < 21; ++i) {
        EXPECT_NEAR(s.s[i], full.s[i], 2.e-11);
    }
    for (int side : {-1, 1}) {
        auto const out = outgoingM4Slab(u[0], u[1], u[2], u[3], u[4], side);
        for (int i = 0; i < 5; ++i) {
            EXPECT_NEAR(out[i], (side < 0 ? left : right)[i], 2.e-12);
        }
    }
}

}    // namespace
