#include <cmath>
#include <numbers>

#include <gtest/gtest.h>

#include "literature_gravity.hpp"

namespace {

using namespace problems::self_gravity;

TEST(LiteratureGravity, SphericalLimitOfOblateField) {
    auto const center = spheroid({}, 1, 1);
    EXPECT_DOUBLE_EQ(center.phi, -2 * pi);
    EXPECT_EQ(center.g, Vec{});
    auto const exterior = spheroid({2, 0, 0}, 1, 1);
    EXPECT_DOUBLE_EQ(exterior.phi, -2 * pi / 3);
    EXPECT_DOUBLE_EQ(exterior.g[0], -pi / 3);
}

TEST(LiteratureGravity, ExactIsolatedFieldsAndCutCells) {
    auto const cube = prism({}, {1, 1, 1});
    EXPECT_NEAR(
        cube.phi, 2 * pi - 24 * std::log((1 + std::sqrt(3.0)) / std::numbers::sqrt2), 1e-13);
    EXPECT_LT(norm2(cube.g), 1e-25);
    EXPECT_NEAR(fraction({}, 0.25, 1, 0.5), 1, 1e-13);
    EXPECT_EQ(fraction({2, 0, 0}, 0.25, 1, 0.5), 0);
    double const cut = fraction({0, 0, 0.5}, 0.25, 1, 0.5);
    EXPECT_GT(cut, 0.45);
    EXPECT_LT(cut, 0.5);
    EXPECT_NEAR(sphere({3, 0, 0}, 1, 2).g[0], -2.0 / 9, 1e-15);
    EXPECT_NEAR(sphere({0, 0, 0}, 1, 2).phi, -3, 1e-15);
    // Interior and exterior accelerations must be the negative gradient.
    auto const check = [](auto field, Vec x) {
        constexpr double h = 1.e-5;
        Field const exact = field(x);
        for (int d = 0; d < 3; ++d) {
            Vec a = x, b = x;
            a[d] += h;
            b[d] -= h;
            EXPECT_NEAR(exact.g[d], (field(b).phi - field(a).phi) / (2 * h), 1e-8);
        }
    };
    for (Vec const x : {Vec{0.2, -0.1, 0.15}, Vec{-0.9, 1.2, 0.8}}) {
        check([](Vec const& x) { return prism(x, {0.4, 0.8, 0.5}); }, x);
        check([](Vec const& x) { return spheroid(x, 1, std::sqrt(0.19)); }, x);
    }
    double const c = std::sqrt(0.19);
    EXPECT_NEAR(
        2 * spheroid({0.1, 0, 0}, 1, c).g[0] + spheroid({0, 0, 0.1}, 1, c).g[2], -0.4 * pi, 1.e-13);
}

TEST(LiteratureGravity, TravellingSlabBalancesItsOwnGravity) {
    constexpr double h = 1.e-5;
    for (double x : {-1.25, 0.1, 1.43}) {
        auto const profile = [](double t) { return periodicGas({3 * t, 0, 0}, 0, true, false); };
        auto const u = profile(x);
        double const gradient = (profile(x + h).pressure - profile(x - h).pressure) / (2 * h);
        double const g = -0.3 * std::sin(x) - 0.015 * std::sin(2 * x);
        EXPECT_NEAR(gradient, u.rho * g, 1.e-9);
        EXPECT_NEAR(periodicGas({3 * x, 0, 0}, 3 * pi, true, false).rho, u.rho, 1.e-14);
    }
}

TEST(LiteratureGravity, DispersionAndColdCollapseReferences) {
    Vec const x{0.75, 0, 0};
    EXPECT_NEAR(periodicGas(x, 2 / std::numbers::sqrt3, false, false).rho, 1 + 1.e-6, 1.e-15);
    EXPECT_NEAR(periodicGas(x, 1 / (pi * std::sqrt(5.)), false, true).rho,
        1 + std::numbers::e * 1.e-6, 1.e-15);
    EXPECT_NEAR(freeFallDensity(0), 3 / (4 * pi), 1.e-14);
    EXPECT_NEAR(freeFallDensity(fallTime * (0.5 + 1 / pi)), 6 / pi, 1.e-13);
}

}    // namespace
