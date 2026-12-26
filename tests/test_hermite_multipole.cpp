#include <algorithm>
#include <array>
#include <cmath>
#include <numbers>
#include <stdexcept>
#include <utility>

#include <gtest/gtest.h>

#include "gravity.hpp"
#include "gravity_hermite.hpp"

namespace {

using gravity::Hermite;
using gravity::Solver;

// Differentiate -GM/sqrt(x.x) directly. Each pair of derivatives on
// the same coordinate can hit x.x together. For orders up to three
// there is at most one such pair per axis. No harmonic recurrence here.
double pointField(std::array<double, 3> const &x, std::array<int, 3> const &d, double gm) {
    long double const r2 = x[0] * x[0] + x[1] * x[1] + x[2] * x[2];
    long double sum = 0;
    for (int i = 0; i <= d[0] / 2; ++i)
        for (int j = 0; j <= d[1] / 2; ++j)
            for (int k = 0; k <= d[2] / 2; ++k) {
                std::array<int, 3> const pairs{i, j, k};
                long double term = -gm / std::sqrt(r2);
                for (int a = 0; a < 3; ++a) {
                    if (pairs[a])
                        term *= d[a] * (d[a] - 1) / 2;
                    for (int b = 0; b < d[a] - 2 * pairs[a]; ++b)
                        term *= x[a];
                }
                int const order = d[0] + d[1] + d[2] - i - j - k;
                for (int p = 0; p < order; ++p)
                    term *= -(2 * p + 1) / r2;
                sum += term;
            }
    return double(sum);
}

template <int N>
void checkShell(
    Solver const &solver, int n, double h, double gm, std::array<double, 3> const &source) {
    for (int i = -1; i <= n; ++i)
        for (int j = -1; j <= n; ++j)
            for (int k = -1; k <= n; ++k) {
                if (std::min({i, j, k}) >= 0 && std::max({i, j, k}) < n)
                    continue;
                auto const cell = solver.hermiteCell(
                    std::min(i, n - 1), std::min(j, n - 1), std::min(k, n - 1), N);
                std::array<double, 3> const x{
                    h * (i - source[0]), h * (j - source[1]), h * (k - source[2])};
                double const r = std::hypot(x[0], x[1], x[2]);
                for (int a = 0; a <= N; ++a)
                    for (int b = 0; b <= N; ++b)
                        for (int c = 0; c <= N; ++c) {
                            int const q = Hermite<N>::index(a, b, c);
                            double const actual = cell(i == n, j == n, k == n, q);
                            double const exact = pointField(x, {a, b, c}, gm);
                            // Scale by a radial derivative to include symmetry zeros.
                            double scale = gm / r;
                            for (int p = 1; p <= a + b + c; ++p)
                                scale *= p / r;
                            ASSERT_NEAR(actual, exact, 1e-11 * scale)
                                << "ghost " << i << ',' << j << ',' << k << " derivative " << a
                                << ',' << b << ',' << c;
                        }
            }
}

TEST(Gravity, HermiteMultipoleOffCenterPointSource) {
    constexpr int n = 16;
    constexpr double h = 0.25, mass = 2.5, G = 1.75;
    Solver solver(
        n, n * h, {.order = 4, .gravitationalConstant = G, .degree = 16, .hermiteDegree = 1});
    auto density = solver.hermiteSources();
    ASSERT_EQ(density.size(), Hermite<1>::components * n * n * n);
    std::fill(density.begin(), density.end(), 0.);
    // Source radius / nearest ghost radius < 0.102. At p=16 the tail
    // is negligible even for the xyz derivative.
    density[(8 * n + 7) * n + 8] = mass / (h * h * h);
    auto const result = solver.solve(density);
    EXPECT_FALSE(result.outsideExpansion);
    EXPECT_LE(result.final.relativeResidual, 1e-10);
    checkShell<1>(solver, n, h, G * mass, {8., 7., 8.});
}

TEST(Gravity, HermiteMonopoleHighDerivativesAndHarmonicInterior) {
    constexpr int n = 8;
    constexpr double h = 0.375, G = 1.25, mass = 3.;
    Solver solver(n, n * h,
        {.gravitationalConstant = G, .degree = 0, .tolerance = 1e-12, .hermiteDegree = 3});
    auto density = solver.hermiteSources();
    std::fill(density.begin(), density.end(), 0.);
    for (int i : {3, 4})
        for (int j : {3, 4})
            for (int k : {3, 4})
                density[(i * n + j) * n + k] = mass / (8 * h * h * h);
    auto const result = solver.solve(density);
    EXPECT_FALSE(result.outsideExpansion);
    EXPECT_LE(result.final.relativeResidual, 1e-12);
    checkShell<3>(solver, n, h, G * mass, {3.5, 3.5, 3.5});

    // Zero derivative sources still require a nonzero harmonic extension.
    auto const dx = [&](int i, int j, int k) {
        return solver.hermiteCell(i, j, k, 3)(0, 0, 0, Hermite<3>::index(1, 0, 0));
    };
    double const value = dx(6, 3, 4);
    EXPECT_GT(value, 0.);
    EXPECT_DOUBLE_EQ(solver.acceleration(6, 3, 4)[0], -value);
    double const sum =
        dx(5, 3, 4) + dx(7, 3, 4) + dx(6, 2, 4) + dx(6, 4, 4) + dx(6, 3, 3) + dx(6, 3, 5);
    EXPECT_NEAR(sum, 6 * value, 1e-10);
}

TEST(Gravity, HermiteMultipoleMixedSourceUsesOnlyItsOwnPlane) {
    constexpr int n = 4, q = Hermite<2>::index(1, 2, 0);
    constexpr double h = 0.5, G = 1.25;
    Solver solver(n, n * h, {.gravitationalConstant = G, .tolerance = 1e-12, .hermiteDegree = 2});
    auto density = solver.hermiteSources();
    std::fill(density.begin(), density.end(), 0.);
    // A single manufactured physical derivative, with no exterior mass.
    density[((q * n + 1) * n + 2) * n + 1] = 2.;
    solver.solve(density);
    auto const field = [&](int i, int j, int k) {
        return solver.hermiteCell(i, j, k, 2)(0, 0, 0, q);
    };
    EXPECT_EQ(solver.potential(1, 2, 1), 0.);
    EXPECT_EQ(field(-1, 2, 1), 0.);
    double const sum = field(0, 2, 1) + field(2, 2, 1) + field(1, 1, 1) + field(1, 3, 1) +
        field(1, 2, 0) + field(1, 2, 2);
    EXPECT_NEAR(sum - 6 * field(1, 2, 1), 8 * std::numbers::pi * G * h * h, 2e-11);
}

TEST(Gravity, HermiteExplicitMassScalesIndependentlyOfCenterSamples) {
    auto const solve = [](double mass) {
        Solver solver(4, 1., {.gravitationalConstant = 1 / mass, .degree = 0, .hermiteDegree = 1});
        auto source = solver.hermiteSources();
        std::fill(source.begin(), source.end(), 0.);
        gravity::MultipoleMoments moments(0);
        moments.add({}, mass);
        solver.solve(source, std::move(moments));
        return std::array{solver.potential(2, 1, 1), solver.acceleration(2, 1, 1)[0]};
    };
    auto const reference = solve(1.);
    EXPECT_LT(reference[0], 0.);
    EXPECT_LT(reference[1], 0.);
    for (double mass : {0x1p-600, 0x1p600})
        EXPECT_EQ(solve(mass), reference);
}

TEST(Gravity, MultipoleAccumulatorCanBeReusedAfterMove) {
    Solver solver(4, 1., {.degree = 1, .hermiteDegree = 1});
    gravity::MultipoleMoments moments(1);
    auto source = solver.hermiteSources();
    std::fill(source.begin(), source.end(), 0.);
    moments.add({.49, .49, .49}, 1.);
    EXPECT_TRUE(solver.solve(source, std::move(moments)).outsideExpansion);
    std::fill(source.begin(), source.end(), 0.);
    moments.add({}, 1.);
    EXPECT_FALSE(solver.solve(source, std::move(moments)).outsideExpansion);
    EXPECT_LT(solver.potential(1, 1, 1), 0.);
}

TEST(Gravity, HermiteExplicitQuadratureSetsExteriorMass) {
    // A point between centers has no dipole or higher moments at the origin.
    // Keep the interior source independent to check which data sets the wall.
    constexpr int n = 8;
    constexpr double h = 0.375, G = 0.75, mass = 3.5;
    Solver solver(
        n, n * h, {.order = 4, .gravitationalConstant = G, .degree = 4, .hermiteDegree = 1});
    auto source = solver.hermiteSources();
    std::fill(source.begin(), source.end(), 0.);
    source[0] = 1.;
    gravity::MultipoleMoments moments(4);
    moments.add({0., 0., 0.}, mass / (h * h * h));
    EXPECT_FALSE(solver.solve(source, moments).outsideExpansion);
    checkShell<1>(solver, n, h, G * mass, {3.5, 3.5, 3.5});
    moments.add({.49, .49, .49}, 1.);
    std::fill(source.begin(), source.end(), 0.);
    EXPECT_TRUE(solver.solve(source, moments).outsideExpansion);
    EXPECT_THROW(solver.solve(source, gravity::MultipoleMoments(2)), std::invalid_argument);
}

}    // namespace
