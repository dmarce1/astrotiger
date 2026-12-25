#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <span>
#include <stdexcept>
#include <vector>

#include <gtest/gtest.h>

#include "gravity_density.hpp"

namespace {

// Analytic physical derivative of (1 + s*x)^p, independent of the fit.
double derivative(int p, double s, double x, int d) {
    if (d > p)
        return 0.;
    double value = std::pow(1 + s * x, p - d);
    for (int q = 0; q < d; ++q)
        value *= s * (p - q);
    return value;
}

template <int N>
void checkAverageFit() {
    constexpr int n = 8, cells = n * n * n, m = N + 1;
    constexpr double h = 1.25;
    auto const center = [](int i) { return h * (i - 3.5); };
    std::array<double, cells> averages;
    std::vector<double> result(cells * m * m * m);
    for (int p = 0; p <= 6; ++p) {
        auto const average = [=](long double slope, int i) {
            long double const left = 1 + slope * (center(i) - h / 2);
            long double const right = 1 + slope * (center(i) + h / 2);
            return (std::pow(right, p + 1) - std::pow(left, p + 1)) / ((p + 1) * slope * h);
        };
        for (int i = 0; i < n; ++i)
            for (int j = 0; j < n; ++j)
                for (int k = 0; k < n; ++k)
                    averages[(i * n + j) * n + k] =
                        average(.125L, i) * average(-.15L, j) * average(.1L, k);
        gravity::finiteVolumeDensity<N>(n, h, averages, result);
        // These are the eight centers with complete seven-cell stencils.
        for (int i : {3, 4})
            for (int j : {3, 4})
                for (int k : {3, 4})
                    for (int f = 0; f < m * m * m; ++f) {
                        double const expected = derivative(p, .125, center(i), f / (m * m)) *
                            derivative(p, -.15, center(j), f / m % m) *
                            derivative(p, .1, center(k), f % m);
                        EXPECT_NEAR(result[f * cells + (i * n + j) * n + k], expected, 2.e-12)
                            << "N=" << N << " degree=" << p << " component=" << f;
                    }
    }
}

TEST(Gravity, FiniteVolumeDensityPhysicalDerivatives) {
    checkAverageFit<1>();
    checkAverageFit<2>();
    checkAverageFit<3>();
}

TEST(Gravity, FiniteVolumeDensityVacuumExtension) {
    constexpr int n = 3, extended = n + 6;
    constexpr int cells = n * n * n, paddedCells = extended * extended * extended;
    std::array<double, cells> averages{};
    std::array<double, 64 * cells> result;
    result.fill(1.);
    gravity::finiteVolumeDensity<3>(n, .5, averages, result);
    for (double value : result)
        ASSERT_EQ(value, 0.);
    std::vector<double> padded(paddedCells), reference(64 * paddedCells);
    auto const index = [](int t) {
        return ((t / (n * n) + 3) * extended + t / n % n + 3) * extended + t % n + 3;
    };
    for (int t = 0; t < cells; ++t)
        padded[index(t)] = averages[t] = 1. / (t + 1);
    gravity::finiteVolumeDensity<3>(n, .5, averages, result);
    gravity::finiteVolumeDensity<3>(extended, .5, padded, reference);
    for (int f = 0; f < 64; ++f)
        for (int t = 0; t < cells; ++t)
            EXPECT_EQ(result[f * cells + t], reference[f * paddedCells + index(t)]);
}

template <int N>
void checkNodalFit() {
    constexpr int m = N + 1, components = m * m * m;
    constexpr double h = 1.5;
    double const r = h / std::sqrt(5.);
    std::array<double, 4> const x{-h, -r, r, h};
    std::array<double, 64> values{};
    for (int p = -1; p <= 3; ++p) {
        // The first pass uses a completely empty element.
        if (p >= 0)
            for (int t = 0; t < 64; ++t)
                values[t] = derivative(p, .5, x[t / 16], 0) *
                    derivative(p, -.375, x[t / 4 % 4], 0) * derivative(p, .25, x[t % 4], 0);
        std::array<bool, 8 * components> seen{};
        gravity::dgDensity<N>(h, values, [&](int i, int j, int k, int f, double value) {
            ASSERT_TRUE((i == 0 || i == 1) && (j == 0 || j == 1) && (k == 0 || k == 1));
            ASSERT_TRUE(f >= 0 && f < components);
            auto &written = seen[(4 * i + 2 * j + k) * components + f];
            ASSERT_FALSE(written);
            written = true;
            if (p < 0) {
                EXPECT_EQ(value, 0.);
                return;
            }
            double const expected = derivative(p, .5, h * (i - .5), f / (m * m)) *
                derivative(p, -.375, h * (j - .5), f / m % m) *
                derivative(p, .25, h * (k - .5), f % m);
            EXPECT_NEAR(value, expected, 2.e-12)
                << "N=" << N << " degree=" << p << " component=" << f;
        });
        for (bool written : seen)
            ASSERT_TRUE(written);
    }
}

TEST(Gravity, NodalDensityPhysicalDerivatives) {
    checkNodalFit<1>();
    checkNodalFit<2>();
    checkNodalFit<3>();
}

TEST(Gravity, DensityInvalidExtentsAndOverlap) {
    std::array<double, 8> averages{};
    std::array<double, 64> result{};
    auto const overlap = std::span<double const>(result).subspan(2, 8);
    EXPECT_THROW(gravity::finiteVolumeDensity<1>(2, 1., overlap, result), std::invalid_argument);
    EXPECT_THROW(gravity::finiteVolumeDensity<1>(2, 1., averages, {}), std::invalid_argument);
    EXPECT_THROW(gravity::finiteVolumeDensity<1>(2, 1., {}, result), std::invalid_argument);
    EXPECT_THROW(gravity::finiteVolumeDensity<1>(0, 1., {}, {}), std::invalid_argument);
    EXPECT_THROW(gravity::finiteVolumeDensity<1>(std::numeric_limits<int>::max(), 1., {}, {}),
        std::invalid_argument);
    EXPECT_THROW(gravity::finiteVolumeDensity<1>(2, 0., averages, result), std::invalid_argument);
    EXPECT_THROW(gravity::dgDensity<2>(-1., result, [](auto...) {}), std::invalid_argument);
}

}    // namespace
