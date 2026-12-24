#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <numbers>
#include <stdexcept>
#include <vector>

#include <gtest/gtest.h>

#include "gravity.hpp"

namespace {

using gravity::Boundary;
using gravity::Solver;

TEST(Gravity, InvalidRequestsAndNonconvergence) {
    EXPECT_THROW(Solver(12, 1), std::invalid_argument);
    EXPECT_THROW(Solver(8, 0), std::invalid_argument);
    EXPECT_THROW(Solver(8, 1, {.order = 3}), std::invalid_argument);
    EXPECT_THROW(Solver(8, 1, {.degree = 17}), std::invalid_argument);
    EXPECT_THROW(Solver(8, 1, {.tolerance = 0}), std::invalid_argument);
    Solver solver(8, 1, {.maxCycles = 1});
    EXPECT_THROW(solver.solve({}), std::invalid_argument);
    std::vector<double> rho(8 * 8 * 8);
    rho[223] = std::numeric_limits<double>::quiet_NaN();
    EXPECT_THROW(solver.solve(rho), std::invalid_argument);
    rho[223] = 1;
    EXPECT_THROW(solver.solve(rho), std::runtime_error);
#ifndef ASTROTIGER_JAMES
    EXPECT_THROW(Solver(8, 1, {.boundary = Boundary::james}), std::invalid_argument);
#endif
}

TEST(Gravity, PeriodicFourierModeAndGauge) {
    constexpr int n = 16;
    constexpr double length = 2.5, G = 0.75, h = length / n;
    double const k = 2 * std::numbers::pi / n;
    std::vector<double> rho(n * n * n);
    for (int i = 0; i < n; ++i) {
        for (int j = 0; j < n; ++j) {
            for (int l = 0; l < n; ++l) {
                rho[(i * n + j) * n + l] = 7 + std::cos(k * (i + 2 * j - 3 * l));
            }
        }
    }
    for (int order : {2, 4}) {
        Solver solver(n, length,
            {.boundary = Boundary::periodic,
                .order = order,
                .gravitationalConstant = G,
                .tolerance = 1e-12});
        auto const result = solver.solve(rho);
        EXPECT_EQ(result.screening.cycles, 0);
        double lambda = 0;
        std::array<double, 3> gradient{};
        for (int d = 0; d < 3; ++d) {
            double const angle = k * (d == 2 ? -3 : d + 1);
            double const s = 2 - 2 * std::cos(angle);
            lambda += s * (order == 2 ? 1 : 1 + s / 12);
            gradient[d] = std::sin(angle) * (order == 2 ? 1 : 1 + s / 6) / h;
        }
        double const amplitude = -4 * std::numbers::pi * G * h * h / lambda;
        double sum = 0;
        for (int i = 0; i < n; ++i) {
            for (int j = 0; j < n; ++j) {
                for (int l = 0; l < n; ++l) {
                    double const phase = k * (i + 2 * j - 3 * l);
                    double const phi = solver.potential(i, j, l);
                    sum += phi;
                    EXPECT_NEAR(phi, amplitude * std::cos(phase), 2e-12);
                    auto const g = solver.acceleration(i, j, l);
                    for (int d = 0; d < 3; ++d) {
                        EXPECT_NEAR(g[d], amplitude * gradient[d] * std::sin(phase), 2e-11);
                    }
                }
            }
        }
        EXPECT_NEAR(sum / rho.size(), 0, 1e-15);
    }
}

TEST(Gravity, PeriodicLocalizedSourceAndReuse) {
    int const n = 32;
    Solver solver(n, 1, {.boundary = Boundary::periodic, .tolerance = 1e-12});
    std::vector<double> rho(n * n * n);
    rho.front() = 0.1;
    solver.solve(rho);
    EXPECT_LT(solver.potential(0, 0, 0), 0);
    std::fill(rho.begin(), rho.end(), 0.1);
    EXPECT_EQ(solver.solve(rho).final.cycles, 0);
    EXPECT_EQ(solver.potential(0, 0, 0), 0);
    EXPECT_EQ(solver.potential(-1, 0, 0), 0);
}

TEST(Gravity, OffAxisHarmonicsMatchLegendreAdditionTheorem) {
    constexpr int n = 16;
    constexpr double h = 0.25, mass = 2.5, G = 1.75;
    std::vector<double> rho(n * n * n);
    rho[(9 * n + 5) * n + 8] = mass / (h * h * h);
    for (int degree : {0, 1, 2, 5, 10, 16}) {
        Solver solver(n, n * h, {.order = 4, .gravitationalConstant = G, .degree = degree});
        EXPECT_FALSE(solver.solve(rho).outsideExpansion);
        for (int axis = 0; axis < 3; ++axis) {
            for (int ghost : {-2, -1, n, n + 1}) {
                std::array<int, 3> p{1, 4, 10};
                p[axis] = ghost;
                double const x = p[0] - 7.5, y = p[1] - 7.5, z = p[2] - 7.5;
                double const r = std::sqrt(x * x + y * y + z * z), a = std::sqrt(8.75);
                double const cosine = (1.5 * x - 2.5 * y + 0.5 * z) / (r * a);
                double sum = 0;
                for (int l = 0; l <= degree; ++l) {
                    sum += std::pow(a / r, l) * std::legendre(l, cosine);
                }
                EXPECT_NEAR(solver.potential(p[0], p[1], p[2]), -G * mass * sum / (h * r), 2e-13);
            }
        }
    }
    std::fill(rho.begin(), rho.end(), 0);
    rho.front() = 1;
    Solver solver(n, 1);
    EXPECT_TRUE(solver.solve(rho).outsideExpansion);
}

#ifdef ASTROTIGER_JAMES
TEST(Gravity, JamesCornerSourceMatchesInfiniteLattice) {
    // Independent reference: integrate cos(k.x)/symbol(k) over [0,pi]^3
    // with measure dk/pi^3. Split by largest component, map each pyramid
    // to pi*(u,u*v,u*w) and use 48-point Gauss rules in each direction.
    int const n = 8;
    for (int order : {2, 4}) {
        Solver solver(n, 1, {.boundary = Boundary::james, .order = order, .tolerance = 1e-12});
        std::vector<double> rho(n * n * n);
        for (int corner : {0, n - 1}) {
            std::fill(rho.begin(), rho.end(), 0);
            rho[(corner * n + corner) * n + corner] = n * n / (4 * std::numbers::pi);
            auto const result = solver.solve(rho);
            EXPECT_GT(result.screening.cycles, 0);
            EXPECT_LE(result.screening.relativeResidual, 1e-12);
            EXPECT_LE(result.final.relativeResidual, 1e-12);
            auto const sample = [&](int i, int j, int k) {
                int const sign = corner == 0 ? 1 : -1;
                return -solver.potential(corner + sign * i, corner + sign * j, corner + sign * k);
            };
            bool const second = order == 2;
            EXPECT_NEAR(sample(0, 0, 0), second ? 0.252731009858663 : 0.219027752385599, 1e-12);
            EXPECT_NEAR(sample(-1, 0, 0), second ? 0.086064343191996 : 0.082902007271574, 1e-12);
            EXPECT_NEAR(sample(2, 1, 3), second ? 0.021157661967896 : 0.021249228032779, 1e-12);
            EXPECT_NEAR(sample(4, -1, 3), second ? 0.015569644294518 : 0.015604292287154, 1e-12);
            if (!second) {
                EXPECT_NEAR(sample(5, 3, -2), 0.012907451365974, 1e-12);
                EXPECT_NEAR(sample(1, 9, 2), 0.008581517787548, 1e-12);
            }
            for (double g : solver.acceleration(corner, corner, corner)) {
                EXPECT_NEAR(g, 0, 1e-11);
            }
        }
    }
}
#endif

// A displaced smooth source exercises all moment components and both
// boundary layers. Cut the Gaussian at 8 sigma, losing <1e-13 of the mass.
std::array<double, 2> gaussianErrors(Boundary boundary, int order, int n) {
    constexpr double sigma = 0.052, G = 1.23, pi = std::numbers::pi;
    double const h = 1.0 / n;
    auto const point = [h](int i, int j, int k) {
        return std::array{(i + 0.5) * h - 0.53, (j + 0.5) * h - 0.46, (k + 0.5) * h - 0.515};
    };
    auto const norm2 = [](auto const& x) { return x[0] * x[0] + x[1] * x[1] + x[2] * x[2]; };
    std::vector<double> rho(n * n * n);
    double const factor = std::pow(2 * pi * sigma * sigma, -1.5);
    for (int i = 0; i < n; ++i) {
        for (int j = 0; j < n; ++j) {
            for (int k = 0; k < n; ++k) {
                double const q = norm2(point(i, j, k)) / (2 * sigma * sigma);
                rho[(i * n + j) * n + k] = q < 32 ? factor * std::exp(-q) : 0;
            }
        }
    }
    Solver solver(n, 1,
        {.boundary = boundary,
            .order = order,
            .gravitationalConstant = G,
            .degree = 10,
            .tolerance = 1e-11});
    auto const result = solver.solve(rho);
    EXPECT_FALSE(result.outsideExpansion);
    EXPECT_LT(result.final.cycles, 20);
    double ep = 0, np = 0, eg = 0, ng = 0;
    for (int i = 0; i < n; ++i) {
        for (int j = 0; j < n; ++j) {
            for (int k = 0; k < n; ++k) {
                auto const x = point(i, j, k);
                double const r = std::sqrt(norm2(x));
                double const u = r / (std::sqrt(2.0) * sigma);
                double const phi = -G * std::erf(u) / r;
                double const a = (phi + G * std::sqrt(2 / pi) * std::exp(-u * u) / sigma) / (r * r);
                auto const g = solver.acceleration(i, j, k);
                ep += std::pow(solver.potential(i, j, k) - phi, 2);
                np += phi * phi;
                for (int d = 0; d < 3; ++d) {
                    eg += std::pow(g[d] - a * x[d], 2);
                    ng += std::pow(a * x[d], 2);
                }
            }
        }
    }
    return {std::sqrt(ep / np), std::sqrt(eg / ng)};
}

void checkRefinement(Boundary boundary) {
    for (int order : {2, 4}) {
        auto const coarse = gaussianErrors(boundary, order, 32);
        auto const fine = gaussianErrors(boundary, order, 64);
        for (int field = 0; field < 2; ++field) {
            double const rate = std::log2(coarse[field] / fine[field]);
            EXPECT_GT(rate, order - 0.35) << "order=" << order << " field=" << field;
        }
    }
}

TEST(Gravity, MultipoleSecondAndFourthOrder) {
    checkRefinement(Boundary::multipole);
}

#ifdef ASTROTIGER_JAMES
TEST(Gravity, JamesSecondAndFourthOrder) {
    checkRefinement(Boundary::james);
}
#endif

TEST(Gravity, ExtremeDensityScalesPreserveLinearity) {
    Solver solver(8, 1);
    std::vector<double> rho(8 * 8 * 8);
    rho[(3 * 8 + 3) * 8 + 3] = 1;
    solver.solve(rho);
    double const phi = solver.potential(3, 3, 3);
    ASSERT_LT(phi, 0);
    for (double scale : {1e-170, 1e165}) {
        rho[(3 * 8 + 3) * 8 + 3] = scale;
        solver.solve(rho);
        EXPECT_NEAR(solver.potential(3, 3, 3) / scale, phi, 1e-13);
    }
}

}    // namespace
