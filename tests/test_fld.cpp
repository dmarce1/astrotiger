#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <numbers>
#include <numeric>
#include <span>
#include <stdexcept>
#include <vector>

#include <gtest/gtest.h>

#include "fld.hpp"

namespace {

constexpr int n = 8, cells = n * n * n;

int neighbor(int p, int axis, int step) {
    int const stride = std::array{n * n, n, 1}[axis];
    int const i = p / stride % n;
    return p + ((i + step + n) % n - i) * stride;
}

TEST(Fld, PeriodicCheckerboardFromDiffusionToStreaming) {
    // Unit spacing, unit face energy and zero transverse slopes. Every face
    // has the same diffusivity and the negative Laplacian eigenvalue is 12.
    constexpr double amplitude = 0.7, travel = 0.5;
    fld::Solver solver(n, n);
    std::vector<double> energy(cells);
    for (double chi : {1.e4, 1., 1.e-8, 0.}) {
        SCOPED_TRACE(chi);
        for (int p = 0; p < cells; ++p)
            energy[p] = 1 + ((p / (n * n) + p / n + p) % 2 ? amplitude : -amplitude);
        auto const before = energy;
        double const g = 2 * amplitude;
        double const diffusion = (2 * chi + g) / (6 * chi * chi + 3 * chi * g + g * g);
        auto const result = solver.advance(energy, std::array{chi}, travel);
        EXPECT_GT(result.cycles, 0);
        EXPECT_LE(result.relativeResidual, 1.e-11);
        for (int p = 0; p < cells; ++p)
            ASSERT_NEAR(energy[p], 1 + (before[p] - 1) / (1 + 12 * travel * diffusion), 1.e-10);
    }
}

TEST(Fld, VariableOpacityThreeDimensionalFaceBalance) {
    constexpr double h = 0.25, travel = 0.6;
    std::vector<double> old(cells), chi(cells);
    for (int p = 0; p < cells; ++p) {
        old[p] = 1.6 + 0.04 * ((13 * p + p / n + 5 * (p / (n * n))) % 21);
        chi[p] = 2. + 0.1 * ((7 * p + p / n) % 19);
    }
    auto energy = old;
    fld::Solver solver(n, n * h);
    solver.advance(energy, chi, travel);

    // Reconstruct each periodic face once. These data stay below the flux
    // bound even for the full initial range of energies across one face.
    auto balance = old;
    for (int p = 0; p < cells; ++p) {
        for (int d = 0; d < 3; ++d) {
            int const q = neighbor(p, d, 1);
            double gradient = std::abs(old[q] - old[p]) / h;
            for (int t = 0; t < 3; ++t) {
                if (t == d)
                    continue;
                auto const slope = [&](int i) {
                    return (old[neighbor(i, t, 1)] - old[neighbor(i, t, -1)]) / (2 * h);
                };
                gradient = std::hypot(gradient, (slope(p) + slope(q)) / 2);
            }
            double const extinction = (chi[p] + chi[q]) / 2;
            double const r = gradient / (extinction * (old[p] + old[q]) / 2);
            double const lambda = (2 + r) / (6 + 3 * r + r * r);
            double const transfer = travel * lambda * (energy[q] - energy[p]) / (extinction * h * h);
            balance[p] += transfer;
            balance[q] -= transfer;
        }
    }
    double error = 0, norm = 0;
    for (int p = 0; p < cells; ++p) {
        error = std::hypot(error, balance[p] - energy[p]);
        norm = std::hypot(norm, old[p]);
    }
    EXPECT_LT(error / norm, 2.e-11);
}

TEST(Fld, ThickCosineConvergesToImplicitDiffusion) {
    // Hold D dt fixed, compare to the continuum backward-Euler response.
    // The small relative gradient makes the limiter error negligible here.
    constexpr double k = 2 * std::numbers::pi, chi = 1000, dtD = .01;
    auto const error = [&](int width) {
        std::vector<double> field(width * width * width);
        for (std::size_t p = 0; p < field.size(); ++p)
            field[p] = 1 + .01 * std::cos(k * (p % width + .5) / width);
        fld::Solver solver(width, 1);
        auto const result = solver.advance(field, std::array{chi}, 3 * chi * dtD);
        EXPECT_LE(result.relativeResidual, 1.e-11);
        double worst = 0;
        for (std::size_t p = 0; p < field.size(); ++p) {
            double const response = std::cos(k * (p % width + .5) / width) / (1 + dtD * k * k);
            worst = std::max(worst, std::abs(field[p] - (1 + .01 * response)));
        }
        return worst;
    };
    double const coarse = error(8), fine = error(16);
    EXPECT_LT(fine, 3.e-5);
    EXPECT_GT(coarse / fine, 3.5);
    EXPECT_LT(coarse / fine, 4.5);
}

TEST(Fld, NewGradientAcrossAnInitiallyFlatFaceRemainsCausal) {
    // At a reflecting wall the cumulative change to its left determines
    // the *actual* implicit face transfer independently of the limiter.
    constexpr double travel = .1;
    std::vector<double> field(cells, .01);
    std::fill_n(field.begin(), n * n, 1.);
    fld::Solver solver(n, n, {.boundary = fld::Boundary::reflecting});
    solver.advance(field, std::array{.1}, travel);
    auto const plane = [&](int i) {
        auto const first = field.begin() + i * n * n;
        return std::accumulate(first, first + n * n, 0.) / (n * n);
    };
    double transfer = 0;
    for (int i = 0; i + 1 < n; ++i) {
        transfer += (i == 0 ? 1. : .01) - plane(i);
        EXPECT_LE(std::abs(transfer), travel * .5 * (plane(i) + plane(i + 1)) + 1.e-10);
    }
    EXPECT_GT(plane(2), .01);
}

TEST(Fld, ReflectingGroupsMatchGrayAndConserveSeparately) {
    constexpr std::array chi{1., 2., 1., 100.};
    constexpr double travel = 0.5;
    std::vector<double> energy(chi.size() * cells);
    std::fill_n(energy.begin() + cells, cells, 1.25);
    for (int g : {2, 3})
        std::fill_n(energy.begin() + g * cells, n * n, 1.);
    auto reference = energy;
    fld::Options const options{.boundary = fld::Boundary::reflecting};
    fld::Solver grouped(n, n, options), gray(n, n, options);
    auto const result = grouped.advance(energy, chi, travel);
    std::size_t cycles = 0;
    double residual = 0;
    for (std::size_t g = 0; g < chi.size(); ++g) {
        SCOPED_TRACE(g);
        auto const field = std::span(energy).subspan(g * cells, cells);
        auto const single = std::span(reference).subspan(g * cells, cells);
        double const total = std::accumulate(single.begin(), single.end(), 0.);
        auto const stats = gray.advance(single, std::array{chi[g]}, travel);
        cycles += stats.cycles;
        residual = std::max(residual, stats.relativeResidual);
        EXPECT_NEAR(std::accumulate(field.begin(), field.end(), 0.), total, 1.e-9);
        EXPECT_GE(*std::min_element(field.begin(), field.end()), 0.);
        for (int p = 0; p < cells; ++p) {
            ASSERT_NEAR(field[p], single[p], 1.e-11);
            if (g < 2) {
                ASSERT_DOUBLE_EQ(field[p], g == 0 ? 0. : 1.25);
            }
        }
    }
    EXPECT_EQ(result.cycles, cycles);
    EXPECT_DOUBLE_EQ(result.relativeResidual, residual);
    EXPECT_GT(energy[2 * cells + n * n], energy[3 * cells - 1]);
    EXPECT_GT(energy[3 * cells], energy[2 * cells]);
}

TEST(Fld, TransparentPulseOnANearlyFlatBackground) {
    // At the corners, roundoff in a difference can exceed the requested
    // residual after multiplication by the unregularized face coefficient.
    std::array const chi{0., 1.e-8};
    std::vector<double> energy(2 * cells);
    auto const square = [](int i) {
        double const x = (i + .5) / n - .5;
        return x * x;
    };
    for (int p = 0; p < cells; ++p) {
        double const r2 = square(p % n) + square(p / n % n) + square(p / (n * n));
        energy[p] = energy[p + cells] = 1 + std::exp(-50 * r2);
    }
    double const sum = std::accumulate(energy.begin(), energy.begin() + cells, 0.);
    double const peak = *std::max_element(energy.begin(), energy.end());
    fld::Solver solver(n, 1);
    for (int step = 0; step < 3; ++step) {
        auto const result = solver.advance(energy, chi, .5 / n);
        EXPECT_LE(result.relativeResidual, 1.e-11);
    }
    for (int g : {0, 1}) {
        auto const group = std::span(energy).subspan(g * cells, cells);
        EXPECT_NEAR(std::accumulate(group.begin(), group.end(), 0.), sum, 1.e-10);
        EXPECT_LT(*std::max_element(group.begin(), group.end()), peak);
        EXPECT_GE(*std::min_element(group.begin(), group.end()), 0.);
    }
}

TEST(Fld, RejectsInvalidDataAndUnconvergedSolve) {
    EXPECT_THROW(fld::Solver(n, n, {.maxDiffusionLength = 0}), std::invalid_argument);
    fld::Solver solver(n, n);
    std::vector<double> energy(cells, 1.);
    std::array const chi{1.};
    EXPECT_THROW(solver.advance(std::span(energy).first(cells - 1), chi, 1.), std::invalid_argument);
    EXPECT_THROW(solver.advance(energy, std::array{1., 2.}, 1.), std::invalid_argument);
    EXPECT_THROW(solver.advance(energy, std::array{-1.}, 1.), std::invalid_argument);
    EXPECT_THROW(solver.advance(energy, chi, 0.), std::invalid_argument);
    energy.back() = std::numeric_limits<double>::quiet_NaN();
    EXPECT_THROW(solver.advance(energy, chi, 1.), std::invalid_argument);
    energy.back() = -1.;
    EXPECT_THROW(solver.advance(energy, chi, 1.), std::invalid_argument);
    energy.back() = 2.;
    fld::Solver limited(n, n, {.tolerance = 1.e-14, .maxCycles = 1});
    EXPECT_THROW(limited.advance(energy, chi, 5.), std::runtime_error);
}

}    // namespace
