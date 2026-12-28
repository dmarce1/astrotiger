#include <algorithm>
#include <array>
#include <cfenv>
#include <cmath>
#include <limits>
#include <numbers>
#include <stdexcept>
#include <vector>

#include <gtest/gtest.h>

#include "gravity.hpp"
#include "gravity_problem.hpp"

namespace {

using gravity::Boundary;
using gravity::Method;
using gravity::Solver;

#ifndef OCTOII_GRAVITY_FFTW
TEST(GravityFft, UnavailableWithoutFftw) {
    EXPECT_THROW(Solver(8, 1., {.method = Method::fft}), std::invalid_argument);
}
#else

TEST(GravityFft, RejectUnsupportedCombinations) {
    EXPECT_THROW(Solver(8, 1., {.method = Method::fft, .dimensions = 1}), std::invalid_argument);
    EXPECT_THROW(Solver(8, 1., {.symmetricCycles = 1, .method = Method::fft}), std::invalid_argument);
    EXPECT_THROW(Solver(8, 1., {.hermiteDegree = 1, .method = Method::fft}), std::invalid_argument);
    EXPECT_THROW(Solver(8, 1., {.method = Method::fft, .fmm = {.leaf = 4}}), std::invalid_argument);
    EXPECT_THROW(Solver(8, 1., {.order = 6}), std::invalid_argument);
    EXPECT_THROW(Solver(8, 1., {.order = 6, .method = Method::fmm}), std::invalid_argument);
    EXPECT_THROW(Solver(4, 1., {.order = 6, .method = Method::fft}), std::invalid_argument);
}

constexpr double length = 2.75, G = 0.625;

void each(int n, int d, int ghosts, auto visit) {
    for (int i = -ghosts; i < n + ghosts; ++i)
        for (int j = -ghosts; j < n + ghosts; ++j)
            for (int k = d == 3 ? -ghosts : 0; k < (d == 3 ? n + ghosts : 1); ++k)
                visit(i, j, k);
}

TEST(GravityFft, PeriodicModesAndGhosts) {
    constexpr int n = 16;
    for (int d : {2, 3})
        for (int order : {2, 4, 6}) {
            Solver solver(n, length, {.boundary = Boundary::periodic, .order = order,
                .gravitationalConstant = G, .method = Method::fft, .dimensions = d});
            auto rho = solver.scalarSource();
            std::array<int, 3> const wave{2, -1, d == 3 ? 3 : 0};
            auto const phase = [&](int i, int j, int k) {
                return (2 * std::numbers::pi / n) * (2 * i - j + wave[2] * k);
            };
            std::size_t p = 0;
            each(n, d, 0, [&](int i, int j, int k) { rho[p++] = 5 + std::cos(phase(i, j, k)); });
            auto const result = solver.solve(rho);
            EXPECT_EQ(result.final.cycles, 0);
            EXPECT_EQ(result.screening.cycles, 0);
            EXPECT_FALSE(result.outsideExpansion);
            double const factor = -G * length * length / (std::numbers::pi * (5 + wave[2] * wave[2]));
            each(n, d, order / 2, [&](int i, int j, int k) {
                ASSERT_NEAR(solver.potential(i, j, k), factor * std::cos(phase(i, j, k)), 4.e-14);
                EXPECT_EQ(solver.potential(i, j, k), solver.potential(i & 15, j & 15, k & 15));
            });
            each(n, d, 0, [&](int i, int j, int k) {
                auto const a = solver.acceleration(i, j, k);
                for (int axis = 0; axis < 3; ++axis) {
                    double const t = 2 * std::numbers::pi * wave[axis] / n;
                    double const symbol = order == 2 ? std::sin(t) : order == 4 ?
                        (8 * std::sin(t) - std::sin(2*t)) / 6 :
                        (45 * std::sin(t) - 9 * std::sin(2*t) + std::sin(3*t)) / 30;
                    EXPECT_NEAR(a[axis], factor * std::sin(phase(i,j,k)) * symbol * n / length, 1.e-13);
                }
                if (d == 2)
                    EXPECT_EQ(a[2], 0.);
            });
            std::fill(rho.begin(), rho.end(), 9.);
            solver.solve(rho);
            each(n, d, order / 2, [&](int i, int j, int k) {
                ASSERT_EQ(solver.potential(i, j, k), 0.);
            });
        }
}

TEST(GravityFft, FiniteCenteredForce) {
    constexpr int n = 8;
    constexpr double largeG = 7.e306, t = 2 * std::numbers::pi / n;
    for (int d : {2, 3})
        for (int order : {2, 4, 6}) {
            SCOPED_TRACE(::testing::Message() << d << "D, order " << order);
            Solver wave(n, n, {.boundary = Boundary::periodic, .order = order,
                .gravitationalConstant = largeG, .method = Method::fft, .dimensions = d});
            auto rho = wave.scalarSource();
            std::size_t p = 0;
            each(n, d, 0, [&](int i, int, int) { rho[p++] = std::sin(t * i); });
            wave.solve(rho);
            // Both samples and the final force fit. Their difference at x=0 does not.
            double const symbol = order == 2 ? std::sin(t) : order == 4 ?
                (8 * std::sin(t) - std::sin(2 * t)) / 6 :
                (45 * std::sin(t) - 9 * std::sin(2 * t) + std::sin(3 * t)) / 30;
            std::feclearexcept(FE_INVALID | FE_OVERFLOW);
            auto const force = wave.acceleration(0, 0);
            EXPECT_EQ(std::fetestexcept(FE_INVALID | FE_OVERFLOW), 0);
            EXPECT_NEAR(force[0] / largeG, n * n * symbol / std::numbers::pi, 1.e-12);
            if (d == 3) {
                gravity::CicStencil const cloud{{{0, 1}, {0, 1}, {0, 1}},
                    {{1., 0.}, {1., 0.}, {1., 0.}}};
                EXPECT_EQ(wave.interpolateAcceleration(cloud), force);
            }
            for (double box : {std::numeric_limits<double>::min(),
                     std::numeric_limits<double>::max()}) {
                Solver empty(n, box, {.boundary = Boundary::periodic, .order = order,
                    .method = Method::fft, .dimensions = d});
                auto zeros = empty.scalarSource();
                std::fill(zeros.begin(), zeros.end(), 0.);
                empty.solve(zeros);
                std::feclearexcept(FE_INVALID | FE_OVERFLOW);
                auto const zero = empty.acceleration(0, 0);
                EXPECT_EQ(std::fetestexcept(FE_INVALID | FE_OVERFLOW), 0);
                EXPECT_EQ(zero, (std::array<double, 3>{}));
            }
        }
}

TEST(GravityFft, CenterIgnoresOutOfRangeForceAcrossSeam) {
    constexpr int n = 8;
    Solver wave(n, 4., {.boundary = Boundary::periodic, .order = 2,
        .gravitationalConstant = 2.8e307, .method = Method::fft});
    auto rho = wave.scalarSource();
    std::size_t p = 0;
    each(n, 3, 0, [&](int i, int, int) { rho[p++] = std::sin((2 * std::numbers::pi / n) * i); });
    wave.solve(rho);

    // The x force fits at (3.75, .25, .25), but exceeds double at i = 0.
    auto const center = wave.acceleration(7, 0, 0);
    ASSERT_TRUE(std::isfinite(center[0]));
    gravity::CicStencil const cloud{{{7, 0}, {0, 1}, {0, 1}}, {{1., 0.}, {1., 0.}, {1., 0.}}};
    std::feclearexcept(FE_INVALID | FE_OVERFLOW);
    auto const force = wave.interpolateAcceleration(cloud);
    EXPECT_EQ(std::fetestexcept(FE_INVALID | FE_OVERFLOW), 0);
    EXPECT_EQ(force, center);
}

TEST(GravityFft, PositiveCornerWeightsBeforeForceNarrowing) {
    constexpr int n = 8;
    constexpr double t = 2 * std::numbers::pi / n;
    gravity::CicStencil const seam{{{7, 0}, {0, 1}, {0, 1}}, {{.75, .25}, {.5, .5}, {.5, .5}}};
    gravity::CicStencil const peak{{{7, 0}, {0, 1}, {0, 1}}, {{.125, .875}, {.5, .5}, {.5, .5}}};
    for (int order : {2, 4, 6}) {
        double const symbol = order == 2 ? std::sin(t) : order == 4 ?
            (8 * std::sin(t) - std::sin(2 * t)) / 6 :
            (45 * std::sin(t) - 9 * std::sin(2 * t) + std::sin(3 * t)) / 30;
        for (bool small : {false, true}) {
            // Reducing L and increasing density keeps the same force while
            // shrinking the potential below the numerator overflow guard.
            double const box = small ? 1. / 128 : 4.;
            double const largeG = small ? 7.e306 : 2.8e307;
            Solver wave(n, box, {.boundary = Boundary::periodic, .order = order,
                .gravitationalConstant = largeG, .method = Method::fft});
            for (double sign : {-1., 1.}) {
                SCOPED_TRACE(::testing::Message() << order << " L=" << box << " sign=" << sign);
                double const amplitude = sign * (small ? 2048. : 1.);
                auto rho = wave.scalarSource();
                std::size_t p = 0;
                each(n, 3, 0, [&](int i, int, int) { rho[p++] = amplitude * std::sin(t * i); });
                wave.solve(rho);
                double const out = sign * std::numeric_limits<double>::infinity();
                std::feclearexcept(FE_INVALID | FE_OVERFLOW);
                EXPECT_EQ(wave.acceleration(0, 0, 0)[0], out);
                EXPECT_EQ(wave.interpolateAcceleration(peak)[0], out);
                auto const force = wave.interpolateAcceleration(seam);
                EXPECT_EQ(std::fetestexcept(FE_INVALID | FE_OVERFLOW), 0);
                double const expected = amplitude * box * n * symbol / std::numbers::pi *
                    (.75 * std::cos(t) + .25);
                EXPECT_NEAR(force[0] / largeG, expected, 1.e-12);
                EXPECT_EQ(force[1], 0.);
                EXPECT_EQ(force[2], 0.);
            }
        }
    }
}

TEST(GravityFft, OppositeOutOfRangeCornersCancel) {
    constexpr int n = 8;
    Solver wave(n, 4., {.boundary = Boundary::periodic, .order = 6,
        .gravitationalConstant = 2.8e307, .method = Method::fft});
    auto rho = wave.scalarSource();
    std::size_t p = 0;
    each(n, 3, 0, [&](int i, int, int) { rho[p++] = i % 4 < 2 ? 3.5 : -3.5; });
    wave.solve(rho);
    // Both half-weighted planes exceed DBL_MAX, with opposite signs.
    double const infinity = std::numeric_limits<double>::infinity();
    ASSERT_EQ(wave.acceleration(0, 0, 0)[0], infinity);
    ASSERT_EQ(wave.acceleration(1, 0, 0)[0], -infinity);
    gravity::CicStencil const cloud{{{0, 1}, {0, 1}, {0, 1}}, {{.5, .5}, {1., 0.}, {1., 0.}}};
    std::feclearexcept(FE_INVALID | FE_OVERFLOW);
    auto const force = wave.interpolateAcceleration(cloud);
    EXPECT_EQ(std::fetestexcept(FE_INVALID | FE_OVERFLOW), 0);
    EXPECT_EQ(force, (std::array<double, 3>{}));
}

TEST(GravityFft, PartiallyAlignedCloudsMatchSeparateCornerForces) {
    constexpr int n = 8;
    for (int order : {2, 4, 6}) {
        Solver field(n, 1., {.boundary = Boundary::periodic, .order = order, .method = Method::fft});
        auto rho = field.scalarSource();
        for (std::size_t p = 0; p < rho.size(); ++p)
            rho[p] = std::sin(.19 * p) + std::cos(.034 * p);
        field.solve(rho);

        // Two bits per direction. Include both sides of an exact center,
        // signed zero and products that vanish only after multiplication.
        for (int mask = 0; mask < 64; ++mask) {
            SCOPED_TRACE(::testing::Message() << order << " mask " << mask);
            gravity::CicStencil cloud{{{7, 0}, {3, 4}, {7, 0}}, {}};
            for (int d = 0; d < 3; ++d) {
                double const weights[]{.125 * (d + 1), -0., 1., std::numeric_limits<double>::min()};
                double const right = weights[(mask >> (2 * d)) & 3];
                cloud.weight[d][0] = 1. - right;
                cloud.weight[d][1] = right;
            }
            auto const reference = cloud.gather(
                [&](int i, int j, int k) { return field.acceleration(i, j, k); });
            EXPECT_EQ(field.interpolateAcceleration(cloud), reference);
        }
    }
}

TEST(GravityFft, IsolatedSphereAndDiskWithOffset) {
    constexpr int n = 32;
    double const h = length / n, radius = 0.3125 * length;
    for (int d : {2, 3}) {
        Solver solver(n, length, {.boundary = Boundary::multipole, .order = 6,
            .gravitationalConstant = G, .method = Method::fft, .dimensions = d});
        auto const sample = [&](int i, int j, int k) {
            std::array<double, 3> const x{(i - 11.5) * h, (j - 19.5) * h, d == 3 ? (k - 13.5) * h : 0.};
            return d == 3 ? problems::gravitySphere(x, radius, 1., G) :
                            problems::gravityDisk(x, length, radius, 1., G);
        };
        auto rho = solver.scalarSource();
        std::size_t p = 0;
        each(n, d, 0, [&](int i, int j, int k) { rho[p++] = sample(i, j, k).density; });
        solver.solve(rho);
        double phi = 0, force = 0;
        each(n, d, 3, [&](int i, int j, int k) {
            auto const ref = sample(i, j, k);
            double const difference = std::abs(solver.potential(i, j, k) - ref.potential);
            ASSERT_TRUE(std::isfinite(difference));
            phi = std::max(phi, difference);
            if (std::min({i,j,k}) >= 0 && std::max({i,j,k}) < n) {
                auto const a = solver.acceleration(i, j, k);
                for (int axis = 0; axis < 3; ++axis) {
                    double const error = std::abs(a[axis] - ref.acceleration[axis]);
                    ASSERT_TRUE(std::isfinite(error));
                    force = std::max(force, error);
                }
            }
        });
        EXPECT_LT(phi, 1.e-5) << d;
        EXPECT_LT(force, 0.004) << d;
    }
}

TEST(GravityFft, CornerSourcesDoNotWrap) {
    constexpr int n = 16;
    for (int d : {2, 3})
        for (int order : {2, 4, 6}) {
            Solver solver(n, length, {.boundary = Boundary::james, .order = order,
                .gravitationalConstant = G, .method = Method::fft, .dimensions = d});
            std::vector<double> source(solver.scalarSource().size());
            source.front() = std::pow(n / length, d);
            solver.solve(source);
            double const self = solver.potential(0, 0);
            auto const opposite = [&](int i) { return solver.potential(i, i, d == 3 ? i : 0); };
            int const g = order / 2;
            double const edge = opposite(n - 1 + g);
            double const r = std::sqrt(double(d)) * (n - 1 + g) / n;
            EXPECT_NEAR(edge, d == 2 ? 2 * G * std::log(r) : -G / (length * r), 0.002);
            EXPECT_NEAR(solver.potential(-g, 0), solver.potential(g, 0), 1.e-13);
            std::swap(source.front(), source.back());
            solver.solve(source);
            EXPECT_NEAR(opposite(-g), edge, 1.e-13);
            EXPECT_NEAR(opposite(n - 1), self, 1.e-13);
            std::fill(source.begin(), source.end(), 0.);
            solver.solve(source);
            EXPECT_EQ(opposite(-g), 0.);
        }
}

TEST(GravityFft, SignedReciprocityAndReuse) {
    for (int d : {2, 3})
        for (auto boundary : {Boundary::periodic, Boundary::multipole, Boundary::james}) {
            constexpr int n = 8;
            Solver solver(n, length, {.boundary = boundary, .order = 4,
                .gravitationalConstant = G, .method = Method::fft, .dimensions = d});
            std::vector<double> x(solver.scalarSource().size()), y(x.size());
            for (std::size_t i = 0; i < x.size(); ++i) {
                x[i] = (int((i * 13) % 61) - 30) / 32.;
                y[i] = (int((i * 17) % 47) - 21) / 32.;
            }
            auto const dot = [&](auto const &source, auto const &test) {
                solver.solve(source);
                std::size_t p = 0;
                long double value = 0;
                each(n, d, 0, [&](int i, int j, int k) {
                    value += test[p++] * solver.potential(i,j,k);
                });
                return value;
            };
            auto const xy = dot(x, y);
            EXPECT_NEAR(xy, dot(y, x), 1.e-12);
            EXPECT_EQ(xy, dot(x, y));
            x.front() = std::numeric_limits<double>::quiet_NaN();
            EXPECT_THROW(solver.solve(x), std::invalid_argument);
            EXPECT_THROW(solver.solve({}), std::invalid_argument);
        }
}

#endif

}    // namespace
