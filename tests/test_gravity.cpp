#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <numbers>
#include <stdexcept>
#include <utility>
#include <vector>

#include <gtest/gtest.h>

#include "../src/gravity_boundary.hpp"
#include "gravity.hpp"
#include "gravity_hermite.hpp"
#include "signed_gravity_check.hpp"

namespace {

using gravity::Boundary;
using gravity::Solver;

TEST(Gravity, SignedPeriodicCentering) {
    EXPECT_TRUE(signed_gravity::scalar(gravity::Method::multigrid));
}

TEST(Gravity, InvalidRequestsAndNonconvergence) {
    EXPECT_THROW(Solver(12, 1), std::invalid_argument);
    EXPECT_THROW(Solver(8, std::numeric_limits<double>::denorm_min()), std::invalid_argument);
    EXPECT_THROW(Solver(8, 0), std::invalid_argument);
    EXPECT_THROW(Solver(8, 1, {.order = 3}), std::invalid_argument);
    EXPECT_THROW(Solver(8, 1, {.degree = 17}), std::invalid_argument);
    EXPECT_THROW(Solver(8, 1, {.tolerance = 0}), std::invalid_argument);
    EXPECT_THROW(Solver(8, 1, {.symmetricCycles = 2}), std::invalid_argument);
    EXPECT_THROW(Solver(8, 1, {.boundary = Boundary::periodic, .symmetricCycles = -1}),
        std::invalid_argument);
    Solver solver(8, 1, {.maxCycles = 1});
    EXPECT_THROW(solver.solve({}), std::invalid_argument);
    std::vector<double> rho(8 * 8 * 8);
    rho[223] = std::numeric_limits<double>::quiet_NaN();
    EXPECT_THROW(solver.solve(rho), std::invalid_argument);
    rho[223] = 1;
    EXPECT_THROW(solver.solve(rho), std::runtime_error);
    Solver fixed(8, 1, {.boundary = Boundary::periodic, .symmetricCycles = 1});
    EXPECT_THROW(fixed.solve(rho), std::runtime_error);
#ifndef OCTOII_JAMES
    EXPECT_THROW(Solver(8, 1, {.boundary = Boundary::james}), std::invalid_argument);
#endif
}

void checkSymmetricCycles(Boundary boundary) {
    // Stop while the defect is still large. Convergence to the exact
    // solution could otherwise hide a nonsymmetric transfer or smoother.
    constexpr int n = 16;
    std::vector<double> a(n * n * n), b(a.size()), c(a.size());
    for (int i = 0; i < n; ++i) {
        for (int j = 0; j < n; ++j) {
            for (int k = 0; k < n; ++k) {
                double const x = (i + 0.5) / n - 0.55;
                double const y = (j + 0.5) / n - 0.47;
                double const z = (k + 0.5) / n - 0.51;
                int const p = (i * n + j) * n + k;
                a[p] = std::exp(-120 * (x * x + y * y + z * z));
                b[p] = 0.3 + std::sin(5 * x + 4 * y - 2 * z);
                c[p] = a[p] - 0.25 * b[p];
            }
        }
    }
    for (int order : {2, 4}) {
        Solver solver(
            n, 1, {.boundary = boundary, .order = order, .tolerance = 0.5, .symmetricCycles = 3});
        auto const solve = [&](std::vector<double> const& rho) {
            auto const result = solver.solve(rho);
            EXPECT_EQ(result.final.cycles, 3);
            EXPECT_EQ(result.screening.cycles, boundary == Boundary::james ? 3 : 0);
            EXPECT_GT(result.final.relativeResidual, 1e-5);
            std::vector<double> phi(rho.size());
            for (int p = 0; p < n * n * n; ++p) {
                phi[p] = solver.potential(p / (n * n), p / n % n, p % n);
            }
            return phi;
        };
        auto const pa = solve(a), pb = solve(b), pc = solve(c);
        long double defect = 0, scale = 0;
        for (std::size_t p = 0; p < a.size(); ++p) {
            EXPECT_NEAR(pc[p], pa[p] - 0.25 * pb[p], 2e-14);
            defect += a[p] * pb[p] - b[p] * pa[p];
            scale += std::abs(a[p] * pb[p]) + std::abs(b[p] * pa[p]);
        }
        EXPECT_LT(std::abs(defect), 2e-14 * scale);
        Solver converged(n, 1, {.boundary = boundary, .order = order, .symmetricCycles = 20});
        auto const result = converged.solve(a);
        EXPECT_EQ(result.final.cycles, 20);
        EXPECT_LT(result.final.relativeResidual, 1e-10);
        EXPECT_LT(result.screening.relativeResidual, 1e-10);
    }
}

TEST(Gravity, PeriodicFixedCyclesAreLinearAndReciprocal) {
    checkSymmetricCycles(Boundary::periodic);
}

#ifdef OCTOII_JAMES
TEST(Gravity, JamesFixedCyclesAreLinearAndReciprocal) {
    checkSymmetricCycles(Boundary::james);
}
#endif

TEST(Gravity, SmootherScalarFallback) {
    EXPECT_EQ(Solver(2, 1, {.order = 2}).smootherWidth(), 1);
    EXPECT_EQ(Solver(4, 1, {.order = 4}).smootherWidth(), 1);
}

void checkSmootherParity(Boundary boundary, int n, int fixed, int order = 4) {
    SCOPED_TRACE(::testing::Message() << "boundary=" << int(boundary) << " n=" << n
                                     << " cycles=" << fixed << " order=" << order);
    gravity::Options options{.boundary = boundary,
        .order = order,
        .tolerance = fixed ? 0.75 : 1e-10,
        .symmetricCycles = fixed};
    Solver packed(n, 1, options);
    options.simdSmoother = false;
    Solver scalar(n, 1, options);
    ASSERT_EQ(scalar.smootherWidth(), 1);
    ASSERT_GT(packed.smootherWidth(), 1);

    // Asymmetric sources excite all colors and the periodic or isolated ghosts.
    std::vector<double> rho(n * n * n);
    rho[((n / 2 + 1) * n + n / 2 - 2) * n + n / 2] = 1;
    rho[((n / 2 - 2) * n + n / 2) * n + n / 2 + 3] = 0.625;
    if (boundary != Boundary::multipole) {
        rho.front() = 0.25;
        rho.back() = 0.75;
    }
    auto const a = scalar.solve(rho), b = packed.solve(rho);
    EXPECT_EQ(a.outsideExpansion, b.outsideExpansion);
    EXPECT_EQ(a.screening.cycles, b.screening.cycles);
    EXPECT_EQ(a.screening.relativeResidual, b.screening.relativeResidual);
    EXPECT_EQ(a.final.cycles, b.final.cycles);
    EXPECT_EQ(a.final.relativeResidual, b.final.relativeResidual);
    if (fixed) {
        EXPECT_EQ(a.final.cycles, fixed);
        EXPECT_GT(a.final.relativeResidual, 1e-6);
    }
    int const depth = order / 2;
    for (int i = -depth; i < n + depth; ++i) {
        for (int j = -depth; j < n + depth; ++j) {
            for (int k = -depth; k < n + depth; ++k) {
                ASSERT_EQ(scalar.potential(i, j, k), packed.potential(i, j, k))
                    << i << ',' << j << ',' << k;
                if (i >= 0 && i < n && j >= 0 && j < n && k >= 0 && k < n) {
                    ASSERT_EQ(scalar.acceleration(i, j, k), packed.acceleration(i, j, k))
                        << i << ',' << j << ',' << k;
                }
            }
        }
    }
}

TEST(Gravity, PackedSourceMomentsMatchPointwiseAccumulation) {
    // One partial row on common SIMD widths. Zero lanes beyond the active
    // source must not change the exterior convergence warning.
    constexpr int n = 13, degree = 8;
    for (bool extended : {false, true}) {
        std::vector<double> source(n * n * n);
        gravity::MultipoleMoments raw(degree);
        auto const x = [](int i) { return (i + .5) / n - .5; };
        for (int i = 0; i < n; ++i)
            for (int j = 0; j < n; ++j)
                for (int k = 0; k < n; ++k) {
                    if (!extended && std::max({std::abs(i - 6), std::abs(j - 6), std::abs(k - 6)}) > 3)
                        continue;
                    double const rho = (1 + (i + 3 * j + 9 * k) % 17) / 16.;
                    source[(i * n + j) * n + k] = rho;
                    raw.add({x(i), x(j), x(k)}, rho);
                }
        gravity::detail::Multipoles const scalar(n, std::move(raw), degree, 1.);
        gravity::detail::Multipoles const packed(n, source, degree);
        EXPECT_EQ(packed.outside(), extended);
        gravity::detail::Mesh reference(n, 2), actual(n, 2);
        scalar.fill(reference, {}, 1.);
        packed.fill(actual, {}, 1.);
        for (std::size_t i = 0; i < reference.phi.size(); ++i)
            ASSERT_NEAR(reference.phi[i], actual.phi[i], 3.e-13 * (1 + std::abs(reference.phi[i]))) << i;
    }
}

TEST(Gravity, SimdRedBlackCyclesMatchScalar) {
    if (Solver(8, 1, {.order = 2}).smootherWidth() == 1) {
        GTEST_SKIP() << "No multi-lane smoother on this target";
    }
    checkSmootherParity(Boundary::periodic, 8, 1, 2);
    checkSmootherParity(Boundary::periodic, 16, 2, 2);
    checkSmootherParity(Boundary::periodic, 32, 0, 2);
    checkSmootherParity(Boundary::multipole, 32, 0, 2);
#ifdef OCTOII_JAMES
    checkSmootherParity(Boundary::james, 16, 2, 2);
#endif
}

TEST(Gravity, SimdSmootherMatchesScalar) {
    if (Solver(16, 1, {.order = 4}).smootherWidth() == 1) {
        GTEST_SKIP() << "No multi-lane smoother on this target";
    }
    // Inspect the first symmetric cycle before convergence can mask ordering errors.
    checkSmootherParity(Boundary::periodic, 16, 1);
    // Cross a packed post/pre boundary and exercise a runtime-sized row.
    checkSmootherParity(Boundary::periodic, 64, 2);
    checkSmootherParity(Boundary::periodic, 32, 0);
    checkSmootherParity(Boundary::multipole, 32, 0);
#ifdef OCTOII_JAMES
    checkSmootherParity(Boundary::james, 16, 1);
    checkSmootherParity(Boundary::james, 32, 2);
    checkSmootherParity(Boundary::james, 16, 0);
#endif
}

TEST(Gravity, DifferentiatedFourierModeAndPeriodicGhosts) {
    constexpr double pi = std::numbers::pi, length = 3.5, wave = 2 * pi / length;
    constexpr int n = 16;
    constexpr double h = length / n;
    using H = gravity::Hermite<1>;
    Solver solver(n, length,
        {.boundary = Boundary::periodic, .order = 4, .tolerance = 1.e-12, .hermiteDegree = 1});
    auto input = solver.hermiteSources();
    auto const mode = [&](int i, int j, int k, int a, int b, int c) {
        double const phase = wave * h * (i + j - k + .5);
        return (c ? -1. : 1.) * std::pow(wave, a + b + c) * std::sin(phase + (a + b + c) * pi / 2);
    };
    for (int a = 0; a < 2; ++a)
        for (int b = 0; b < 2; ++b)
            for (int c = 0; c < 2; ++c)
                for (int i = 0; i < n; ++i)
                    for (int j = 0; j < n; ++j)
                        for (int k = 0; k < n; ++k)
                            input[((H::index(a, b, c) * n + i) * n + j) * n + k] =
                                mode(i, j, k, a, b, c);
    solver.solve(input);
    double const u = std::sin(pi / n);
    double const factor = -4 * pi * h * h / (12 * u * u * (1 + u * u / 3));
    for (int i : {-1, 4, n - 1})
        for (int j : {-1, 5, n - 1})
            for (int k : {-1, 8, n - 1}) {
                auto const read = solver.hermiteCell(i, j, k, 1);
                for (int q = 0; q < 8; ++q)
                    for (int p = 0; p < 8; ++p) {
                        int const x = p / 4, y = p / 2 % 2, z = p % 2;
                        EXPECT_NEAR(read(x, y, z, q),
                            factor * mode(i + x, j + y, k + z, q / 4, q / 2 % 2, q % 2), 1.e-10);
                    }
            }
    EXPECT_THROW(solver.hermiteCell(0, 0, 0, 2), std::invalid_argument);
    EXPECT_THROW(solver.solve(input.first(n * n * n)), std::invalid_argument);
    EXPECT_THROW(
        Solver(8, 1, {.boundary = Boundary::james, .hermiteDegree = 1}), std::invalid_argument);
    EXPECT_THROW(Solver(8, 1, {.hermiteDegree = 4}), std::invalid_argument);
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

#ifdef OCTOII_JAMES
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

#ifdef OCTOII_JAMES
TEST(Gravity, JamesSecondAndFourthOrder) {
    checkRefinement(Boundary::james);
}
#endif

TEST(Gravity, ReciprocalSourceAndGravityScalesCancel) {
    for (int const degree : {0, 1}) {
        SCOPED_TRACE(degree);
        Solver reference(8, 1, {.hermiteDegree = degree});
        Solver scaled(8, 1, {.gravitationalConstant = 0x1p1022, .hermiteDegree = degree});
        int const components = degree ? 8 : 1;
        std::vector<double> rho(components * 8 * 8 * 8);
        constexpr int center = (3 * 8 + 3) * 8 + 3;
        rho[center] = 1;
        reference.solve(rho);
        rho[center] = 0x1p-1022;
        scaled.solve(rho);
        EXPECT_DOUBLE_EQ(scaled.potential(3, 3, 3), reference.potential(3, 3, 3));
        EXPECT_EQ(scaled.acceleration(4, 3, 3), reference.acceleration(4, 3, 3));
    }
}

TEST(Gravity, HermiteDerivativePlanesScaleWithBoxLength) {
    // With only a monopole, the mixed ninth derivative is driven entirely
    // by the exterior field. Its potential scales as length^(2-9).
    auto const peak = [](int exponent) {
        constexpr int n = 8;
        Solver solver(n, std::ldexp(1., exponent), {.degree = 0, .hermiteDegree = 3});
        auto source = solver.hermiteSources();
        std::fill(source.begin(), source.end(), 0.);
        source[(4 * n + 4) * n + 4] = 1.;
        solver.solve(source);
        double value = 0;
        for (int i = 0; i < n; ++i)
            for (int j = 0; j < n; ++j)
                for (int k = 0; k < n; ++k)
                    value = std::max(value, std::abs(solver.hermiteCell(i, j, k, 3)(0, 0, 0, 63)));
        return std::ldexp(value, 7 * exponent);
    };
    double const reference = peak(0);
    ASSERT_GT(reference, 0.);
    for (int const exponent : {66, -66, 125, -125}) {
        SCOPED_TRACE(exponent);
        EXPECT_NEAR(peak(exponent), reference, 1.e-10 * reference);
    }
}

TEST(Gravity, HermiteDensityDerivativesSetTheirOwnScale) {
    auto const sample = [](double derivative) {
        Solver solver(4, 1., {.degree = 0, .hermiteDegree = 1});
        auto source = solver.hermiteSources();
        std::fill(source.begin(), source.end(), 0.);
        source[4 * 4 * 4 + 21] = derivative;
        solver.solve(source);
        return solver.hermiteCell(1, 1, 1, 1)(0, 0, 0, 1) / derivative;
    };
    double const reference = sample(1.);
    ASSERT_LT(reference, 0.);
    EXPECT_DOUBLE_EQ(sample(0x1p-600), reference);
    EXPECT_DOUBLE_EQ(sample(0x1p600), reference);
}

TEST(Gravity, ExplicitHermiteDipoleMatchesScaledGridMoments) {
    Solver solver(8, 1, {.gravitationalConstant = 0x1p1022, .degree = 1, .hermiteDegree = 1});
    std::vector<double> rho(8 * 8 * 8 * 8);
    rho[(3 * 8 + 3) * 8 + 3] = 0x1p-1024;
    solver.solve(rho);
    auto const phi = solver.potential(3, 3, 3);
    auto const force = solver.acceleration(4, 3, 3);
    gravity::MultipoleMoments moments(1);
    moments.add({-.0625, -.0625, -.0625}, 0x1p-1024);
    solver.solve(rho, moments);
    EXPECT_DOUBLE_EQ(solver.potential(3, 3, 3), phi);
    for (int d = 0; d < 3; ++d) {
        EXPECT_DOUBLE_EQ(solver.acceleration(4, 3, 3)[d], force[d]);
    }
}

TEST(Gravity, FinitePotentialWithLargeConversionFactor) {
    Solver solver(8, 8);
    std::vector<double> rho(8 * 8 * 8);
    constexpr int center = (3 * 8 + 3) * 8 + 3;
    rho[center] = 1;
    solver.solve(rho);
    double const phi = solver.potential(3, 3, 3);
    rho[center] = 0x1p1022;
    solver.solve(rho);
    EXPECT_DOUBLE_EQ(solver.potential(3, 3, 3) / rho[center], phi);
}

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
