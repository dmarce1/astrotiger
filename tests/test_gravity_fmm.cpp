#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <numbers>
#include <stdexcept>
#include <vector>

#include <gtest/gtest.h>

#include "../src/gravity_fmm_isolated.hpp"
#include "gravity.hpp"
#include "gravity_problem.hpp"

namespace {

using Cell = std::array<int, 3>;
using gravity::Boundary;
using gravity::FmmOptions;
using gravity::Solver;
constexpr double length = 2, G = 0.75;

double potential(Solver const& solver, Cell p) {
    return solver.potential(p[0], p[1], p[2]);
}

// A direct off-source reference in box units. Sum both signs of every wave at
// a different Ewald splitting parameter. Constants cancel for a neutral pair.
double kernel(Cell target, Cell source, int n, int dimensions, bool periodic) {
    double const x = double(target[0] - source[0]) / n;
    double const y = double(target[1] - source[1]) / n;
    double const z = double(target[2] - source[2]) / n;
    double const scale = dimensions == 2 ? G : G / length;
    if (!periodic) {
        double const r2 = x * x + y * y + z * z;
        return scale * (dimensions == 2 ? std::log(r2) : -1 / std::sqrt(r2));
    }
    constexpr double alpha = 2.7, pi = std::numbers::pi;
    int const extent = dimensions == 2 ? 0 : 5;
    double sum = pi / (alpha * alpha);
    for (int i = -5; i <= 5; ++i)
        for (int j = -5; j <= 5; ++j)
            for (int k = -extent; k <= extent; ++k) {
                double const r2 = (x + i) * (x + i) + (y + j) * (y + j) + (z + k) * (z + k);
                if (r2 == 0) {
                    // Regular part after removing the central free-space singularity.
                    sum += dimensions == 2 ? std::numbers::egamma + 2 * std::log(alpha) :
                                             2 * alpha / std::sqrt(pi);
                } else if (dimensions == 2) {
                    sum += std::expint(-alpha * alpha * r2);
                } else {
                    double const r = std::sqrt(r2);
                    sum -= std::erfc(alpha * r) / r;
                }
                int const wave2 = i * i + j * j + k * k;
                if (wave2 != 0) {
                    double const phase = 2 * pi * (i * x + j * y + k * z);
                    sum -= std::cos(phase) * std::exp(-pi * pi * wave2 / (alpha * alpha)) /
                        (pi * wave2);
                }
            }
    return scale * sum;
}

void checkPair(int dimensions, Boundary boundary, int n, FmmOptions fmm = {}) {
    SCOPED_TRACE(::testing::Message() << "dim=" << dimensions << " boundary=" << int(boundary));
    bool const periodic = boundary == Boundary::periodic;
    auto const cell = [=](int i, int j, int k) -> Cell { return {i, j, dimensions == 2 ? 0 : k}; };
    auto const index = [=](Cell p) {
        int const ij = p[0] * n + p[1];
        return dimensions == 2 ? ij : ij * n + p[2];
    };
    Solver solver(n, length,
        {.boundary = boundary,
            .order = 4,
            .gravitationalConstant = G,
            .method = gravity::Method::fmm,
            .dimensions = dimensions,
            .fmm = fmm});
    Cell const a = cell(0, 1, 0), b = cell(3 * n / 4, n / 2 + 1, n / 2 - 2);
    Cell const c = cell(n - 1, n - 1, n - 1), d = cell(n / 2, 3, n / 2 + 2);
    // Nonzero net mass also checks the additive convention for isolated 2D.
    double const weight = periodic ? -1 : -0.375;
    double const density = std::pow(n / length, dimensions);
    std::vector<double> rho(dimensions == 2 ? n * n : n * n * n);
    ASSERT_EQ(solver.scalarSource().size(), rho.size());
    rho[index(a)] = density;
    rho[index(b)] = weight * density;
    solver.solve(rho);
    auto const exact = [&](Cell p) {
        return kernel(p, a, n, dimensions, periodic) +
            weight * kernel(p, b, n, dimensions, periodic);
    };
    double const shift = periodic ? potential(solver, d) - exact(d) : 0;
    auto const check = [&](Cell p) {
        EXPECT_NEAR(potential(solver, p) - shift, exact(p), 2.e-4)
            << p[0] << ',' << p[1] << ',' << p[2];
    };
    check(c);
    check(cell(n - 1, 1, 0));    // One cell across the periodic seam.
    check(cell(1, n / 2, 4));
    check(cell(n / 2 - 1, 3 * n / 4, 6));
    if (!periodic) {
        check(cell(-2, 3, 1));
        check(cell(2, n, 4));
        if (dimensions == 3)
            check(cell(4, 5, n + 1));
    } else {
        EXPECT_EQ(potential(solver, cell(-1, -1, -1)), potential(solver, c));
        EXPECT_EQ(potential(solver, cell(n + 1, 2, 3)), potential(solver, cell(1, 2, 3)));
        long double sum = 0;
        for (int i = 0; i < n; ++i)
            for (int j = 0; j < n; ++j)
                for (int k = 0; k < (dimensions == 2 ? 1 : n); ++k)
                    sum += solver.potential(i, j, k);
        EXPECT_NEAR(sum / rho.size(), 0., 1.e-12);
        double const first = potential(solver, c);
        auto const input = solver.scalarSource();
        for (std::size_t i = 0; i < rho.size(); ++i)
            input[i] = rho[i] + 32;
        solver.solve(input);
        EXPECT_NEAR(potential(solver, c), first, 1.e-12);
    }
    // Exchange source and probe pairs. This tests adjointness of the tree
    // translations independently of the approximation error in the kernel.
    double const forward = potential(solver, c) - potential(solver, d);
    auto const input = solver.scalarSource();
    std::fill(input.begin(), input.end(), 0.);
    input[index(c)] = density;
    input[index(d)] = -density;
    solver.solve(input);
    EXPECT_NEAR(potential(solver, a) + weight * potential(solver, b), forward, 1.e-11);
    std::fill(rho.begin(), rho.end(), periodic ? 32. : 0.);
    solver.solve(rho);
    EXPECT_EQ(potential(solver, c), 0);
    EXPECT_EQ(potential(solver, cell(-2, 1, 0)), 0);
}

#if defined(__AVX512F__) || defined(__AVX2__)
TEST(GravityFmm, IsolatedPacketPreservesSignsCutsAndRepeatedTargets) {
    using namespace gravity::detail::fmm_kernel;
    constexpr int count = 50;    // Degree six, including the two-coefficient tail.
    using Tensor = std::array<double, count + 1>;
    using Signs = std::array<std::int8_t, count + 1>;
    struct Pair {
        Tensor const* input;
        Signs const* sign;
        Tensor* output;
    };
    struct {
        Lane source[count], part[count];
    } work{};
    Pair pairs[lanes];
    Signs sign[lanes]{};
    Tensor input[lanes]{}, actual[2]{}, expected[2]{};
    for (int k = 0; k < lanes; ++k) {
        int const target = k < 3 ? 0 : 1;
        pairs[k] = {&input[k], &sign[k], &actual[target]};
        for (int i = 0; i < count; ++i) {
            input[k][i] = 100 * k + i + 1;
            sign[k][i] = ((i / (k + 1)) & 1) ? -1 : 1;
        }
        // The first three contributions to coefficient zero must add in order.
        if (k < 3)
            input[k][count - 1] = sign[k][count - 1] * (k == 1 ? 1. : (k == 0 ? 0x1p54 : -0x1p54));
        for (int i = 0; i < count; ++i) {
            int const j = count - 1 - i;
            expected[target][i] += sign[k][i] * (sign[k][j] * input[k][j]);
        }
    }
    actual[0][count] = expected[0][count] = 27;
    isolatedPacket(count, pairs, work, [&] {
        for (int i = 0; i < count; ++i)
            work.part[i] += work.source[count - 1 - i];
    });
    EXPECT_EQ(actual[0], expected[0]);
    EXPECT_EQ(actual[1], expected[1]);
}
#endif

TEST(GravityFmm, IsolatedSignedPairAndGhosts) {
    for (int dimensions : {2, 3})
        for (auto boundary : {Boundary::multipole, Boundary::james})
            checkPair(dimensions, boundary, dimensions == 2 ? 32 : 16);
}

TEST(GravityFmm, PeriodicDipoleMatchesIndependentEwaldSum) {
    for (int dimensions : {2, 3})
        for (int n : {8, 16, 32})
            checkPair(dimensions, Boundary::periodic, n);
    checkPair(3, Boundary::periodic, 16, {.degree = 14, .separation2 = 16, .leaf = 8});
}

TEST(GravityFmm, TunedTreesAreReciprocalForDenseAndSparseSources) {
    constexpr int n = 16;
    std::vector<double> dense(n * n * n), sparse(dense.size());
    for (int p = 0; p < n * n * n; ++p)
        dense[p] = 1. + (p / (n * n) - 2 * (p / n % n) + 3 * (p % n) + p % 23) / 64.;
    // Zero mean keeps empty leaves empty even after the periodic projection.
    sparse[2] = 3;
    sparse[(14 * n + 13) * n + 11] = -2;
    sparse[(3 * n + 15) * n + 9] = -1;
    for (auto boundary : {Boundary::periodic, Boundary::james}) {
        for (auto fmm : {FmmOptions{.degree = 6, .separation2 = 4, .leaf = 4},
                 FmmOptions{.degree = 10, .separation2 = 10, .leaf = 8, .smooth = true}}) {
            SCOPED_TRACE(
                ::testing::Message() << "boundary=" << int(boundary) << " degree=" << fmm.degree);
            Solver solver(n, length,
                {.boundary = boundary, .order = 4, .method = gravity::Method::fmm, .fmm = fmm});
            auto const exchange = [&](auto const& source, auto const& probe) {
                solver.solve(source);
                long double sum = 0;
                std::size_t p = 0;
                for (int i = 0; i < n; ++i)
                    for (int j = 0; j < n; ++j)
                        for (double phi : solver.potentialRow(i, j))
                            sum += probe[p++] * phi;
                return double(sum);
            };
            double const forward = exchange(dense, sparse);
            ASSERT_GT(std::abs(forward), 1.e-5);
            EXPECT_NEAR(exchange(sparse, dense), forward, 1.e-12 * (1 + std::abs(forward)));
        }
    }
}

TEST(GravityFmm, DistanceCutsPreserveReciprocity) {
    for (int d : {2, 3})
        for (auto boundary : {Boundary::periodic, Boundary::multipole})
            checkPair(d, boundary, d == 2 ? 64 : 32, {.degreeCuts2 = {11, 18}});
}

TEST(GravityFmm, UniformCutMatchesLowerDegreeIncludingGhosts) {
    // At the first far shell every translation drops exactly two ranks.
    // Higher ranks in the shifts cannot contribute to this truncated field.
    constexpr int n = 16;
    for (int b : {4, 8}) {
        FmmOptions const low{.degree = 6, .separation2 = 4, .leaf = b, .smooth = true};
        FmmOptions const cut{
            .degree = 8, .separation2 = 4, .leaf = b, .smooth = true, .degreeCuts2 = {4}};
        auto const make = [](FmmOptions fmm) {
            return Solver(n, length, {.order = 4, .method = gravity::Method::fmm, .fmm = fmm});
        };
        auto expected = make(low);
        auto actual = make(cut);
        std::vector<double> rho(n * n * n);
        for (int i = 0; i < n * n * n; i += 2) {
            rho[i] = (i % 11 - 5) / 32.;
            rho[i + 1] = -rho[i];
        }
        for (bool sparse : {false, true}) {
            if (sparse)
                std::fill(rho.begin() + 32, rho.end(), 0.);
            expected.solve(rho);
            actual.solve(rho);
            for (int i = -3; i < n + 3; ++i)
                for (int j = -3; j < n + 3; ++j)
                    for (int k = -3; k < n + 3; ++k)
                        ASSERT_NEAR(actual.potential(i, j, k), expected.potential(i, j, k), 1.e-13);
        }
    }
}

TEST(GravityFmm, OversizedLeafAndSmoothCornerStencils) {
    Solver tiny(2, length,
        {.boundary = Boundary::periodic,
            .method = gravity::Method::fmm,
            .fmm = {.degree = 8, .leaf = 8}});
    auto source = tiny.scalarSource();
    source.front() = 1;
    tiny.solve(source);
    EXPECT_LT(tiny.potential(0, 0, 0), 0);
    EXPECT_EQ(tiny.potential(-1, 2, -1), tiny.potential(1, 0, 1));
    for (double g : tiny.acceleration(1, 0, 1))
        EXPECT_EQ(g, 0.);

    constexpr int n = 4;
    constexpr double h = length / n;
    for (auto boundary : {Boundary::multipole, Boundary::periodic}) {
        Solver solver(n, length,
            {.boundary = boundary,
                .order = 4,
                .gravitationalConstant = G,
                .method = gravity::Method::fmm,
                .fmm = {.leaf = 8, .smooth = true}});
        auto rho = solver.scalarSource();
        rho[(n + 2) * n + 2] = 1 / (h * h * h);
        solver.solve(rho);
        if (boundary == Boundary::periodic) {
            EXPECT_EQ(solver.potential(-3, 6, -3), solver.potential(1, 2, 1));
        } else {
            EXPECT_NEAR(
                solver.potential(-3, 6, -3), kernel({-3, 6, -3}, {1, 2, 2}, n, 3, false), 1.e-13);
        }
        for (Cell x : {Cell{0, 3, 0}, Cell{3, 0, 3}}) {
            auto const g = solver.acceleration(x[0], x[1], x[2]);
            for (int axis = 0; axis < 3; ++axis) {
                auto const delta = [&](int r) {
                    auto lo = x, hi = x;
                    lo[axis] -= r;
                    hi[axis] += r;
                    return potential(solver, lo) - potential(solver, hi);
                };
                double const exact = (45 * delta(1) - 9 * delta(2) + delta(3)) / (60 * h);
                EXPECT_NEAR(g[axis], exact, 1.e-13);
            }
        }
    }
}

TEST(GravityFmm, CentralCorrectionAndPlanarRows) {
    for (int dimensions : {2, 3}) {
        for (int n : {2, 4, 8}) {
            Solver solver(n, length,
                {.gravitationalConstant = G,
                    .method = gravity::Method::fmm,
                    .dimensions = dimensions});
            auto rho = solver.scalarSource();
            rho.front() = std::pow(n / length, dimensions);
            solver.solve(rho);
            double const regular = kernel({}, {}, n, dimensions, true);
            double const expected = dimensions == 2 ? -regular - 2 * G * std::log(n) : -n * regular;
            EXPECT_NEAR(solver.potential(0, 0, 0), expected, 2.e-13);
            if (dimensions == 2) {
                auto const row = solver.potentialRow(1);
                ASSERT_EQ(row.size(), std::size_t(n));
                EXPECT_EQ(row[0], solver.potential(1, 0));
                EXPECT_EQ(row.back(), solver.potential(1, n - 1));
                EXPECT_EQ(solver.acceleration(1, 0)[2], 0);
            }
        }
    }
}

std::array<double, 2> fieldErrors(
    int dimensions, bool periodic, int n, int order, FmmOptions fmm = {}) {
    Solver solver(n, length,
        {.boundary = periodic ? Boundary::periodic : Boundary::multipole,
            .order = order,
            .gravitationalConstant = G,
            .method = gravity::Method::fmm,
            .dimensions = dimensions,
            .fmm = fmm});
    auto const each = [&](auto const& visit) {
        std::size_t p = 0;
        for (int i = 0; i < n; ++i)
            for (int j = 0; j < n; ++j)
                for (int k = 0; k < (dimensions == 2 ? 1 : n); ++k) {
                    double const h = length / n;
                    std::array<double, 3> const x{(i + .5 - n / 2) * h, (j + .5 - n / 2) * h,
                        dimensions == 2 ? 0 : (k + .5 - n / 2) * h};
                    auto const ref = periodic ?
                        problems::gravityWave(x, length, 1., G, dimensions) :
                        dimensions == 2 ? problems::gravityDisk(x, length, .375 * length, 1., G) :
                                          problems::gravitySphere(x, .375 * length, 1., G);
                    visit(p++, i, j, k, ref);
                }
    };
    auto rho = solver.scalarSource();
    each([&](std::size_t p, int, int, int, auto const& ref) { rho[p] = ref.density; });
    auto const stats = solver.solve(rho);
    EXPECT_EQ(stats.final.cycles, 0);
    EXPECT_EQ(stats.screening.cycles, 0);
    double error = 0, norm = 0, forceError = 0, forceNorm = 0;
    each([&](std::size_t, int i, int j, int k, auto const& ref) {
        double const difference = solver.potential(i, j, k) - ref.potential;
        error += difference * difference;
        norm += ref.potential * ref.potential;
        auto const g = solver.acceleration(i, j, k);
        for (int d = 0; d < dimensions; ++d) {
            double const diff = g[d] - ref.acceleration[d];
            forceError += diff * diff;
            forceNorm += ref.acceleration[d] * ref.acceleration[d];
        }
    });
    return {std::sqrt(error / norm), std::sqrt(forceError / forceNorm)};
}

TEST(GravityFmm, PeriodicWaveAndCompactMassConverge) {
    for (int dimensions : {2, 3})
        for (bool periodic : {false, true}) {
            SCOPED_TRACE(::testing::Message() << "dim=" << dimensions << " periodic=" << periodic);
            auto const coarse = fieldErrors(dimensions, periodic, 16, 4);
            auto const fine = fieldErrors(dimensions, periodic, 32, 4);
            EXPECT_LT(fine[0], 3.e-4);
            EXPECT_LT(fine[1], 2.e-3);
            EXPECT_LT(fine[0], 0.3 * coarse[0]);
            EXPECT_LT(fine[1], 0.3 * coarse[1]);
        }
}

TEST(GravityFmm, SmoothWaveAndCompactMassConverge) {
    for (bool periodic : {false, true}) {
        SCOPED_TRACE(::testing::Message() << "periodic=" << periodic);
        auto const coarse = fieldErrors(3, periodic, 8, 4, {.smooth = true});
        auto const fine = fieldErrors(3, periodic, 16, 4, {.smooth = true});
        EXPECT_LT(fine[0], periodic ? 1.e-4 : 2.e-4);
        EXPECT_LT(fine[1], periodic ? 1.e-4 : 4.e-3);
        EXPECT_LT(fine[0], 0.12 * coarse[0]);
        EXPECT_LT(fine[1], 0.12 * coarse[1]);
    }
}

TEST(GravityFmm, DensePeriodicVariableOrder) {
    auto const error = fieldErrors(3, true, 32, 4, {.smooth = true, .degreeCuts2 = {11, 18}});
    EXPECT_LT(error[0], 1.64585e-5);
    EXPECT_LT(error[1], 3.28604e-5);
}

TEST(GravityFmm, InvalidTuning) {
    using gravity::Method;
    for (auto fmm : {FmmOptions{.degree = 4}, FmmOptions{.degree = 9}, FmmOptions{.degree = 16},
             FmmOptions{.separation2 = 3}, FmmOptions{.separation2 = 17}, FmmOptions{.leaf = 2},
             FmmOptions{.leaf = 6}, FmmOptions{.degreeCuts2 = {8}},
             FmmOptions{.degreeCuts2 = {11, 11}}, FmmOptions{.degreeCuts2 = {11, 0, 18}},
             FmmOptions{.degree = 8, .degreeCuts2 = {11, 18}}})
        EXPECT_THROW(Solver(8, 1., {.method = Method::fmm, .fmm = fmm}), std::invalid_argument);
    EXPECT_THROW(
        Solver(8, 1., {.method = Method::fmm, .fmm = {.smooth = true}}), std::invalid_argument);
    for (auto fmm : {FmmOptions{.degree = 10}, FmmOptions{.separation2 = 5}, FmmOptions{.leaf = 4},
             FmmOptions{.smooth = true}}) {
        gravity::Options const planar{
            .order = 4, .method = Method::fmm, .dimensions = 2, .fmm = fmm};
        EXPECT_THROW(Solver(8, 1., planar), std::invalid_argument);
    }
}

TEST(GravityFmm, InvalidCombinations) {
    using gravity::Method;
    EXPECT_THROW(Solver(8, 1., {.dimensions = 2}), std::invalid_argument);
    EXPECT_THROW(Solver(8, 1., {.method = Method::fmm, .dimensions = 1}), std::invalid_argument);
    EXPECT_THROW(Solver(8, 1., {.hermiteDegree = 1, .method = Method::fmm}), std::invalid_argument);
    EXPECT_THROW(
        Solver(8, 1., {.symmetricCycles = 2, .method = Method::fmm}), std::invalid_argument);
    Solver planar(8, 1., {.method = Method::fmm, .dimensions = 2});
    EXPECT_THROW(planar.solve(std::vector<double>(512)), std::invalid_argument);
}

}    // namespace
