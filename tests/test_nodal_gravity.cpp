#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <numbers>
#include <stdexcept>
#include <vector>

#include <gtest/gtest.h>

#include "nodal_gravity.hpp"

namespace {

TEST(NodalGravity, CornerMassAndCoincidentTraces) {
    // An LGL corner has relative volume (1/6)^3 and is midway between
    // eight cell centers. Check both a padded and an unpadded domain.
    for (int side : {4, 6}) {
        int const n = side == 4 ? 8 : 16;
        nodal::IsolatedGravity field(side, 2 * side, 1.);
        gravity::Solver direct(
            n, n, {.boundary = gravity::Boundary::james, .order = 4, .symmetricCycles = 24});
        std::vector<double> density(n * n * n);
        int const left = n / 2 - 1;
        for (int i : {left, left + 1})
            for (int j : {left, left + 1})
                for (int k : {left, left + 1})
                    density[(i * n + j) * n + k] = 1.;
        direct.solve(density);
        double expected = 0;
        for (int i : {left, left + 1})
            for (int j : {left, left + 1})
                for (int k : {left, left + 1})
                    expected += direct.potential(i, j, k) / 8;

        auto const trace = [side](int x, int y, int z) {
            int const center = side / 2;
            int const elem = ((center - x) * side + center - y) * side + center - z;
            return std::size_t(64 * elem + 3 * (16 * x + 4 * y + z));
        };
        auto const rho = [&](std::size_t i) { return i == trace(0, 0, 0) ? 1728. : 0.; };
        std::vector<double> phi(side * side * side * 64);
        std::vector<std::array<double, 3>> g(phi.size());
        field.solve(rho, phi, g);
        EXPECT_NEAR(phi[trace(0, 0, 0)], expected, 1.e-12);
        for (int x : {0, 1})
            for (int y : {0, 1})
                for (int z : {0, 1}) {
                    EXPECT_EQ(phi[trace(x, y, z)], phi[trace(0, 0, 0)]);
                    EXPECT_EQ(g[trace(x, y, z)], g[trace(0, 0, 0)]);
                }
    }
}

void checkReciprocity(int side, int degree) {
    using Line = DgNodal<double, 1, 4, Quadrature::gaussLobatto>;
    nodal::IsolatedGravity field(side, 1., 1., 24, true, {.degree = degree, .james = degree > 0});
    std::vector<double> a(64 * side * side * side), b(a.size());
    auto const left = [](std::size_t i) { return i % 13 == 0 ? 2. : 0.; };
    auto const right = [](std::size_t i) { return i % 71 == 0 ? 0. : 1. / (1 + i % 19); };
    field.solve(left, a);
    field.solve(right, b);
    long double ab = 0, ba = 0;
    for (std::size_t i = 0; i < a.size(); ++i) {
        double const w =
            Line::weights[i / 16 % 4] * Line::weights[i / 4 % 4] * Line::weights[i % 4];
        ab += w * left(i) * b[i];
        ba += w * right(i) * a[i];
    }
    EXPECT_LT(ab, 0.);
    EXPECT_LT(std::abs(ab - ba), 1.e-14 * std::abs(ab));
    EXPECT_THROW(field.solve(left, {}), std::invalid_argument);
}

TEST(NodalGravity, WeightedReciprocity) {
    checkReciprocity(4, 0);
}

TEST(NodalGravity, HermiteWeightedReciprocity) {
    for (int degree : {1, 2, 3})
        for (int side : {2, 4, 6, 8})
            checkReciprocity(side, degree);
}

// A reciprocal field shared by two traces must also be insensitive
// to which trace supplied a given mass. Exercise a corner and a face
// whose two elements have different stencil origins.
TEST(NodalGravity, ReciprocalHermiteCoincidentTraces) {
    for (int degree : {1, 2, 3}) {
        constexpr int side = 8;
        nodal::IsolatedGravity field(side, 3., 1., 24, true, {.degree = degree, .james = true});
        ASSERT_TRUE(field.reciprocal());
        std::vector<double> phi(64 * side * side * side), other(phi.size());
        std::vector<std::array<double, 3>> force(phi.size());
        auto const compare = [&](std::size_t a, std::size_t b) {
            field.solve([&](std::size_t i) { return i == a ? 1. : 0.; }, phi, force);
            EXPECT_EQ(phi[a], phi[b]);
            EXPECT_EQ(force[a], force[b]);
            field.solve([&](std::size_t i) { return i == b ? 1. : 0.; }, other);
            EXPECT_EQ(phi, other);
        };
        constexpr int base = 64 * ((3 * side + 3) * side + 3);
        compare(base + 63, base + 64 * (side * side + side + 1));
        compare(base + 16 * 3 + 4 + 2, base + 64 * side * side + 4 + 2);
    }
}

TEST(NodalGravity, ReciprocalHermitePolynomialTransfer) {
    using Line = DgNodal<double, 1, 4, Quadrature::gaussLobatto>;
    constexpr int n = 32;
    constexpr double h = .375;
    for (int degree : {1, 2, 3})
        for (int p = 0; p <= 3; ++p) {
            std::array<double, n> deposit{};
            for (int base = 0; base < n; base += 2) {
                nodal::detail::HermiteTransfer const op(n, base, h, degree);
                for (int q = 0; q < 4; ++q) {
                    double const u = base + 1 + Line::nodes[q] - n / 2;
                    double value = 0, gradient = 0;
                    for (int k = 0; k < op.count; ++k) {
                        double const t = op.first + k + .5 - n / 2;
                        value += op.value[q][k] * std::pow(t, p);
                        gradient += op.slope[q][k] * std::pow(t, p);
                        deposit[op.first + k] += op.value[q][k] * Line::weights[q] * std::pow(u, p);
                    }
                    EXPECT_NEAR(value, std::pow(u, p), 1e-11);
                    EXPECT_NEAR(gradient, p ? p * std::pow(u, p - 1) / h : 0., 5e-11);
                }
            }
            // Check both phases of the repeating LGL mesh for constant and
            // linear mass moments in the bulk, away from boundary closures.
            if (p <= 1)
                for (int i = 8; i < n - 8; ++i)
                    EXPECT_NEAR(deposit[i], std::pow(i + .5 - n / 2, p), 1e-13) << degree;
        }
}

// Compact smooth sphere with 4 pi G = 1 and rho = max(1-r^2,0)^4.
// Compare at all LGL nodes, including coincident traces and box corners.
std::array<double, 2> sphereErrors(int side, nodal::HermiteOptions hermite) {
    using Line = DgNodal<double, 1, 4, Quadrature::gaussLobatto>;
    using Vector = std::array<double, 3>;
    constexpr double length = 3;
    nodal::IsolatedGravity field(side, length, 1 / (4 * std::numbers::pi), 24, true, hermite);
    std::vector<double> phi(64 * side * side * side);
    std::vector<Vector> g(phi.size());
    auto const position = [=](std::size_t i) {
        int cell = i / 64, q = i % 64;
        Vector x;
        for (int d = 2; d >= 0; --d, cell /= side, q /= 4)
            x[d] = length / side * (cell % side - side / 2 + .5 * (1 + Line::nodes[q % 4]));
        return x;
    };
    auto const radius = [](Vector const &x) { return std::hypot(x[0], x[1], x[2]); };
    auto const density = [&](std::size_t i) {
        double const r = radius(position(i));
        return std::pow(std::max(0., 1 - r * r), 4);
    };
    field.solve(density, phi, g);
    std::array<double, 2> error{};
    for (std::size_t i = 0; i < phi.size(); ++i) {
        auto const x = position(i);
        double const r = radius(x), t = std::min(1., r * r);
        double const core = 1. / 3 + t * (-4. / 5 + t * (6. / 7 + t * (-4. / 9 + t / 11)));
        double const radial = r <= 1 ? core : core / (r * r * r);
        double const potential = -r * r * radial - std::pow(1 - t, 5) / 10;
        if (!std::isfinite(phi[i]) || !std::isfinite(g[i][0]) || !std::isfinite(g[i][1]) ||
            !std::isfinite(g[i][2]))
            throw std::runtime_error("Nonfinite sphere solution");
        error[0] = std::max(error[0], std::abs(phi[i] - potential));
        for (int d = 0; d < 3; ++d)
            error[1] = std::max(error[1], std::abs(g[i][d] + radial * x[d]));
    }
    return error;
}

TEST(NodalGravity, HermiteSphereRefinement) {
    for (bool fv : {false, true}) {
        nodal::HermiteOptions const options{.degree = 1, .finiteVolume = fv};
        auto const coarse = sphereErrors(8, options), fine = sphereErrors(16, options);
        EXPECT_LT(fine[0], coarse[0] / 10);
        EXPECT_LT(fine[0], 1.1e-5);
        EXPECT_LT(fine[1], coarse[1] / 10);
        EXPECT_LT(fine[1], 4e-5);
    }
}

TEST(NodalGravity, ReciprocalHermiteSphereRefinement) {
    nodal::HermiteOptions const options{.degree = 1, .james = true};
    auto const coarse = sphereErrors(8, options), fine = sphereErrors(16, options);
    EXPECT_LT(fine[0], coarse[0] / 10);
    EXPECT_LT(fine[0], 1.e-5);
    EXPECT_LT(fine[1], coarse[1] / 10);
    EXPECT_LT(fine[1], 7.e-5);
}

}    // namespace
