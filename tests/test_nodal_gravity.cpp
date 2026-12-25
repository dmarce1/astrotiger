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

TEST(NodalGravity, WeightedReciprocity) {
    using Line = DgNodal<double, 1, 4, Quadrature::gaussLobatto>;
    nodal::IsolatedGravity field(4, 1., 1.);
    std::vector<double> a(64 * 64), b(a.size());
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

// Compact smooth sphere with 4 pi G = 1 and rho = max(1-r^2,0)^4.
// Compare at all LGL nodes, including coincident traces and box corners.
std::array<double, 2> sphereErrors(int side, bool fv) {
    using Line = DgNodal<double, 1, 4, Quadrature::gaussLobatto>;
    using Vector = std::array<double, 3>;
    constexpr double length = 3;
    nodal::IsolatedGravity field(
        side, length, 1 / (4 * std::numbers::pi), 24, true, {.degree = 1, .finiteVolume = fv});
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
        error[0] = std::max(error[0], std::abs(phi[i] - potential));
        for (int d = 0; d < 3; ++d)
            error[1] = std::max(error[1], std::abs(g[i][d] + radial * x[d]));
    }
    return error;
}

TEST(NodalGravity, HermiteSphereRefinement) {
    for (bool fv : {false, true}) {
        auto const coarse = sphereErrors(8, fv), fine = sphereErrors(16, fv);
        EXPECT_LT(fine[0], coarse[0] / 10);
        EXPECT_LT(fine[0], 1.1e-5);
        EXPECT_LT(fine[1], coarse[1] / 10);
        EXPECT_LT(fine[1], 4e-5);
    }
}

}    // namespace
