#include <array>
#include <cmath>
#include <cstddef>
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

}    // namespace
