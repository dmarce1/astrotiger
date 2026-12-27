#include <cmath>
#include <stdexcept>

#include <gtest/gtest.h>

#include "fo_ccz4.hpp"
#include "valencia.hpp"

namespace {

using namespace valencia;
constexpr double gasGamma = 4.0 / 3.0;

void checkFields(Conserved const &actual, Conserved const &expected) {
    for (int i = 0; i < 5; ++i) {
        EXPECT_NEAR(actual[i], expected[i], 2e-12) << "field " << i;
    }
}

// dl² = 4[(dx+dy)² + dy² + dz²], sqrt(gamma) = 8, gamma^xx = 1/2.
fo_ccz4::State shearedMetric() {
    auto g = fo_ccz4::minkowski();
    g[fo_ccz4::metric(0, 1)] = 1;
    g[fo_ccz4::metric(1, 1)] = 2;
    g[fo_ccz4::logPhi] = std::log(0.5);
    g[fo_ccz4::logAlpha] = std::log(0.75);
    g[fo_ccz4::beta] = 0.125;
    g[fo_ccz4::beta + 1] = -0.125;
    return g;
}

TEST(Valencia, MinkowskiLimitMatchesBoostedSrhdGas) {
    auto const g = fo_ccz4::minkowski();
    auto const u = fromPrimitive(g, {1, {0.6, 0, 0}, 1}, gasGamma);
    Point const gas(g, u, gasGamma);
    // W=5/4, h=5. The conserved energy excludes the lab-frame rest mass.
    checkFields(u, {4.6875, 0, 0, 1.25, 5.5625});
    checkFields(gas.flux(g, u, 0), {3.8125, 0, 0, 0.75, 3.9375});
    auto const transverse = gas.eigenvalues(g, 1);
    EXPECT_NEAR(transverse.lower(), -8 / std::sqrt(339.), 2e-13);
    EXPECT_NEAR(transverse.upper(), 8 / std::sqrt(339.), 2e-13);
}

TEST(Valencia, ShearAndShiftDistinguishCovariantAndContravariantMomenta) {
    auto const g = shearedMetric();
    Primitive const v{1, {0.3, -0.3, 0}, 1}; // v_i = (0,-1.2,0), W=5/4.
    auto const u = fromPrimitive(g, v, gasGamma);
    checkFields(u, {0, -75, 0, 10, 44.5});
    Point const gas(g, u, gasGamma);
    EXPECT_NEAR(gas.volume, 8, 2e-13);
    EXPECT_NEAR(gas.energy, 6.8125, 2e-13);
    EXPECT_NEAR(gas.momentum[1], -9.375, 2e-13);
    EXPECT_NEAR(gas.raised[0], 2.34375, 2e-13);
    EXPECT_NEAR(gas.primitive.rho, v.rho, 2e-13);
    EXPECT_NEAR(gas.primitive.pressure, v.pressure, 2e-13);
    for (int d = 0; d < 3; ++d) {
        EXPECT_NEAR(gas.primitive.velocity[d], v.velocity[d], 2e-13);
    }
    checkFields(gas.flux(g, u, 0), {6, -7.5, 0, 1, 6.25});
    checkFields(gas.flux(g, u, 1), {0, 13.5, 0, -1, -6.25});
}

TEST(Valencia, HllUsesShiftedCoordinateAcousticSpeeds) {
    auto const g = shearedMetric();
    auto const l = fromPrimitive(g, {1, {}, 1}, gasGamma);
    auto const r = fromPrimitive(g, {0.125, {}, 0.1}, gasGamma);
    Point const left(g, l, gasGamma), right(g, r, gasGamma);
    // Left sound speed sqrt(4/15) exceeds the right one. Apply lapse,
    // inverse metric and shift to both acoustic bounds before the HLL solve.
    double const c = 0.75 * std::sqrt(2.0 / 15.0);
    double const lo = -0.125 - c, hi = -0.125 + c;
    auto const f = hll(g, l, left, g, r, right, 0);
    checkFields(f, {(6 * hi - 0.6 * lo) / (hi - lo), 0, 0,
        (8 * hi + lo) / 2, (24 * hi + 2.4 * lo) / 2});
}

TEST(Valencia, VacuumStaysExactlyEmpty) {
    auto const g = shearedMetric();
    auto const u = fromPrimitive(g, {}, gasGamma);
    Point const vacuum(g, u, gasGamma);
    EXPECT_EQ(u, Conserved{});
    EXPECT_EQ(vacuum.flux(g, u, 0), Conserved{});
    EXPECT_EQ(hll(g, u, vacuum, g, u, vacuum, 0), Conserved{});
    auto const speeds = vacuum.eigenvalues(g, 0);
    EXPECT_NEAR(speeds.lower(), -0.125 - 0.75 / std::sqrt(2.), 2e-13);
    EXPECT_NEAR(speeds.upper(), -0.125 + 0.75 / std::sqrt(2.), 2e-13);
}

TEST(Valencia, RejectsSuperluminalAndInadmissibleData) {
    auto const g = shearedMetric();
    // Subluminal in a Euclidean norm but superluminal in this metric.
    EXPECT_THROW(fromPrimitive(g, {1, {0.6, 0, 0}, 1}, gasGamma), std::domain_error);
    EXPECT_THROW(fromPrimitive(g, {1, {}, -0.1}, gasGamma), std::domain_error);
    Conserved const bad{4, 0, 0, 1, 0.5};
    EXPECT_THROW(Point(g, bad, gasGamma), std::domain_error);
    EXPECT_THROW(Point(g, Conserved{}, 1.0), std::invalid_argument);
}

} // namespace
