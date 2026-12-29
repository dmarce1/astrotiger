#include <array>
#include <cmath>
#include <limits>
#include <stdexcept>

#include <gtest/gtest.h>

#include "fo_ccz4.hpp"
#include "valencia.hpp"
#include "valencia_coupled.hpp"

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

TEST(Valencia, ExtremeBoostRecoversVelocityAndCharacteristicSpeeds) {
    // W = 5/4, rho h = 368 q. Each component fits but E+p = 575 q does not.
    constexpr double q = 0x1p1015;
    auto const g = fo_ccz4::minkowski();
    Conserved const u{345 * q, 0., 0., 160 * q, 319 * q};
    Point const gas(g, u, 5. / 3);
    EXPECT_NEAR(gas.primitive.rho / q, 128., 2e-12);
    EXPECT_NEAR(gas.primitive.pressure / q, 96., 2e-12);
    EXPECT_NEAR(gas.primitive.velocity[0], 0.6, 2e-14);
    auto const transverse = gas.eigenvalues(g, 1);
    EXPECT_NEAR(transverse.lower(), -std::sqrt(32. / 97), 2e-14);
    EXPECT_NEAR(transverse.upper(), std::sqrt(32. / 97), 2e-14);
    auto const flux = gas.flux(g, u, 0);
    EXPECT_NEAR(flux[0] / q, 303., 2e-12);
    EXPECT_NEAR(flux[tau] / q, 249., 2e-12);
}

TEST(Valencia, ExtremeStiffGasRetainsSoundSpeedAtRest) {
    // gamma = 2, c_s^2 = 2p / (rho + 2p). Even 2p alone exceeds double.
    constexpr double q = 0x1p1015;
    auto const g = fo_ccz4::minkowski();
    Point const gas(g, {0., 0., 0., 64 * q, 320 * q}, 2.);
    EXPECT_EQ(gas.primitive.velocity, Vector{});
    EXPECT_NEAR(gas.primitive.pressure / q, 320., 2e-12);
    EXPECT_NEAR(gas.maxSpeed(g, 0), std::sqrt(10. / 11), 2e-14);
}

TEST(Valencia, ExtremePrimitiveProducesFiniteMomentum) {
    constexpr double q = 0x1p1015;
    auto const g = fo_ccz4::minkowski();
    auto u = fromPrimitive(g, {128 * q, {-0.6, 0., 0.}, 96 * q}, 5. / 3);
    for (double &field : u) {
        field /= q;
    }
    checkFields(u, {-345., 0., 0., 160., 319.});
}

TEST(Valencia, ExtremeTransverseFlowMatchesRescaledWeakMetricState) {
    // Reproduce the hot SVT source in a weak plus-polarized metric.
    constexpr double h = 1.e-4;
    auto g = fo_ccz4::minkowski();
    g[fo_ccz4::metric(1, 1)] = 1 + h;
    g[fo_ccz4::metric(2, 2)] = 1 - h;
    double const volume = std::sqrt(1 - h * h);
    double const energy = (1 - 1.e-9) * std::numeric_limits<double>::max();
    double const momentum = (1 - 1.e-9) * energy;
    double const density = 1.e-7 * energy;
    Conserved const u{0., volume * momentum * std::sqrt((1 + h) / 2),
        volume * momentum * std::sqrt((1 - h) / 2), volume * density, volume * (energy - density)};
    auto scaled = u;
    for (double &field : scaled) {
        field *= 0x1p-128;
    }
    Point const reference(g, scaled, 5. / 3), gas(g, u, 5. / 3);
    EXPECT_GT(gas.primitive.pressure, std::numeric_limits<double>::max() - gas.energy);
    EXPECT_DOUBLE_EQ(gas.primitive.rho * 0x1p-128, reference.primitive.rho);
    EXPECT_DOUBLE_EQ(gas.primitive.pressure * 0x1p-128, reference.primitive.pressure);
    auto const &v = gas.primitive.velocity;
    EXPECT_GT(v[1], 0.7);
    EXPECT_LT((1 + h) * v[1] * v[1] + (1 - h) * v[2] * v[2], 1.);
    for (int d = 0; d < 3; ++d) {
        EXPECT_DOUBLE_EQ(v[d], reference.primitive.velocity[d]);
        auto const waves = gas.eigenvalues(g, d);
        auto const expected = reference.eigenvalues(g, d);
        EXPECT_DOUBLE_EQ(waves.lower(), expected.lower());
        EXPECT_DOUBLE_EQ(waves.upper(), expected.upper());
    }
    // At this boost, rounding v changes W^2 by more than the original
    // energy's margin below overflow. Leave room for the inverse conversion.
    Primitive const half{0.5 * gas.primitive.rho, v, 0.5 * gas.primitive.pressure};
    auto const recovered = fromPrimitive(g, half, 5. / 3);
    auto const expected = fromPrimitive(g, reference.primitive, 5. / 3);
    for (int i = 0; i < 5; ++i) {
        EXPECT_DOUBLE_EQ(recovered[i] * 0x1p-127, expected[i]);
    }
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

TEST(Valencia, ExtremeFaceBoostedGas) {
    // rho=t/8, p=9t/16, v=3/5, W=5/4. Both the advective momentum
    // flux and the pressure term overflow before they cancel.
    constexpr double t = 0x1p1023;
    auto g = fo_ccz4::minkowski();
    g[fo_ccz4::logAlpha] = std::log(4.);
    g[fo_ccz4::beta] = 4.25;
    Conserved const u{(75. / 64) * t, 0, 0, (10. / 64) * t, (79. / 64) * t};
    Point const gas(g, u, 2.);
    auto f = gas.flux(g, u, 0);
    for (double &x : f) {
        x /= t;
    }
    checkFields(f, {21. / 256, 0, 0, -74. / 256, -239. / 256});
}

TEST(Valencia, ExtremeFaceHllAndFluctuations) {
    constexpr double t = 0x1p1023;
    auto const g = fo_ccz4::minkowski();
    Conserved const r{(75. / 64) * t, 0, 0, (10. / 64) * t, (79. / 64) * t};
    auto l = r;
    l[0] = -r[0];
    Point const left(g, l, 2.), right(g, r, 2.);
    double const s = (0.6 + std::sqrt(0.9)) / (1 + 0.6 * std::sqrt(0.9));
    auto f = hll(g, l, left, g, r, right, 0);
    for (double &x : f) {
        x /= t;
    }
    checkFields(f, {(81 - 75 * s) / 64, 0, 0, 0, 0});

    // Reverse the traces. The common momentum flux (81+75s)t/64
    // no longer fits, but the two strong-form corrections do.
    Parameters const p{.gamma = 2., .fixedMetric = true};
    auto const jump = Coupled::fluctuations({g, r}, {g, l}, 0, p);
    EXPECT_NEAR(jump.left.fluid[0] / t, 75 * s / 64, 2e-12);
    EXPECT_NEAR(jump.right.fluid[0] / t, -75 * s / 64, 2e-12);
    for (auto const &side : {jump.left.fluid, jump.right.fluid}) {
        EXPECT_NEAR(side[tau] / t, -69. / 64, 2e-12);
    }

    std::array<State, 2> const nodes{{{g, r}, {g, l}}};
    std::array<State, 2> rate{};
    std::array<std::array<Conserved, 1>, 2> flux{};
    Coupled::Limiter<1, 2>::subcells<Coupled>(nodes, rate, flux, p, 0.5,
        [](int) { return fo_ccz4::Gradient{}; });
    EXPECT_NEAR(rate[0].fluid[0] / t, -75 * s / 64, 2e-12);
    EXPECT_NEAR(rate[1].fluid[0] / t, 75 * s / 64, 2e-12);
}

TEST(Valencia, ExtremeFaceEqualTraces) {
    // alpha p exceeds double. The equal-state DG correction is exactly zero.
    auto g = fo_ccz4::minkowski();
    g[fo_ccz4::logAlpha] = std::log(4.);
    State const u{g, {0, 0, 0, 0x1p1020, 0x1p1023}};
    Parameters const p{.gamma = 2., .fixedMetric = true};
    auto const jump = Coupled::fluctuations(u, u, 0, p);
    EXPECT_EQ(jump.left.fluid, Conserved{});
    EXPECT_EQ(jump.right.fluid, Conserved{});
}

TEST(Valencia, ExtremeFaceFanWidthAndAsymmetry) {
    constexpr double t = 0x1p1023;
    Conserved const l{0.75}, r{0.25}, zero{};
    EXPECT_DOUBLE_EQ(hll(l, r, zero, zero, -t, t)[0], t / 4);
    // Expanding about the left flux with a weight rounded to one
    // would lose the finite contribution from the left-going jump.
    Conserved const f{t / 4};
    EXPECT_DOUBLE_EQ(hll(l, r, f, zero, -t, 1.)[0], 0.75);
    EXPECT_DOUBLE_EQ(hll(l, r, zero, f, -1., t)[0], 0.75);
}

TEST(Valencia, ExtremeFaceCoordinateSoundSpeed) {
    auto g = fo_ccz4::minkowski();
    g[fo_ccz4::metric(0, 0)] = 0x1p-900;
    g[fo_ccz4::metric(1, 1)] = g[fo_ccz4::metric(2, 2)] = 0x1p450;
    g[fo_ccz4::logPhi] = std::log(0x1p100);
    // gamma^xx overflows, while the coordinate speed is finite.
    double const c = std::exp(g[fo_ccz4::logPhi]) * 0x1p450;
    auto const u = fromPrimitive(g, {2, {}, 1}, 2.);
    Point const gas(g, u, 2.);
    auto const a = Coupled::bounds(g, gas, 0);
    EXPECT_NEAR(a.lower / c, -std::sqrt(0.5), 2e-12);
    EXPECT_NEAR(a.upper / c, std::sqrt(0.5), 2e-12);
    EXPECT_NEAR(Point(g, {}, 2.).maxSpeed(g, 0) / c, 1., 2e-12);
}

} // namespace
