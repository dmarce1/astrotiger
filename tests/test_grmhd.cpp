#include <cmath>
#include <cstddef>
#include <numbers>
#include <stdexcept>

#include <gtest/gtest.h>

#include "fo_ccz4.hpp"
#include "grmhd.hpp"
#include "grmhd_coupled.hpp"
#include "valencia.hpp"
#include "valencia_coupled.hpp"

namespace {

using namespace grmhd;
using std::numbers::pi;
constexpr double gasGamma = 4.0 / 3;

// dl² = 4[(dx+dy)² + dy² + dz²]. The volume factor is 8.
fo_ccz4::State shearedMetric() {
    auto g = fo_ccz4::minkowski();
    g[fo_ccz4::metric(0, 1)] = 1;
    g[fo_ccz4::metric(1, 1)] = 2;
    g[fo_ccz4::logPhi] = std::log(0.5);
    g[fo_ccz4::logAlpha] = std::log(0.75);
    g[fo_ccz4::beta + 1] = -0.125;
    return g;
}

TEST(Grmhd, BoostedFieldInShearedCoordinates) {
    auto const g = shearedMetric();
    // W = 5/4, B_i = (2,4,2), B.v = -0.6, B² = 3, b² = 2.28.
    Primitive const v{1, {0.3, -0.3, 0}, 1, {0, 0.5, 0.5}, 0.125};
    auto const u = fromPrimitive(g, v, gasGamma);
    Point const gas(g, u, gasGamma);
    auto const flux = gas.flux(g, u, 1);
    Conserved const expected{9.6, -84.6, 9.6, 10, 59.38, 0, 4, 4, 1};
    // ValenciaDivClean uses alpha*v^i - beta^i for transport but alpha*v^j
    // for the antisymmetric magnetic term. Phi couples through gamma^ij.
    Conserved const expectedFlux{-4.8, 11.46, -4.8, -1, -7.99, -1.0875, 0.6875, -0.4, 3.125};
    for (std::size_t f = 0; f < u.size(); ++f) {
        EXPECT_NEAR(u[f], expected[f], 2e-12) << f;
        EXPECT_NEAR(flux[f], expectedFlux[f], 2e-11) << f;
    }
    EXPECT_NEAR(gas.totalPressure, 2.14, 2e-12);
    EXPECT_NEAR(gas.energy, 8.6725, 2e-12);
    EXPECT_NEAR(gas.raised[0], 3.24375, 2e-12);
    fo_ccz4::State rate{};
    addMatter(rate, gas, {.frozenShift = false});
    // GammaHat uses the conformal inverse, giving S^x / phi².
    EXPECT_NEAR(rate[fo_ccz4::gammaHat], -16 * pi * 0.75 * 4 * 3.24375, 2e-10);
    EXPECT_DOUBLE_EQ(rate[fo_ccz4::driver], rate[fo_ccz4::gammaHat]);
    auto const residual = constraints(g, {}, gas);
    EXPECT_NEAR(residual.momentum[1], 8 * pi * 10.575, 2e-11);
}

TEST(Grmhd, MagnetizedPrimitiveRecoveryAcrossScales) {
    auto const g = shearedMetric();
    for (double const field : {0x1p-300, 1., 0x1p300}) {
        double const density = field * field;
        Primitive const v{density, {-0.45, 0.35, 0.2}, 0.25 * density,
            {2 * field, -field, 0.5 * field}, 0.1 * field};
        auto const u = fromPrimitive(g, v, gasGamma);
        Point const gas(g, u, gasGamma);
        EXPECT_NEAR(gas.primitive.rho / density, 1, 2e-11);
        EXPECT_NEAR(gas.primitive.pressure / density, 0.25, 2e-11);
        EXPECT_NEAR(gas.primitive.cleaning / field, 0.1, 2e-13);
        for (int i = 0; i < 3; ++i) {
            EXPECT_NEAR(gas.primitive.velocity[i], v.velocity[i], 2e-11);
            EXPECT_NEAR(gas.primitive.magnetic[i] / field, v.magnetic[i] / field, 2e-13);
        }
    }
}

TEST(Grmhd, MagneticTensionSourcesTraceFreeCurvatureAtRest) {
    auto const g = fo_ccz4::minkowski();
    auto const u = fromPrimitive(g, {1, {}, 1, {1, 2, 0}, 0}, gasGamma);
    Point const gas(g, u, gasGamma);
    // E=6.5, S_ij=3.5 delta_ij - B_i B_j, tr(S)=5.5.
    fo_ccz4::State rate{};
    addMatter(rate, gas, {});
    EXPECT_NEAR(rate[fo_ccz4::K], -56 * pi, 2e-11);
    EXPECT_NEAR(rate[fo_ccz4::theta], -52 * pi, 2e-11);
    EXPECT_NEAR(rate[fo_ccz4::at(0, 0)], -16 * pi / 3, 2e-11);
    EXPECT_NEAR(rate[fo_ccz4::at(0, 1)], 16 * pi, 2e-11);
    EXPECT_NEAR(rate[fo_ccz4::at(1, 1)], 56 * pi / 3, 2e-11);
    EXPECT_NEAR(rate[fo_ccz4::at(2, 2)], -40 * pi / 3, 2e-11);
    EXPECT_NEAR(constraints(g, {}, gas).hamiltonian, -104 * pi, 2e-11);
}

TEST(Grmhd, ZeroFieldRecoversValenciaFluxesAndBackreaction) {
    auto const g = shearedMetric();
    Primitive const v{0.7, {0.1, -0.15, 0.2}, 0.23, {}, 0};
    auto const u = fromPrimitive(g, v, gasGamma);
    auto const hydro = valencia::fromPrimitive(g, {v.rho, v.velocity, v.pressure}, gasGamma);
    Point const gas(g, u, gasGamma);
    valencia::Point const ref(g, hydro, gasGamma);
    for (int d = 0; d < 3; ++d) {
        auto const f = gas.flux(g, u, d);
        auto const expected = ref.flux(g, hydro, d);
        for (std::size_t i = 0; i < u.size(); ++i) {
            EXPECT_NEAR(u[i], i < magnetic ? hydro[i] : 0., 2e-12);
            EXPECT_NEAR(f[i], i < magnetic ? expected[i] : 0., 2e-12);
        }
    }
    fo_ccz4::State rate{}, expected{};
    addMatter(rate, gas, {});
    valencia::addMatter(expected, ref, {});
    for (std::size_t i = 0; i < rate.size(); ++i) {
        EXPECT_NEAR(rate[i], expected[i], 2e-11) << i;
    }
}

TEST(Grmhd, ExactVacuumAndInadmissibleStates) {
    auto const g = fo_ccz4::minkowski();
    auto const u = fromPrimitive(g, {}, gasGamma);
    Point const vacuum(g, u, gasGamma);
    EXPECT_EQ(u, Conserved{});
    EXPECT_EQ(vacuum.flux(g, u, 0), Conserved{});
    fo_ccz4::State rate{};
    addMatter(rate, vacuum, {});
    EXPECT_EQ(rate, fo_ccz4::State{});
    Conserved const insufficientEnergy{0, 0, 0, 1, 0.1, 1, 0, 0, 0};
    EXPECT_THROW(Point(g, insufficientEnergy, gasGamma), std::domain_error);
    EXPECT_THROW(fromPrimitive(g, {1, {1, 0, 0}, 1, {0, 1, 0}, 0}, gasGamma), std::domain_error);
}

} // namespace
