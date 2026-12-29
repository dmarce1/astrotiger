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

// At this scale the largest double is just below 1024 q. Use exact
// conserved data independently of the forward map when testing recovery.
constexpr double q = 0x1p1014, fieldUnit = 0x1p507;

TEST(Grmhd, ExtremeRecoveryNormalizesBothMomentumFactors) {
    // Gamma=2, W=5/3, Q=1000 q. B is parallel to v. S^2/tau exceeds
    // double, while S^2/tau^2 and all recovered fields are in range.
    auto const g = fo_ccz4::minkowski();
    Conserved const u{800 * q, 0., 0., 300 * q, 618 * q, 4 * fieldUnit, 0., 0., 0.};
    Point const gas(g, u, 2.);
    EXPECT_NEAR(gas.primitive.velocity[0], 0.8, 2e-13);
    EXPECT_NEAR(gas.primitive.rho / q, 180., 2e-10);
    EXPECT_NEAR(gas.primitive.pressure / q, 90., 2e-10);
    EXPECT_NEAR(gas.totalPressure / q, 98., 2e-10);
}

TEST(Grmhd, ExtremeBoostAndFieldProduceFiniteConservedComponents) {
    auto const g = fo_ccz4::minkowski();
    auto check = [&](double gamma, double rho, double vx, double p, double bx, double by,
                     double sx, double d, double excess) {
        Primitive const v{rho * q, {vx, 0., 0.}, p * q, {bx * fieldUnit, by * fieldUnit, 0.}, 0.125};
        auto const u = fromPrimitive(g, v, gamma);
        EXPECT_NEAR(u[0] / q, sx, 2e-10);
        EXPECT_EQ(u[1], 0.);
        EXPECT_EQ(u[2], 0.);
        EXPECT_NEAR(u[mass] / q, d, 2e-10);
        EXPECT_NEAR(u[tau] / q, excess, 2e-10);
        EXPECT_EQ(u[magnetic], v.magnetic[0]);
        EXPECT_EQ(u[magnetic + 1], v.magnetic[1]);
        EXPECT_EQ(u[cleaning], v.cleaning);
        Point const gas(g, u, gamma);
        EXPECT_NEAR(gas.primitive.rho / q, rho, 2e-10);
        EXPECT_NEAR(gas.primitive.pressure / q, p, 2e-10);
        EXPECT_NEAR(gas.primitive.velocity[0], vx, 2e-13);
    };
    // Isolate Q, D (W v)^2, B^2 + |v x B|^2, and B^2 respectively.
    check(5. / 3, 256., 0.6, 192., 4., 0., 690., 320., 646.);
    check(2., 75., 12. / 13, 12.5, 4., 0., 624., 195., 476.5);
    check(2., 64., 0.6, 32., 0., 30., 660., 80., 700.);
    check(2., 64., 0., 96., 40., 0., 0., 64., 896.);
    // B^2/2 itself is unrepresentable here.
    Primitive const invalid{1., {}, 1., {60 * fieldUnit, 0., 0.}, 0.};
    EXPECT_THROW(fromPrimitive(g, invalid, 2.), std::domain_error);
}

TEST(Grmhd, ExtremeParallelFieldCancelsInEnergyFlux) {
    // The magnetic field adds 800 q to both E and total pressure. With
    // v parallel to B the Poynting flux is zero and the stress is -800 q.
    auto const g = fo_ccz4::minkowski();
    Conserved const u{120 * q, 0., 0., 80 * q, 888 * q, 40 * fieldUnit, 0., 0., 0.};
    Point const gas(g, u, 2.);
    EXPECT_NEAR(gas.primitive.velocity[0], 0.6, 2e-13);
    auto const f = gas.flux(g, u, 0);
    EXPECT_NEAR(f[0] / q, -696., 2e-10);
    EXPECT_NEAR(f[tau] / q, 72., 2e-10);
    EXPECT_NEAR(gas.flux(g, u, 1)[1] / q, 832., 2e-10);
}

TEST(Grmhd, ExtremeHybridThermalEnergyAtRest) {
    auto const g = fo_ccz4::minkowski();
    for (double gamma : {1.75, 2.}) {
        valencia::Eos const eos{gamma, true};
        // The cold table is evaluated at the physical density. The
        // thermal enthalpy exceeds double and multiplies zero at rest.
        double const p = (gamma - 1) * (720 * q);
        auto const u = valencia::fromPrimitive(g, {0.001, {}, p}, eos);
        EXPECT_EQ(u[0], 0.);
        EXPECT_EQ(u[tau], 720 * q);
        valencia::Point const gas(g, u, eos);
        EXPECT_DOUBLE_EQ(gas.primitive.pressure, p);
        EXPECT_NEAR(gas.maxSpeed(g, 0), std::sqrt(gamma - 1), 2e-13);
    }
}

TEST(Grmhd, ExtremeHybridBoostWithAndWithoutMagneticField) {
    auto const g = fo_ccz4::minkowski();
    // Cold terms are below one ulp at this thermal scale. Both indices
    // give rho h = 1260 q and Q = 1344 q at v_x=1/4. B_y adds 16 q to
    // the momentum and 34 q to the energy, but leaves D unchanged.
    double const d = 0.004 / std::sqrt(15.);
    for (double gamma : {1.75, 2.}) {
        valencia::Eos const eos{gamma, true};
        double const p = gamma == 2. ? 630. : 540.;
        for (bool withField : {false, true}) {
            double const by = withField ? 8 * fieldUnit : 0.;
            double const sx = withField ? 352. : 336.;
            double const excess = 1344. - p + (withField ? 34. : 0.);
            Conserved const u{sx * q, 0., 0., d, excess * q, 0., by, 0., 0.};
            double corrected;
            Point const gas(g, u, eos, &corrected);
            EXPECT_EQ(corrected, u[tau]);
            EXPECT_NEAR(gas.primitive.rho, 0.001, 2e-16);
            EXPECT_NEAR(gas.primitive.velocity[0], 0.25, 2e-13);
            EXPECT_NEAR(gas.primitive.pressure / q, p, 2e-10);
            EXPECT_NEAR(gas.totalPressure / q, p + (withField ? 30. : 0.), 2e-10);
            auto const out = fromPrimitive(g, gas.primitive, eos);
            EXPECT_NEAR(out[0] / q, sx, 2e-10);
            EXPECT_NEAR(out[tau] / q, excess, 2e-10);
            EXPECT_NEAR(out[mass], d, 2e-16);
            EXPECT_EQ(out[magnetic + 1], by);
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

TEST(Grmhd, ExtremeFacePressureAndTension) {
    constexpr double t = 0x1p1023;
    auto g = fo_ccz4::minkowski();
    g[fo_ccz4::logAlpha] = std::log(2.);
    // At rest with B^2 = 2t, the pressure and tension fluxes are
    // 2.5t and -4t. Their sum is representable.
    auto const u = fromPrimitive(g, {t / 8, {}, t / 4, {0x1p512, 0, 0}, 0}, 2.);
    auto const f = Point(g, u, 2.).flux(g, u, 0);
    EXPECT_NEAR(f[0] / t, -1.5, 2e-12);
    EXPECT_DOUBLE_EQ(f[cleaning], 0x1p513);
    EXPECT_EQ(f[tau], 0.);
}

TEST(Grmhd, ExtremeFaceCleaningJump) {
    constexpr double t = 0x1p1023;
    auto g = fo_ccz4::minkowski();
    g[fo_ccz4::metric(0, 0)] = 4.;
    g[fo_ccz4::metric(1, 1)] = 0.25;
    g[fo_ccz4::logAlpha] = std::log(2.);
    auto const l = fromPrimitive(g, {1, {}, 0.25, {}, t}, 2.);
    auto r = l;
    r[cleaning] = -t;
    auto const f = Point(g, l, 2.).flux(g, l, 0);
    EXPECT_DOUBLE_EQ(f[magnetic], t / 2);
    Parameters const p{.gamma = 2., .fixedMetric = true};
    auto const jump = Coupled::fluctuations({g, l}, {g, r}, 0, p);
    EXPECT_DOUBLE_EQ(jump.left.fluid[magnetic], -t / 2);
    EXPECT_DOUBLE_EQ(jump.right.fluid[magnetic], -t / 2);
    EXPECT_DOUBLE_EQ(jump.left.fluid[cleaning], t);
    EXPECT_DOUBLE_EQ(jump.right.fluid[cleaning], -t);
    EXPECT_THROW(Coupled::fluctuations({g, l}, {g, r}, 3, p), std::invalid_argument);
}

TEST(Grmhd, ExtremeFaceLightCone) {
    auto g = fo_ccz4::minkowski();
    g[fo_ccz4::metric(0, 0)] = 0x1p-900;
    g[fo_ccz4::metric(1, 1)] = g[fo_ccz4::metric(2, 2)] = 0x1p450;
    g[fo_ccz4::logPhi] = std::log(0x1p100);
    double const c = std::exp(g[fo_ccz4::logPhi]) * 0x1p450;
    auto const a = Coupled::bounds(g, Point(g, {}, 2.), 0);
    EXPECT_NEAR(a.lower / c, -1., 2e-12);
    EXPECT_NEAR(a.upper / c, 1., 2e-12);
}

TEST(Grmhd, ExtremeFaceCorrectionsBeforeNarrowing) {
    constexpr double t = 0x1p1023;
    auto const g = fo_ccz4::minkowski();
    // Zero magnetic field, but the cleaning modes set the HLL bounds.
    Conserved const l{(75. / 64) * t, 0, 0, (10. / 64) * t, (79. / 64) * t};
    auto r = l;
    r[0] = -l[0];
    Parameters const p{.gamma = 2., .fixedMetric = true};
    auto const jump = Coupled::fluctuations({g, l}, {g, r}, 0, p);
    EXPECT_NEAR(jump.left.fluid[0] / t, 75. / 64, 2e-12);
    EXPECT_NEAR(jump.right.fluid[0] / t, -75. / 64, 2e-12);
    EXPECT_NEAR(jump.left.fluid[tau] / t, -69. / 64, 2e-12);
    EXPECT_NEAR(jump.right.fluid[tau] / t, -69. / 64, 2e-12);
}

} // namespace
