#include <cmath>
#include <limits>
#include <stdexcept>

#include <gtest/gtest.h>

#include "grmhd_coupled.hpp"
#include "valencia_atmosphere.hpp"

namespace {

using namespace valencia;

constexpr double gasGamma = 1.5;
constexpr Atmosphere floorGas{.density = 0.1, .pressure = 0.02};

// Nonunit conformal determinant, nonzero shift, and a sheared spatial metric.
// dl^2 = 4 ((dx+dy)^2 + dy^2 + 2 dz^2). The volume factor is 8 sqrt(2).
fo_ccz4::State geometry() {
    auto g = fo_ccz4::minkowski();
    g[fo_ccz4::metric(0, 1)] = 1;
    g[fo_ccz4::metric(1, 1)] = 2;
    g[fo_ccz4::metric(2, 2)] = 2;
    g[fo_ccz4::logPhi] = std::log(0.5);
    g[fo_ccz4::beta] = 0.2;
    return g;
}

TEST(ValenciaAtmosphere, DisabledPreservesVacuumAndInvalidSettingsAreRejected) {
    Atmosphere const off{};
    EXPECT_FALSE(off.enabled());
    EXPECT_NO_THROW(off.validate());
    EXPECT_NO_THROW(floorGas.validate());
    auto const g = geometry();
    Conserved u{};
    EXPECT_TRUE(admissible(g, u, gasGamma));
    EXPECT_TRUE(admissible(g, grmhd::Conserved{}, gasGamma));
    EXPECT_FALSE(applyAtmosphere(g, u, gasGamma, off));
    EXPECT_EQ(u, Conserved{});
    double const inf = std::numeric_limits<double>::infinity();
    for (auto const &bad : {Atmosphere{1, 0}, Atmosphere{0, 1}, Atmosphere{-1, -1},
             Atmosphere{1, 1, 0.9}, Atmosphere{1, inf}, Atmosphere{inf, 1},
             Atmosphere{1, 1, inf}, Atmosphere{1, 1, 1, -1}, Atmosphere{1, 1, 1, inf},
             Atmosphere{0, 0, 1, 1}}) {
        EXPECT_THROW(bad.validate(), std::invalid_argument);
    }
}

TEST(ValenciaAtmosphere, ModelSettingsAreValidatedBeforeEvolution) {
    Parameters gas;
    grmhd::Parameters mhd;
    gas.atmosphere = mhd.atmosphere = {0.01, 0.0001, 1.05, 10};
    EXPECT_THROW(gas.validate(), std::invalid_argument);
    EXPECT_NO_THROW(mhd.validate());
    gas.atmosphere = {};
    for (double jump : {0., -0.2, 1.1, std::numeric_limits<double>::quiet_NaN()}) {
        gas.shockThreshold = mhd.shockThreshold = jump;
        EXPECT_THROW(gas.validate(), std::invalid_argument);
        EXPECT_THROW(mhd.validate(), std::invalid_argument);
    }
}

TEST(ValenciaAtmosphere, LowDensityIsResetAtEulerianRest) {
    auto const g = geometry();
    // The boosted state has D well above the cutoff while rho lies just
    // above the nominal floor and below the reset threshold.
    auto const fast = fromPrimitive(g, {0.1005, {0.4, 0, 0}, 0.3}, gasGamma);
    for (auto u : {Conserved{}, Conserved{2, -1, 1, 0.7, -1}, fast}) {
        ASSERT_TRUE(applyAtmosphere(g, u, gasGamma, floorGas));
        EXPECT_NEAR(u[mass], 8 * std::sqrt(2.) * floorGas.density, 1e-14);
        EXPECT_NEAR(u[tau], 8 * std::sqrt(2.) * 2 * floorGas.pressure, 1e-14);
        Point const gas(g, u, gasGamma);
        EXPECT_EQ(gas.primitive.velocity, Vector{});
        EXPECT_FALSE(applyAtmosphere(g, u, gasGamma, floorGas));
    }
}

TEST(ValenciaAtmosphere, PressureOnlyCorrectionPreservesMassAndMotion) {
    auto const g = geometry();
    Vector const velocity{0.21, -0.15, 0.07};
    auto gas = fromPrimitive(g, {1, velocity, 0.004}, gasGamma);
    auto mhd = grmhd::fromPrimitive(g, {1, velocity, 0.004, {0.3, 0.05, -0.12}, -0.4}, gasGamma);
    auto const oldGas = gas;
    auto const oldMhd = mhd;
    ASSERT_TRUE(applyAtmosphere(g, gas, gasGamma, floorGas));
    ASSERT_TRUE(applyAtmosphere(g, mhd, gasGamma, floorGas));
    EXPECT_EQ(gas[mass], oldGas[mass]);
    EXPECT_EQ(mhd[mass], oldMhd[mass]);
    for (int i = grmhd::magnetic; i <= grmhd::cleaning; ++i) {
        EXPECT_EQ(mhd[i], oldMhd[i]);
    }
    auto const check = [&](auto const &v) {
        EXPECT_NEAR(v.rho, 1, 2e-13);
        EXPECT_NEAR(v.pressure, floorGas.pressure, 2e-13);
        for (int i = 0; i < 3; ++i) {
            EXPECT_NEAR(v.velocity[i], velocity[i], 2e-13);
        }
    };
    check(Point(g, gas, gasGamma).primitive);
    check(grmhd::Point(g, mhd, gasGamma).primitive);
}

TEST(ValenciaAtmosphere, FieldSupportedFloorUsesPhysicalMetricAndRetainsDensitizedFields) {
    auto const g = geometry();
    // B^i = (0,1/2,1/2) gives B^2 = 4. The ceiling forces rho >= 4/5.
    double const vol = 8 * std::sqrt(2.);
    Atmosphere const a{0.1, 0.02, 1.01, 5};
    auto const moving = grmhd::fromPrimitive(g,
        {0.7, {0.4, 0, 0}, 0.12, {0, 0.5, 0.5}, -0.13}, gasGamma);
    auto unchanged = moving;
    EXPECT_FALSE(applyAtmosphere(g, unchanged, gasGamma, floorGas));
    EXPECT_EQ(unchanged, moving);
    for (auto u : {grmhd::Conserved{0, 0, 0, 0, 0, 0, 0.5 * vol, 0.5 * vol, 0.765}, moving}) {
        auto const original = u;
        ASSERT_TRUE(applyAtmosphere(g, u, gasGamma, a));
        EXPECT_TRUE(admissible(g, u, gasGamma));
        for (int i = grmhd::magnetic; i <= grmhd::cleaning; ++i) {
            EXPECT_EQ(u[i], original[i]);
        }
        EXPECT_NEAR(u[mass], 0.8 * vol, 2e-13);
        EXPECT_NEAR(u[tau], 2.04 * vol, 2e-13);
        grmhd::Point const gas(g, u, gasGamma);
        EXPECT_EQ(gas.primitive.velocity, Vector{});
        EXPECT_NEAR(gas.primitive.pressure, a.pressure, 2e-13);
        EXPECT_FALSE(applyAtmosphere(g, u, gasGamma, a));
    }
}

TEST(ValenciaAtmosphere, MagneticEnergyCannotHideAPressureDeficit) {
    auto const g = fo_ccz4::minkowski();
    grmhd::Conserved u{};
    u[grmhd::magnetic] = 1;
    // Rounding 0.5 + p to nearest loses almost a third of this pressure.
    Atmosphere const a{1., 0x1.7p-53};
    ASSERT_TRUE(applyAtmosphere(g, u, 2., a));
    EXPECT_GE(grmhd::Point(g, u, 2.).primitive.pressure, a.pressure);
    EXPECT_EQ(u[grmhd::magnetic], 1.);
    EXPECT_FALSE(applyAtmosphere(g, u, 2., a));

    auto const original = u;
    EXPECT_THROW(applyAtmosphere(g, u, 2., Atmosphere{1., 0x1p-60}), std::domain_error);
    EXPECT_EQ(u, original);
}

TEST(ValenciaAtmosphere, CorruptInteriorOrGeometryCannotBeReplacedByAtmosphere) {
    auto g = geometry();
    Conserved bad{100, 0, 0, 5, 1};
    auto const original = bad;
    EXPECT_FALSE(admissible(g, bad, gasGamma));
    EXPECT_THROW(applyAtmosphere(g, bad, gasGamma, floorGas), std::domain_error);
    EXPECT_EQ(bad, original);
    grmhd::Conserved field{};
    field[grmhd::magnetic] = std::numeric_limits<double>::quiet_NaN();
    EXPECT_FALSE(admissible(g, field, gasGamma));
    EXPECT_THROW(applyAtmosphere(g, field, gasGamma, floorGas), std::domain_error);
    g[fo_ccz4::metric(0, 0)] = -1;
    Conserved empty{};
    EXPECT_FALSE(admissible(g, empty, gasGamma));
    EXPECT_THROW(applyAtmosphere(g, empty, gasGamma, floorGas), std::domain_error);
    EXPECT_EQ(empty, Conserved{});
}

} // namespace
