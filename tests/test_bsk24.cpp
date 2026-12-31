#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <type_traits>

#include <gtest/gtest.h>

#include "physical_constants.hpp"
#include "bsk24.hpp"
#include "grmhd_coupled.hpp"
#include "tov_run.hpp"

namespace {

constexpr valencia::Eos hybrid{1.75, true};

TEST(BSk24, PublishedThermodynamics) {
    // CompOSE #253 eos.nb and eos.thermo rows 1, 181, 315, 342 and 414.
    // Check pressure and total energy independently of the interpolation.
    // Convert MeV/fm^3 to G=c=M_sun=1 using the nominal solar length.
    constexpr long double length = PhysicalConstants::solarGravitationalRadius();
    constexpr long double c2 = PhysicalConstants::speedOfLightSquared();
    constexpr double unit = static_cast<double>(
        PhysicalConstants::massEnergyPerMevFm3() * PhysicalConstants::gravitationalConstant()
        * length * length / (c2 * c2));
    constexpr double baryon = 930.4083866676964; // MeV
    auto check = [](double n, double pOverN, double scaledEnergy) {
        double const rho = n * (baryon * unit);
        auto const gas = valencia::cold(rho);
        EXPECT_NEAR(gas.pressure / (unit * n), pOverN, 2e-12 * pOverN);
        // Integrated first-law energy differs slightly from the tabulation.
        EXPECT_NEAR((1 + gas.epsilon) * baryon, (1 + scaledEnergy) * 939.5651828, 0.25);
    };
    check(4.67962e-10, 0.019232331, -0.0097115135);
    check(0.000233338, 1.8826552, -0.0022100223);
    check(0.12475550, 8.2138651, 0.011442545);
    check(0.37577337, 114.64555, 0.060055663);
    check(1.0957734, 819.06233, 0.48437534);
}

TEST(BSk24, CausalFirstLawAndEnthalpyInverse) {
    EXPECT_EQ(valencia::cold(0).pressure, 0);
    EXPECT_EQ(valencia::densityFromLogH(0), 0);
    double const upper = valencia::maxDensity();
    EXPECT_THROW(valencia::cold(-1), std::domain_error);
    EXPECT_THROW(valencia::cold(std::nextafter(upper, 1.)), std::domain_error);
    EXPECT_THROW(valencia::cold(std::numeric_limits<double>::quiet_NaN()), std::domain_error);
    EXPECT_THROW(valencia::densityFromLogH(1.), std::domain_error);
    double previous = 0;
    for (int i = 0; i <= 2500; ++i) {
        double const rho = upper * std::exp(0.012 * (i - 2500));
        auto const c = valencia::cold(rho);
        double const h = c.epsilon + c.pressure / rho;
        EXPECT_GT(c.pressure, previous);
        previous = c.pressure;
        EXPECT_GT(c.derivative, 0);
        EXPECT_LE(c.derivative, 1 + h);
        EXPECT_NEAR(valencia::densityFromLogH(std::log1p(h)), rho, 2e-12 * rho);
    }
    for (double rho : {1e-14, 1e-10, 1e-6, 1e-4, 0.001, 0.0028}) {
        auto const c = valencia::cold(rho);
        double const step = 1e-5 * rho;
        auto const l = valencia::cold(rho - step), r = valencia::cold(rho + step);
        EXPECT_NEAR((r.epsilon - l.epsilon) * rho * rho / (2 * step * c.pressure), 1., 2e-8);
        EXPECT_NEAR((r.pressure - l.pressure) / (2 * step * c.derivative), 1., 2e-8);
    }
}

TEST(BSk24, ThermalEnergyAndCharacteristics) {
    auto const g = fo_ccz4::minkowski();
    double const rho = 0.001;
    auto const c = valencia::cold(rho);
    for (double gamma : {1.4, 1.75, 2.}) {
        valencia::Eos const eos{gamma, true};
        double const thermal = 0.03 * rho;
        double const p = c.pressure + (gamma - 1) * thermal;
        auto const u = valencia::fromPrimitive(g, {rho, {}, p}, eos);
        EXPECT_NEAR(u[valencia::tau], rho * c.epsilon + thermal, 1e-18);
        valencia::Point const gas(g, u, eos);
        double const cs = std::sqrt((rho * c.derivative + gamma * (p - c.pressure)) /
            (rho * (1 + c.epsilon) + thermal + p));
        auto const waves = gas.eigenvalues(g, 0);
        EXPECT_NEAR(waves.lower(), -cs, 2e-14);
        EXPECT_NEAR(waves.upper(), cs, 2e-14);
        EXPECT_NEAR(gas.flux(g, u, 0)[0], p, 1e-18);
    }
    EXPECT_THROW(valencia::fromPrimitive(g, {rho, {}, 0.9 * c.pressure}, hybrid), std::domain_error);
}

TEST(BSk24, MovingColdAndHotRecovery) {
    auto const g = tov::Profile(hybrid).sample({2., 1., 0.}).geometry;
    for (double rho : {1.e-10, 1.e-6, 0.0007, 0.0028, valencia::maxDensity()}) {
        for (double heat : {0., 0.06}) {
            double const p = valencia::cold(rho).pressure + heat * rho;
            valencia::Vector const v{0.31, -0.14, 0.29};
            auto const hd = valencia::fromPrimitive(g, {rho, v, p}, hybrid);
            auto check = [&](auto const &gas) {
                EXPECT_NEAR(gas.rho, rho, 2e-13 * rho);
                EXPECT_NEAR(gas.pressure, p, 2e-13 * rho);
                for (int i = 0; i < 3; ++i) {
                    EXPECT_NEAR(gas.velocity[i], v[i], 2e-13);
                }
            };
            check(valencia::Point(g, hd, hybrid).primitive);
            for (double field : {0., 0.2 * std::sqrt(rho)}) {
                grmhd::Primitive const initial{rho, v, p, {field, -field, field * 0.25}, 0.1};
                auto const u = grmhd::fromPrimitive(g, initial, hybrid);
                grmhd::Point const gas(g, u, hybrid);
                check(gas.primitive);
                if (field == 0) {
                    EXPECT_TRUE(std::equal(hd.begin(), hd.end(), u.begin()));
                }
                for (int i = 0; i < 3; ++i) {
                    EXPECT_NEAR(gas.primitive.magnetic[i], initial.magnetic[i], 1e-15);
                }
            }
        }
    }
}

TEST(BSk24, BoostedThermalRecovery) {
    auto const g = fo_ccz4::minkowski();
    double const rho = 0.001;
    // W=5 takes D well outside the cold table while rho stays inside it.
    double const speed = std::sqrt(0.96);
    for (double gamma : {1.4, 1.75, 2.}) {
        valencia::Eos const eos{gamma, true};
        double const p = valencia::cold(rho).pressure + (gamma - 1) * rho * 0.5;
        for (double field : {0., std::sqrt(rho)}) {
            grmhd::Primitive const v{rho, {speed, 0, 0}, p, {field, -field, 0}, 0};
            auto const u = grmhd::fromPrimitive(g, v, eos);
            ASSERT_GT(u[valencia::mass], valencia::maxDensity());
            auto const gas = grmhd::Point(g, u, eos).primitive;
            EXPECT_NEAR(gas.rho, rho, 1.e-12 * rho);
            EXPECT_NEAR(gas.pressure, p, 1.e-12 * rho);
            EXPECT_NEAR(gas.velocity[0], speed, 1.e-13);
            EXPECT_NEAR(gas.velocity[1], 0., 1.e-13);
        }
    }
}

TEST(BSk24, StaticEndpointInCurvedMetric) {
    auto g = fo_ccz4::minkowski();
    double const rho = valencia::maxDensity();
    double const p = valencia::cold(rho).pressure;
    for (int i = 1; i <= 20; ++i) {
        g[fo_ccz4::logPhi] = -0.01 * i;
        auto const hd = valencia::fromPrimitive(g, {rho, {}, p}, hybrid);
        auto const mhd = grmhd::fromPrimitive(g, {rho, {}, p, {0.01, 0, 0}, 0}, hybrid);
        EXPECT_NEAR(valencia::Point(g, hd, hybrid).primitive.rho, rho, 1.e-17);
        EXPECT_NEAR(grmhd::Point(g, mhd, hybrid).primitive.rho, rho, 1.e-17);
    }
}

TEST(BSk24, RejectStaticOverdensity) {
    auto const g = fo_ccz4::minkowski();
    double const rho = std::nextafter(valencia::maxDensity(), 1.);
    valencia::Conserved const hd{0, 0, 0, rho, rho};
    grmhd::Conserved const mhd{0, 0, 0, rho, rho, 0.001, 0, 0, 0};
    EXPECT_FALSE(valencia::admissible(g, hd, hybrid));
    EXPECT_FALSE(valencia::admissible(g, mhd, hybrid));
}

TEST(BSk24, ColdFloorPreservesMomentumMassAndField) {
    auto const g = fo_ccz4::minkowski();
    valencia::Atmosphere const a{1e-10, 1e-18};
    double const rho = 0.001, p = valencia::cold(rho).pressure;
    auto check = [&](auto u) {
        auto const original = u;
        u[valencia::tau] *= 0.99;
        EXPECT_FALSE(valencia::admissible(g, u, hybrid));
        EXPECT_TRUE(valencia::applyAtmosphere(g, u, hybrid, a));
        EXPECT_TRUE(valencia::admissible(g, u, hybrid));
        EXPECT_NEAR(u[valencia::tau], original[valencia::tau], 2e-17);
        u[valencia::tau] = original[valencia::tau];
        EXPECT_EQ(u, original);
    };
    check(valencia::fromPrimitive(g, {rho, {0.2, 0, 0}, p}, hybrid));
    check(grmhd::fromPrimitive(g, {rho, {0.2, 0, 0}, p, {0.002, 0.003, 0}, 0}, hybrid));
    valencia::Conserved vacuum{};
    ASSERT_TRUE(valencia::applyAtmosphere(g, vacuum, hybrid, a));
    valencia::Point const gas(g, vacuum, hybrid);
    EXPECT_EQ(gas.primitive.rho, a.density);
    EXPECT_NEAR(gas.primitive.pressure, valencia::cold(a.density).pressure, 1e-26);
}

template <class Model>
void checkLocality() {
    typename Model::Parameters p;
    p.gamma = hybrid.gamma;
    p.hybrid = true;
    p.atmosphere = {1e-10, 1e-18};
    auto const g = fo_ccz4::minkowski();
    auto state = [&](double rho) {
        double const pressure = valencia::cold(rho).pressure;
        if constexpr (std::is_same_v<Model, grmhd::Coupled>) {
            return typename Model::State{g,
                grmhd::fromPrimitive(g, {rho, {}, pressure, {0.001, 0, 0}, 0}, hybrid)};
        } else {
            return typename Model::State{g, valencia::fromPrimitive(g, {rho, {}, pressure}, hybrid)};
        }
    };
    using Element = std::array<typename Model::State, 3>;
    std::array<Element, 4> elements;
    std::array<Element, 6> scratch{};
    typename Model::template Limiter<1, 3> limiter;
    for (auto &element : elements) {
        element = {state(0.0003), state(0.001), state(0.0003)};
    }
    limiter.finish(elements, scratch, 4, p, true);
    for (int i = 0; i < 4; ++i) {
        EXPECT_FALSE(limiter.limited(i));
    }
    elements[1].back() = state(0.0009);
    limiter.finish(elements, scratch, 4, p, false);
    for (int i = 0; i < 4; ++i) {
        EXPECT_EQ(limiter.limited(i), i == 1 || i == 2);
    }
    // A negative prediction must not be silently floored.
    elements[0][0].fluid[0] = 0.0004;
    elements[0][2].fluid[valencia::mass] = -1e-10;
    EXPECT_FALSE(limiter.prepare(elements[0], p));
    std::reverse(elements[0].begin(), elements[0].end());
    EXPECT_FALSE(limiter.prepare(elements[0], p));
    for (auto &node : elements[0]) {
        node.fluid[valencia::mass] = -0.001;
    }
    EXPECT_THROW(limiter.finish(elements, scratch, 4, p, false), std::domain_error);
}

TEST(BSk24, OnlyDiscontinuousFacesTriggerShockCapture) {
    checkLocality<valencia::Coupled>();
    checkLocality<grmhd::Coupled>();
}

TEST(Tov, BSk24Structure) {
    tov::Profile const star(hybrid);
    EXPECT_NEAR(star.mass(), 1.4, 1e-5);
    // A separate dense configuration lies near the published maximum.
    tov::Profile const dense(hybrid, 0.0026);
    EXPECT_NEAR(dense.mass(), 2.28, 0.005);
    EXPECT_NEAR((1.e-5 * PhysicalConstants::solarGravitationalRadius<double>()) * dense.arealRadius(), 11.08, 0.05);
    // CompOSE #253 eos.mr bracketing the 1.4 solar mass model.
    EXPECT_NEAR((1.e-5 * PhysicalConstants::solarGravitationalRadius<double>()) * star.arealRadius(), 12.59, 0.06);
    EXPECT_NEAR(star.sample({}).rho, valencia::bsk24CentralDensity, 1e-17);
    EXPECT_EQ(star.sample({star.radius(), 0, 0}).rho, 0);
    EXPECT_THROW(tov::Profile(hybrid, 0.), std::invalid_argument);
    EXPECT_THROW(tov::Profile(hybrid, 0.003), std::invalid_argument);
    double const surface = std::sqrt(1 - 2 * star.mass() / star.arealRadius());
    for (int i = 1; i < 100; ++i) {
        double const r = star.radius() * i / 100;
        auto const s = star.sample({r, 0, 0});
        auto const c = valencia::cold(s.rho);
        ASSERT_GT(s.rho, 0.);
        EXPECT_EQ(s.pressure, c.pressure);
        double const h = 1 + c.epsilon + c.pressure / s.rho;
        EXPECT_NEAR(h * std::exp(s.geometry[fo_ccz4::logAlpha]), surface, 5e-14);
    }
}

TEST(Tov, BSk24MassRadiusSequence) {
    // Compare radii at fixed masses with four independent CompOSE eos.mr
    // rows on the stable branch. The source rounds radii to 0.001 km.
    auto check = [](double mass, double radiusKm) {
        double lo = 0.0005, hi = 0.0022;
        for (int i = 0; i < 22; ++i) {
            double const rho = 0.5 * (lo + hi);
            tov::Profile const trial(hybrid, rho);
            if (trial.mass() < mass) {
                lo = rho;
            } else {
                hi = rho;
            }
        }
        tov::Profile const star(hybrid, 0.5 * (lo + hi));
        EXPECT_NEAR(star.mass(), mass, 1e-6);
        EXPECT_NEAR((1.e-5 * PhysicalConstants::solarGravitationalRadius<double>()) * star.arealRadius(), radiusKm, 0.05) << mass;
    };
    check(0.80915, 12.389);
    check(1.00664, 12.476);
    check(1.99754, 12.305);
    check(2.20120, 11.819);
}

TEST(Tov, BSk24HydrostaticBalance) {
    tov::Profile const star(hybrid);
    // In isotropic coordinates the cold Euler equation at rest reads
    // dP/dr = -(e+P) d(log alpha)/dr. Probe both the core and crust.
    for (double f : {0.1, 0.4, 0.7, 0.9, 0.97}) {
        double const r = f * star.radius();
        double const dx = 1.e-5;
        auto const s = star.sample({r, 0, 0});
        double const e = s.rho * (1 + valencia::cold(s.rho).epsilon);
        double const force = -(e + s.pressure) * s.geometry[fo_ccz4::A];
        double const dp = star.sample({r + dx, 0, 0}).pressure -
            star.sample({r - dx, 0, 0}).pressure;
        EXPECT_NEAR(dp / (2 * dx * force), 1., 2.e-4) << f;
    }
}

template <int N, class Model>
void stationaryStar(valencia::Eos eos) {
    typename Model::Parameters p;
    p.gamma = eos.gamma;
    p.hybrid = eos.hybrid;
    p.atmosphere = {1e-10, 1e-18};
    tov::Profile const star(eos);
    fo_ccz4::Dg<3, N, Model> grid(4, p, {.length = 32, .periodic = false});
    auto reference = [&](std::array<double, 3> x) {
        for (auto &v : x) {
            v -= 16;
        }
        auto const s = star.sample(x);
        if constexpr (std::is_same_v<Model, grmhd::Coupled>) {
            return grmhd::State{s.geometry, grmhd::fromPrimitive(s.geometry,
                {s.rho, {}, s.pressure, {}, 0}, eos)};
        } else {
            return valencia::State{s.geometry, valencia::fromPrimitive(s.geometry,
                {s.rho, {}, s.pressure}, eos)};
        }
    };
    grid.initialize(reference);
    auto const start = grid.statistics();
    for (int step = 0; step < 2; ++step) {
        grid.stepBalanced(grid.stableStep(0.25), reference);
    }
    // A cold star exercises smooth DG. The gamma-law sensor also flags
    // steep profiles and checks equilibrium cancellation on HLL subcells.
    if (!eos.hybrid) {
        EXPECT_GT(grid.statistics().limitedCells, 0u);
    }
    EXPECT_EQ(grid.statistics().predictorFallbacks, 0u);
    EXPECT_EQ(grid.statistics().rescaledCells, 0u);
    EXPECT_EQ(grid.statistics().massChange, start.massChange);
    double geometry = 0, fluid = 0;
    grid.forEachNode([&](auto const &x, auto const &u, double) {
        auto eq = reference(x);
        Model::projectEquilibrium(eq, p);
        for (std::size_t f = 0; f < u.geometry.size(); ++f) {
            geometry = std::max(geometry, std::abs(u.geometry[f] - eq.geometry[f]));
        }
        for (std::size_t f = 0; f < u.fluid.size(); ++f) {
            fluid = std::max(fluid, std::abs(u.fluid[f] - eq.fluid[f]));
        }
    });
    EXPECT_LT(geometry, 2e-15);
    EXPECT_LT(fluid, 2e-18);
}

TEST(Tov, BalancesAtmosphereAndSpacetimeWithoutMagneticSeed) {
    stationaryStar<2, valencia::Coupled>(tov::gamma);
    stationaryStar<2, grmhd::Coupled>(tov::gamma);
    stationaryStar<3, valencia::Coupled>(hybrid);
    stationaryStar<3, grmhd::Coupled>(hybrid);
    stationaryStar<4, valencia::Coupled>(hybrid);
    stationaryStar<4, grmhd::Coupled>(hybrid);
}

TEST(Tov, BSk24Evolution) {
    auto const hd = tov::evolve(false, 8, 3, 32, 0.125, 0.25, hybrid);
    EXPECT_NEAR(hd.final.centralDensity / hd.initial.centralDensity, 1., 1e-13);
    EXPECT_LT(hd.final.maxSpeed, 1e-13);
    EXPECT_LT(hd.final.maxAbsK, 1e-14);
    auto const mhd = tov::evolve(true, 8, 3, 32, 0.125, 0.25, hybrid);
    auto const fine = tov::evolve(true, 12, 3, 32, 0.001, 0.25, hybrid);
    EXPECT_NEAR(mhd.initial.maxField, 1.e-4, 1.e-18);
    EXPECT_NEAR(fine.initial.maxField, mhd.initial.maxField, 1.e-18);
    EXPECT_LT(fine.initial.divBL2, mhd.initial.divBL2);
    // The poloidal field is a perturbation. Balancing the entire initial
    // state would erase this physical response.
    EXPECT_GT(mhd.final.maxAbsK, 1e-12);
    EXPECT_GT(mhd.final.maxSpeed, 0.);
    EXPECT_GT(mhd.final.magneticEnergy, 0.);
    EXPECT_NE(mhd.initial.magneticEnergy, mhd.final.magneticEnergy);
    EXPECT_NEAR(mhd.final.centralDensity / mhd.initial.centralDensity, 1., 0.01);
    EXPECT_NEAR(mhd.final.baryonMass - mhd.initial.baryonMass, mhd.stats.massChange, 1e-8);
}

TEST(Tov, BSk24UnbalancedLimiterControl) {
    for (bool magnetized : {false, true}) {
        SCOPED_TRACE(magnetized);
        auto const result = tov::evolve(magnetized, 8, 3, 32, 0.125, 0.25, hybrid,
            tov::Balance::standard);
        auto const &a = result.initial, &b = result.final;
        EXPECT_GT(result.steps, 0u);
        EXPECT_EQ(result.time, 0.125);
        // This coarse mesh puts the surface inside an element. Require
        // both recovery paths and a region that stays high order.
        EXPECT_GT(result.stats.predictorRescales, 0u);
        EXPECT_GT(result.stats.predictorFallbacks, 0u);
        EXPECT_LE(result.stats.predictorFallbacks, result.stats.limitedCells);
        EXPECT_LT(result.stats.limitedCells, 8 * 8 * 8 * result.steps);
        EXPECT_NEAR(a.centralDensity, valencia::bsk24CentralDensity, 1e-15);
        EXPECT_NEAR(b.centralDensity / a.centralDensity, 1., 0.05);
        EXPECT_NEAR(b.baryonMass - a.baryonMass, result.stats.massChange, 1e-7);
        EXPECT_LT(b.hamiltonianL2, 0.002);
        EXPECT_LT(b.momentumL2, 0.002);
        EXPECT_EQ(b.maxField > 0, magnetized);
        EXPECT_EQ(b.magneticEnergy > 0, magnetized);
        if (magnetized) {
            EXPECT_NEAR(a.maxField, 1.e-4, 1.e-18);
            EXPECT_LT((32. / 8) * a.divBL2, 0.03 * a.maxField);
        } else {
            EXPECT_EQ(a.divBL2, 0.);
        }
    }
}

} // namespace
