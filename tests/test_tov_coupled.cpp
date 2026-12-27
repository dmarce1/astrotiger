#include <cmath>
#include <initializer_list>
#include <stdexcept>
#include <string>

#include <gtest/gtest.h>

#include "options.hpp"
#include "problems.hpp"
#include "tov.hpp"
#include "tov_run.hpp"

namespace {

constexpr double duration = 0.04;

TEST(Tov, RejectMagneticAtmosphereThatReplacesTheCore) {
    auto const saved = globalOptions;
    globalOptions.grid.boxLength = 20;
    auto &h = globalOptions.hydro;
    h.gamma = tov::gamma;
    h.atmosphereDensity = 1.e-10;
    h.atmospherePressure = 1.e-18;
    h.maxMagnetization = 1.e-8;
    std::string const restart;
    problems::Run const run{"grmhd_tov", duration, 8, 3, false, 0, restart, 0};
    EXPECT_THROW(problems::runTov(run), std::invalid_argument);
    globalOptions = saved;
}

void checkEvolution(tov::Result const &run) {
    auto const &start = run.initial;
    auto const &end = run.final;
    ASSERT_GT(run.steps, 0u);
    EXPECT_NEAR(run.time, duration, 1e-14);
    // The origin is a shared Lobatto endpoint on an even Cartesian mesh.
    EXPECT_NEAR(start.centralDensity, 1.28e-3, 1e-9);
    EXPECT_GT(start.centralLapse, 0.4);
    EXPECT_LT(start.centralLapse, 0.95);
    EXPECT_NEAR(start.baryonMass, 1.506, 0.01);
    EXPECT_NEAR(start.momentumL2, 0., 1e-14);
    EXPECT_LT(start.hamiltonianL2, 7e-4);
    EXPECT_LT(end.hamiltonianL2, 8e-4);
    EXPECT_LT(end.momentumL2, 1e-3);
    EXPECT_NEAR(end.centralDensity / start.centralDensity, 1., 0.05);
    EXPECT_NEAR(end.centralLapse / start.centralLapse, 1., 0.02);
    for (auto const *state : {&start, &end}) {
        EXPECT_TRUE(std::isfinite(state->hamiltonianL2));
        EXPECT_TRUE(std::isfinite(state->momentumL2));
        EXPECT_TRUE(std::isfinite(state->maxSpeed));
        EXPECT_TRUE(std::isfinite(state->maxAbsK));
    }
    // At this resolution the hydrostatic balance is approximate. A nonzero
    // K after the update distinguishes dynamical geometry from a frozen star.
    EXPECT_NEAR(start.maxAbsK, 0., 1e-14);
    EXPECT_GT(end.maxAbsK, 1e-12);
    EXPECT_LT(end.maxAbsK, 0.1);
    // The surface is far from the outer faces. Allow for the dilute exterior
    // and account separately for mass introduced or removed by floor resets.
    EXPECT_NEAR(end.baryonMass - run.stats.massChange, start.baryonMass, 1e-9);
}

TEST(TovCoupled, DynamicalHydrodynamicStar) {
    auto const run = tov::evolve(false, 8, 3, 32., duration, 0.25);
    checkEvolution(run);
    EXPECT_EQ(run.initial.magneticEnergy, 0.);
    EXPECT_EQ(run.final.magneticEnergy, 0.);
    EXPECT_EQ(run.final.maxField, 0.);
}

TEST(TovCoupled, DiscreteCurlSeedsWeakPoloidalField) {
    auto const run = tov::evolve(true, 8, 3, 32., duration, 0.25);
    checkEvolution(run);
    auto const &start = run.initial;
    auto const &end = run.final;
    EXPECT_NEAR(start.maxField, 1e-4, 1e-5);
    ASSERT_GT(start.magneticEnergy, 0.);
    EXPECT_LT(start.magneticEnergy, 0.01 * start.baryonMass);
    EXPECT_LT(start.divBL2, 1e-10 * start.maxField);
    EXPECT_GT(end.magneticEnergy, 0.5 * start.magneticEnergy);
    EXPECT_LT(end.magneticEnergy, 1.5 * start.magneticEnergy);
    EXPECT_GT(end.maxField, 0.5 * start.maxField);
    EXPECT_LT(end.maxField, 1.5 * start.maxField);
    EXPECT_LT(end.divBL2, 1e-7);
}

TEST(TovCoupled, RejectsInvalidGridAndTimestepSettings) {
    EXPECT_THROW(tov::evolve(false, 0, 3, 32., duration), std::invalid_argument);
    EXPECT_THROW(tov::evolve(true, 8, 5, 32., duration), std::invalid_argument);
    EXPECT_THROW(tov::evolve(false, 8, 3, 0., duration), std::invalid_argument);
    EXPECT_THROW(tov::evolve(true, 8, 3, 32., duration, 0.), std::invalid_argument);
}

} // namespace
