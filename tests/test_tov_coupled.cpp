#include <chrono>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <initializer_list>
#include <iterator>
#include <stdexcept>
#include <string>

#include <gtest/gtest.h>

#include "kerr_schild.hpp"
#include "options.hpp"
#include "problems.hpp"
#include "schwarzschild_puncture.hpp"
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

namespace fs = std::filesystem;

class SpacetimeHistory : public testing::Test {
    fs::path const original_ = fs::current_path();
    fs::path const work_ = fs::temp_directory_path() /
        ("octoII_history_" + std::to_string(std::chrono::steady_clock::now().time_since_epoch().count()));
    Options const saved_ = globalOptions;
    bool owned_ = false;

protected:
    void SetUp() override {
        owned_ = fs::create_directory(work_);
        ASSERT_TRUE(owned_);
        fs::current_path(work_);
        globalOptions.hydro.gamma = tov::gamma;
        globalOptions.hydro.atmosphereDensity = 1.e-10;
        globalOptions.hydro.atmospherePressure = 1.e-18;
    }

    void TearDown() override {
        globalOptions = saved_;
        fs::current_path(original_);
        if (owned_) {
            fs::remove_all(work_);
        }
    }

    static std::string contents(std::string const &path) {
        std::ifstream in(path, std::ios::binary);
        return {std::istreambuf_iterator<char>(in), std::istreambuf_iterator<char>()};
    }
};

TEST_F(SpacetimeHistory, FailedRunsPreserveCompletedOutput) {
    std::string const restart;
    auto check = [&](std::string const &name, int width, int order, double box, auto run) {
        globalOptions.grid.boxLength = box;
        std::string const file = name + ".csv";
        std::string const saved = "step,t\n1,0.04\n";
        std::ofstream(file) << saved;
        problems::Run const request{name, 0.01, width, order, true, 1, restart, 0};
        EXPECT_THROW(run(request), std::invalid_argument);
        EXPECT_EQ(contents(file), saved);
        EXPECT_FALSE(fs::exists(file + ".tmp"));
    };
    check("kerr", 4, 1, 4, problems::runKerrSchild);
    check("grmhd_tov", 8, 3, 8, problems::runTov);
    check("schwarzschild_puncture", 6, 4, 12, problems::runSchwarzschildPuncture);
}

TEST_F(SpacetimeHistory, ExclusiveCreationAndSuccessfulPublication) {
    std::string const restart;
    globalOptions.grid.boxLength = 12;
    problems::Run const request{"schwarzschild_puncture", 0.01, 4, 4, true, 1, restart, 0};
    std::string const file = "schwarzschild_puncture.csv";
    std::ofstream(file) << "previous";
    std::ofstream(file + ".tmp") << "in progress";
    EXPECT_THROW(problems::runSchwarzschildPuncture(request), std::ios_base::failure);
    EXPECT_EQ(contents(file), "previous");
    EXPECT_EQ(contents(file + ".tmp"), "in progress");
    ASSERT_TRUE(fs::remove(file + ".tmp"));
    ASSERT_NO_THROW(problems::runSchwarzschildPuncture(request));
    auto const data = contents(file);
    EXPECT_TRUE(data.starts_with("step,t,min_lapse,"));
    EXPECT_NE(data.find("\n0,0,"), std::string::npos);
    EXPECT_NE(data.find("\n2,0.01,"), std::string::npos);
    EXPECT_FALSE(fs::exists(file + ".tmp"));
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
    // Both the standard hydro control and the magnetic perturbation
    // should drive a change in the dynamical geometry.
    EXPECT_NEAR(start.maxAbsK, 0., 1e-14);
    EXPECT_GT(end.maxAbsK, 1e-12);
    EXPECT_LT(end.maxAbsK, 0.1);
    // The surface is far from the outer faces. Allow for the dilute exterior
    // and account separately for mass introduced or removed by floor resets.
    EXPECT_NEAR(end.baryonMass - run.stats.massChange, start.baryonMass, 1e-9);
}

TEST(TovCoupled, UnbalancedHydrodynamicControl) {
    auto const run = tov::evolve(false, 8, 3, 32., duration, 0.25, tov::gamma,
        tov::Balance::standard);
    checkEvolution(run);
    EXPECT_EQ(run.initial.magneticEnergy, 0.);
    EXPECT_EQ(run.final.magneticEnergy, 0.);
    EXPECT_EQ(run.final.maxField, 0.);
}

TEST(TovCoupled, AnalyticCurlSeedsWeakPoloidalField) {
    auto const run = tov::evolve(true, 8, 3, 32., duration, 0.25);
    checkEvolution(run);
    auto const &start = run.initial;
    auto const &end = run.final;
    EXPECT_NEAR(start.maxField, 1e-4, 1e-18);
    ASSERT_GT(start.magneticEnergy, 0.);
    EXPECT_LT(start.magneticEnergy, 0.01 * start.baryonMass);
    // DG differentiation of the sampled continuum field has truncation error.
    constexpr double dx = 32. / 8;
    EXPECT_LT(dx * start.divBL2, 0.03 * start.maxField);
    auto const fine = tov::evolve(true, 12, 3, 32., 0.001, 0.25);
    EXPECT_NEAR(fine.initial.maxField, start.maxField, 1.e-18);
    EXPECT_LT(fine.initial.divBL2, start.divBL2);
    EXPECT_GT(end.magneticEnergy, 0.5 * start.magneticEnergy);
    EXPECT_LT(end.magneticEnergy, 1.5 * start.magneticEnergy);
    EXPECT_GT(end.maxField, 0.5 * start.maxField);
    EXPECT_LT(end.maxField, 1.5 * start.maxField);
    EXPECT_LT(dx * end.divBL2, 0.03 * start.maxField);
}

TEST(TovCoupled, RejectsInvalidGridAndTimestepSettings) {
    EXPECT_THROW(tov::evolve(false, 0, 3, 32., duration), std::invalid_argument);
    EXPECT_THROW(tov::evolve(true, 8, 5, 32., duration), std::invalid_argument);
    EXPECT_THROW(tov::evolve(false, 8, 3, 0., duration), std::invalid_argument);
    EXPECT_THROW(tov::evolve(true, 8, 3, 32., duration, 0.), std::invalid_argument);
}

} // namespace
