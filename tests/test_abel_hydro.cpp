#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <filesystem>
#include <optional>
#include <stdexcept>
#include <string>
#include <vector>

#include <gtest/gtest.h>
#include <hpx/hpx_init.hpp>
#include <hpx/modules/serialization.hpp>
#include <unistd.h>

#include "abel_dg.hpp"
#include "amr_hydro.hpp"
#include "amr_io.hpp"
#include "options.hpp"

namespace {

using Grid = HyperSubgrid<double, 1, 8, 3, Rk3Stage3<double>, EulerStateHLLC>;
using State = EulerStateHLLC<double, 1>;
using Mesh = amr::Hydro;
constexpr double dt = 1. / 8192;
constexpr double rho = 0.5;
constexpr double thermal = 0.75;

void configure(double flux) {
    globalOptions = {};
    auto& o = globalOptions;
    o.hydro.densityUnit = 1.e-24;
    o.hydro.velocityUnit = 1.e6;
    o.hydro.composition = chemistry::Composition::parse("H,H+,H-,H2,H2+,He,He+,He++");
    o.hydro.species = 8;
    o.abel.hydro = true;
    o.abel.network.emplace(o.hydro.composition);
    o.abel.timeUnit = 1.e11;
    o.abel.maxEnergyFraction = 0.1;
    o.abel.tolerance = 1.e-4;
    o.abel.initial = {0.625, 0.125, 0., 0., 0., 0.25, 0., 0.};
    std::array const bins{abel::PhotonBin{20., flux}};
    o.abel.field = abel::environment(bins, 0., 3.);
}

void initializeMixture(auto& grid) {
    grid.initializeSpecies(8, [](auto const&, auto fractions) {
        std::ranges::copy(getOptions().abel.initial, fractions.begin());
    });
}

std::string checkpointPath(std::string const& name) {
    return (std::filesystem::path(testing::TempDir()) /
        ("abel_" + name + "_" + std::to_string(getpid()) + ".chk.h5"))
        .string();
}

void checkOptions() {
    configure(1.e8);
    globalOptions.abel.timeUnit = 3.e10;
    globalOptions.abel.field.redshift = 15.;
    std::vector<char> buffer;
    {
        hpx::serialization::output_archive out(buffer);
        out << globalOptions;
    }
    Options received{};
    hpx::serialization::input_archive in(buffer, buffer.size());
    in >> received;
    auto const& a = received.abel;
    ASSERT_TRUE(a.hydro);
    ASSERT_TRUE(a.network);
    auto const& original = getOptions().abel;
    EXPECT_EQ(a.timeUnit, original.timeUnit);
    EXPECT_EQ(a.field.redshift, original.field.redshift);
    EXPECT_EQ(a.field.photo, original.field.photo);
    EXPECT_EQ(a.field.heating, original.field.heating);
    EXPECT_EQ(a.initial, original.initial);
    EXPECT_EQ(a.network->densities(a.initial, 0), original.network->densities(original.initial, 0));
}

void checkUniform() {
    configure(1.e8);
    State const moving{{0.25, rho, thermal + 0.0625, State::entropyTracer(thermal)}};
    Grid grid;
    grid.initialize([&](auto const&) { return moving; });
    initializeMixture(grid);

    // Homogeneous transport must reproduce two local source half steps.
    auto& a = globalOptions.abel;
    auto partial = a.initial;
    for (double& x : partial)
        x *= rho;
    double const first = abel::reactNode(rho, thermal, dt / 2, State::kGamma, partial);
    double const heat =
        first + abel::reactNode(rho, thermal + first, dt / 2, State::kGamma, partial);
    ASSERT_GT(heat, 0.);
    ASSERT_GT(partial[abel::Hp], rho * a.initial[abel::Hp]);
    ASSERT_DOUBLE_EQ(grid.advanceHydro(0., dt), dt);
    EXPECT_NEAR(grid.lastSourceHeat() / 8, heat, 1.e-11);
    for (int i = 0; i < 8; ++i) {
        EXPECT_NEAR(grid.state()[0][0][i], moving[0], 2.e-14);
        EXPECT_NEAR(grid.state()[1][0][i], rho, 2.e-14);
        EXPECT_NEAR(grid.state()[2][0][i], moving[2] + heat, 1.e-11);
        EXPECT_NEAR(grid.state()[3][0][i], State::entropyTracer(thermal + heat), 1.e-11);
        double sum = 0.;
        for (std::size_t s = 0; s < partial.size(); ++s) {
            double const x = grid.species()[8 * s + i];
            EXPECT_GE(x, 0.);
            EXPECT_NEAR(x, partial[s], 2.e-12);
            sum += x;
        }
        EXPECT_NEAR(sum, rho, 2.e-14);
    }

    auto const path = checkpointPath("uniform");
    grid.writeCheckpoint(path, 1, dt);
    Grid resumed;
    a.hydro = false;
    EXPECT_THROW(resumed.readCheckpoint(path, 2 * dt, 8), std::runtime_error);
    a.hydro = true;
    a.timeUnit *= 2.;
    EXPECT_THROW(resumed.readCheckpoint(path, 2 * dt, 8), std::runtime_error);
    a.timeUnit *= 0.5;
    auto const saved = resumed.readCheckpoint(path, 2 * dt, 8);
    std::filesystem::remove(path);
    ASSERT_EQ(saved.time, dt);
    EXPECT_EQ(resumed.advanceHydro(dt, 2 * dt), grid.advanceHydro(dt, 2 * dt));
    EXPECT_TRUE(std::ranges::equal(resumed.species(), grid.species()));
    EXPECT_TRUE(std::ranges::equal(resumed.state()[2][0], grid.state()[2][0]));
    EXPECT_TRUE(std::ranges::equal(resumed.state()[3][0], grid.state()[3][0]));
}

void checkFeedbackAndRetry() {
    configure(1.e8);
    // A stationary contact has equal initial pressures. Differential heating
    // changes momentum on the first step only if it precedes the flux solve.
    auto const contact = [](auto const& x) {
        return State{{0., x[0] < 0.5 ? 0.375 : rho, thermal, State::entropyTracer(thermal)}};
    };
    Grid live, passive;
    for (Grid* g : {&live, &passive}) {
        g->initialize(contact);
        initializeMixture(*g);
    }
    auto& a = globalOptions.abel;
    ASSERT_DOUBLE_EQ(live.advanceHydro(0., dt), dt);
    a.hydro = false;
    ASSERT_DOUBLE_EQ(passive.advanceHydro(0., dt), dt);
    a.hydro = true;
    EXPECT_GT(std::abs(live.state()[0][0][3] - passive.state()[0][0][3]), 1.e-11);
    EXPECT_NEAR(live.state()[0][0].sum(), 0., 1.e-13);
    EXPECT_NEAR(
        live.state()[2][0].sum() - passive.state()[2][0].sum(), live.lastSourceHeat(), 1.e-12);

    // Set the cap between the two first-half increments. The denser side
    // rejects after the lighter side has already changed its gas and species.
    Grid retry, clean;
    for (Grid* g : {&retry, &clean}) {
        g->initialize(contact);
        initializeMixture(*g);
    }
    a.maxEnergyFraction = live.lastSourceHeat() / (8 * thermal);
    double const accepted = retry.advanceHydro(0., dt);
    ASSERT_GT(accepted, 0.);
    ASSERT_LT(accepted, dt);
    ASSERT_DOUBLE_EQ(clean.advanceHydro(0., accepted), accepted);
    EXPECT_TRUE(std::ranges::equal(retry.species(), clean.species()));
    EXPECT_TRUE(std::ranges::equal(retry.speciesModes(), clean.speciesModes()));
    for (int f = 0; f < State::kFields; ++f)
        EXPECT_TRUE(std::ranges::equal(retry.state()[f][0], clean.state()[f][0]));
    EXPECT_DOUBLE_EQ(retry.lastSourceHeat(), clean.lastSourceHeat());
}

void checkAmrCooling() {
    configure(0.);
    Mesh mesh(4, 1);
    mesh.reset({{0, {{0, 0}, {2, 4}}}, {1, {{4, 0}, {8, 8}}}});
    mesh.initialize([](auto const&) {
        return Mesh::State{{0., 0., rho, thermal, Mesh::State::entropyTracer(thermal)}};
    });
    initializeMixture(mesh);
    auto const initial = mesh.totals();
    auto const step = amr::TimeStepping::subcycle;
    ASSERT_DOUBLE_EQ(mesh.advance(0., dt, step), dt);
    EXPECT_EQ(mesh.lastFineSteps(), 2);
    double const heat = mesh.lastSourceHeat();
    ASSERT_LT(heat, 0.);
    EXPECT_NEAR(mesh.totals().back() - initial.back(), heat, 1.e-12);
    for (std::size_t p = 0; p < mesh.size(); ++p) {
        int const cells = mesh.region(p).box.volume();
        for (int i = 0; i < cells; ++i) {
            EXPECT_NEAR(mesh.state(p)[3][0][i], thermal + heat, 1.e-11);
            EXPECT_NEAR(mesh.state(p)[4][0][i], Mesh::State::entropyTracer(thermal + heat), 1.e-11);
            EXPECT_GT(mesh.species(p)[abel::Hm * cells + i], 0.);
            for (int s = 0; s < mesh.speciesCount(); ++s)
                EXPECT_NEAR(mesh.species(p)[s * cells + i], mesh.species(0)[s * 8], 1.e-11);
        }
    }
    auto const path = checkpointPath("amr");
    amr::writeCheckpoint(mesh, path, 1, dt);
    Mesh resumed(4, 1);
    amr::readCheckpoint(resumed, path, 2 * dt, std::nullopt, mesh.speciesCount());
    std::filesystem::remove(path);
    // The fractional limit must apply to negative cooling increments too.
    globalOptions.abel.maxEnergyFraction = 0.75 * std::abs(heat) / thermal;
    double const accepted = mesh.advance(dt, 2 * dt, step);
    ASSERT_GT(accepted, 0.);
    ASSERT_LT(accepted, dt);
    ASSERT_NEAR(resumed.advance(dt, dt + accepted, step), accepted, 1.e-18);
    for (std::size_t p = 0; p < mesh.size(); ++p) {
        EXPECT_TRUE(std::ranges::equal(mesh.species(p), resumed.species(p)));
        EXPECT_TRUE(std::ranges::equal(mesh.speciesModes(p), resumed.speciesModes(p)));
        for (int f = 0; f < Mesh::State::kFields; ++f)
            EXPECT_TRUE(std::ranges::equal(mesh.state(p)[f][0], resumed.state(p)[f][0]));
    }
    EXPECT_DOUBLE_EQ(mesh.lastSourceHeat(), resumed.lastSourceHeat());
}

TEST(AbelHydro, SplitSourcesFeedbackRetryAndRestart) {
    char name[] = "abel_hydro_test";
    char mask[] = "--hpx:use-process-mask";
    char* argv[] = {name, mask, nullptr};
    hpx::init_params params;
    params.cfg = {"hpx.os_threads=1", "hpx.stacks.small_size=1048576"};
    EXPECT_EQ(hpx::init(
                  [](int, char**) {
                      checkOptions();
                      checkUniform();
                      checkFeedbackAndRetry();
                      checkAmrCooling();
                      globalOptions = {};
                      return hpx::local::finalize();
                  },
                  2, argv, params),
        0);
}

}    // namespace
