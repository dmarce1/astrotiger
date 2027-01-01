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

void configure(double flux, bool modern = false) {
    globalOptions = {};
    auto& o = globalOptions;
    o.hydro.densityUnit = 1.e-24;
    o.hydro.velocityUnit = 1.e6;
    o.abel.hydro = true;
    o.abel.modern = modern;
    if (modern) {
        // Interleave the deuterium fields to exercise the transport mapping.
        o.hydro.composition = chemistry::Composition::parse("H,H+,H-,HD,H2+,He,He+,He++,D+,H2,D");
        o.abel.modernNetwork.emplace(o.hydro.composition);
        constexpr double d = 0x1p-15, dp = 0x1p-16, hd = 0x1p-20, h2 = 0x1p-10;
        o.abel.initial = {0.625 - d - dp - hd - h2, 0.125, 0., hd, 0., 0.25, 0., 0., dp, h2, d};
    } else {
        o.hydro.composition = chemistry::Composition::parse("H,H+,H-,H2,H2+,He,He+,He++");
        o.abel.network.emplace(o.hydro.composition);
        o.abel.initial = {0.625, 0.125, 0., 0., 0., 0.25, 0., 0.};
    }
    o.hydro.species = o.hydro.composition.size();
    o.abel.timeUnit = 1.e11;
    o.abel.maxEnergyFraction = 0.1;
    o.abel.tolerance = 1.e-4;
    std::array const bins{abel::PhotonBin{20., flux}};
    o.abel.field = abel::environment(bins, 0., 3.);
}

void initializeMixture(auto& grid) {
    grid.initializeSpecies(getOptions().hydro.species, [](auto const&, auto fractions) {
        std::ranges::copy(getOptions().abel.initial, fractions.begin());
    });
}

std::string checkpointPath(std::string const& name) {
    return (std::filesystem::path(testing::TempDir()) /
        ("abel_" + name + "_" + std::to_string(getpid()) + ".chk.h5"))
        .string();
}

void checkOptions(bool modern) {
    configure(1.e8, modern);
    globalOptions.abel.timeUnit = 3.e10;
    globalOptions.abel.field.redshift = 15.;
    if (modern)
        globalOptions.abel.field.shieldingLength = 1.e18;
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
    ASSERT_EQ(a.modern, modern);
    ASSERT_EQ(a.modernNetwork.has_value(), modern);
    ASSERT_EQ(a.network.has_value(), !modern);
    auto const& original = getOptions().abel;
    EXPECT_EQ(a.timeUnit, original.timeUnit);
    EXPECT_EQ(a.field.redshift, original.field.redshift);
    EXPECT_EQ(a.field.shieldingLength, original.field.shieldingLength);
    EXPECT_EQ(a.field.photo, original.field.photo);
    EXPECT_EQ(a.field.heating, original.field.heating);
    EXPECT_EQ(a.initial, original.initial);
    if (modern) {
        EXPECT_EQ(a.modernNetwork->densities(a.initial, 0),
            original.modernNetwork->densities(original.initial, 0));
    } else {
        EXPECT_EQ(
            a.network->densities(a.initial, 0), original.network->densities(original.initial, 0));
    }
}

void checkDeuterium(Grid const& grid) {
    auto const& o = getOptions();
    auto const& network = *o.abel.modernNetwork;
    auto before = o.abel.initial;
    auto after = before;
    for (std::size_t s = 0; s < before.size(); ++s) {
        before[s] *= rho * o.hydro.densityUnit;
        after[s] = grid.species()[8 * s] * o.hydro.densityUnit;
    }
    auto const initial = network.densities(before, 0);
    auto const evolved = network.densities(after, 0);
    auto const nuclei = [](auto const& n) {
        return std::array{n[abel::H] + n[abel::Hp] + n[abel::Hm] +
                2. * (n[abel::H2] + n[abel::H2p]) + n[abel::modern::HD],
            n[abel::He] + n[abel::Hep] + n[abel::Hepp],
            n[abel::modern::D] + n[abel::modern::Dp] + n[abel::modern::HD]};
    };
    auto const oldTotals = nuclei(initial);
    auto const newTotals = nuclei(evolved);
    for (std::size_t k = 0; k < oldTotals.size(); ++k)
        EXPECT_NEAR(newTotals[k], oldTotals[k], 1.e-10 * oldTotals[k]);
    EXPECT_GT(initial[abel::modern::Dp], 0.);
    EXPECT_GT(initial[abel::modern::HD], 0.);
    EXPECT_GT(std::abs(evolved[abel::modern::Dp] - initial[abel::modern::Dp]),
        1.e-10 * initial[abel::modern::Dp]);
    EXPECT_GT(std::abs(evolved[abel::modern::HD] - initial[abel::modern::HD]),
        1.e-10 * initial[abel::modern::HD]);
    EXPECT_NEAR(evolved[abel::electron],
        evolved[abel::Hp] - evolved[abel::Hm] + evolved[abel::H2p] + evolved[abel::Hep] +
            2. * evolved[abel::Hepp] + evolved[abel::modern::Dp],
        1.e-14);
}

void checkUniform(bool modern) {
    configure(1.e8, modern);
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

    if (modern)
        checkDeuterium(grid);

    int const fields = getOptions().hydro.species;
    auto const path = checkpointPath(modern ? "modern_uniform" : "uniform");
    grid.writeCheckpoint(path, 1, dt);
    Grid resumed;
    a.hydro = false;
    EXPECT_THROW(resumed.readCheckpoint(path, 2 * dt, fields), std::runtime_error);
    a.hydro = true;
    a.modern = !modern;
    EXPECT_THROW(resumed.readCheckpoint(path, 2 * dt, fields), std::runtime_error);
    a.modern = modern;
    if (modern) {
        a.field.shieldingLength = 1.e18;
        EXPECT_THROW(resumed.readCheckpoint(path, 2 * dt, fields), std::runtime_error);
        a.field.shieldingLength = 0.;
    }
    a.timeUnit *= 2.;
    EXPECT_THROW(resumed.readCheckpoint(path, 2 * dt, fields), std::runtime_error);
    a.timeUnit *= 0.5;
    auto const saved = resumed.readCheckpoint(path, 2 * dt, fields);
    std::filesystem::remove(path);
    ASSERT_EQ(saved.time, dt);
    EXPECT_EQ(resumed.advanceHydro(dt, 2 * dt), grid.advanceHydro(dt, 2 * dt));
    EXPECT_TRUE(std::ranges::equal(resumed.species(), grid.species()));
    EXPECT_TRUE(std::ranges::equal(resumed.state()[2][0], grid.state()[2][0]));
    EXPECT_TRUE(std::ranges::equal(resumed.state()[3][0], grid.state()[3][0]));
}

void checkHeatingCfl(bool modern) {
    configure(1.e8, modern);
    auto& a = globalOptions.abel;
    a.timeUnit = 1.e6;    // Small but resolved heating raises the wave speed.
    a.maxEnergyFraction = modern ? 0.1 : 0.04;
    double const margin = std::sqrt(1. + 0.5 * a.maxEnergyFraction);
    for (bool reacting : {false, true}) {
        Grid grid;
        grid.initialize([](auto const&) {
            return State{{0., rho, thermal, State::entropyTracer(thermal)}};
        });
        initializeMixture(grid);
        a.hydro = reacting;
        double const cfl = grid.beginStep();
        double const step = grid.advanceHydro(0., 1.);
        EXPECT_DOUBLE_EQ(step, reacting ? cfl / margin : cfl);
        if (reacting)
            EXPECT_GT(grid.lastSourceHeat(), 0.);
    }

    auto const advance = [&](bool reacting, bool kicked) {
        Mesh mesh(4, 0);
        mesh.initialize([](auto const&) {
            return Mesh::State{{0., 0., rho, thermal, Mesh::State::entropyTracer(thermal)}};
        });
        initializeMixture(mesh);
        a.hydro = reacting;
        Mesh::Kick kick{};
        if (kicked)
            kick.apply = [](size_t, auto&, double) {};
        double const step = mesh.advance(0., 1., amr::TimeStepping::synchronized, kick);
        if (reacting)
            EXPECT_GT(mesh.lastSourceHeat(), 0.);
        return step;
    };
    double const cfl = advance(false, false);
    EXPECT_DOUBLE_EQ(advance(true, false), cfl / margin);
    // The coupled kick keeps the original CFL choice and post-source retry.
    EXPECT_DOUBLE_EQ(advance(true, true), 0.5 * cfl);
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

// Independent physical-frame reference. Undo the scale factors on the data,
// leaving both the original reaction kernel and its code units unchanged.
void checkExpanding(bool modern) {
    configure(1.e8, modern);
    auto& opts = globalOptions;
    auto& scale = opts.grid.scale;
    scale.initial = 0.5;
    scale.rate = 128.;
    using Volume = amr::Hydro3D;
    Volume grid(4, 0, amr::LayoutMode::patch, 4, {}, scale);
    grid.initialize([](auto const&) {
        return Volume::State{{0., 0., 0., rho, thermal, Volume::State::entropyTracer(thermal)}};
    });
    initializeMixture(grid);
    auto const before = grid.totals();
    auto partial = opts.abel.initial;
    for (double& x : partial)
        x *= before[3];
    double heat = 0.;
    for (double a : {scale.initial, scale.initial + dt * scale.rate}) {
        double const a3 = a * a * a, a5 = a3 * a * a;
        opts.abel.field.redshift = 1. / a - 1.;
        for (double& x : partial)
            x /= a3;
        heat += a5 * abel::reactNode(before[3] / a3, (before[4] + heat) / a5, dt / 2,
            Volume::State::kGamma, partial);
        for (double& x : partial)
            x *= a3;
    }
    opts.abel.field.redshift = 120.;    // Must be superseded by the step endpoints.
    ASSERT_GT(heat, 0.);
    ASSERT_DOUBLE_EQ(grid.advance(0., dt), dt);
    EXPECT_NEAR(grid.lastSourceHeat(), heat, 2.e-11);
    EXPECT_NEAR(grid.totals()[4] - before[4], heat, 2.e-11);
    EXPECT_EQ(opts.abel.field.redshift, 120.);
    for (std::size_t s = 0; s < partial.size(); ++s)
        EXPECT_NEAR(grid.species(0)[s * 64], partial[s], 2.e-12);
}

// A stationary particle box of length L advances unit-box hydro by dt/L.
// With no force or gradients the reaction history must be independent of L.
void checkBoxClock(bool modern) {
    configure(1.e8, modern);
    auto const evolve = [](double length) {
        Mesh mesh(4, 0);
        mesh.initialize([](auto const&) {
            return Mesh::State{{0., 0., rho, thermal, Mesh::State::entropyTracer(thermal)}};
        });
        initializeMixture(mesh);
        Mesh::Kick kick{};
        kick.length = length;
        double const step = mesh.advance(0., dt / length, amr::TimeStepping::synchronized, kick);
        EXPECT_EQ(step * length, dt);
        EXPECT_GT(mesh.lastSourceHeat(), 0.);
        auto const x = mesh.species(0);
        return std::vector<double>(x.begin(), x.end());
    };
    EXPECT_EQ(evolve(1.), evolve(4.));
}

void checkAmrCooling(bool modern) {
    configure(0., modern);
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
    auto const path = checkpointPath(modern ? "modern_amr" : "amr");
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
                      for (bool modern : {false, true}) {
                          SCOPED_TRACE(modern ? "modern 12-species" : "Abel 9-species");
                          checkOptions(modern);
                          checkUniform(modern);
                          checkHeatingCfl(modern);
                          checkAmrCooling(modern);
                          checkExpanding(modern);
                          checkBoxClock(modern);
                      }
                      checkFeedbackAndRetry();
                      globalOptions = {};
                      return hpx::local::finalize();
                  },
                  2, argv, params),
        0);
}

}    // namespace
