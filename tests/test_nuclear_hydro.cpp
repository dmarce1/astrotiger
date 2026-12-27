#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdlib>
#include <filesystem>
#include <optional>
#include <stdexcept>
#include <string>
#include <string_view>
#include <vector>

#include <gtest/gtest.h>
#include <helmholtz/eos.hpp>
#include <hpx/hpx_init.hpp>

#include "amr_hydro.hpp"
#include "amr_io.hpp"
#ifdef ASTROTIGER_NUCLEAR_CUDA
#include "cuda_backend.hpp"
#include "nuclear_gpu.hpp"
#endif
#include "helmholtz_state.hpp"
#include "nuclear_hydro.hpp"
#include "options.hpp"

namespace {

using Grid = HyperSubgrid<double, 1, 8, 3, Rk3Stage3<double>, HelmholtzState>;
using State = HelmholtzState<double, 1>;
using Mesh = amr::HydroImpl<amr::Hydro::RK, 2, HelmholtzState>;
constexpr double dt = 1. / 8192;

void configure() {
    globalOptions = {};
    auto& h = globalOptions.hydro;
    h.eos = "helmholtz";
    h.densityUnit = 2.e7;
    h.velocityUnit = 2.e8;
    auto& b = globalOptions.burn;
    b.hydro = true;
    b.timeUnit = 1.e-8 / dt;
    b.fuel = "{{0.98,He-4},{0.02,C-12}}";
    nuclear::prepareHydro(globalOptions);
    // The hydro field order is independent of the provider.
    std::string reversed;
    for (int i = h.species; i-- > 0;) {
        if (!reversed.empty())
            reversed += ',';
        reversed += h.composition[i][0].particle.symbol();
    }
    h.composition = chemistry::Composition::parse(reversed);
    nuclear::prepareHydro(globalOptions);
    ASSERT_EQ(b.slot.front(), h.species - 1);
}

double initialInternal() {
    auto const& h = getOptions().hydro;
    auto const mix = h.composition.plasma(getOptions().burn.initial, 0);
    helmholtz::Eos const eos;
    auto const state = eos.evaluate({1.e9, 1.e7, mix.abar, mix.zbar});
    return 0.5 * state.total.energy.value / (h.velocityUnit * h.velocityUnit);
}

void checkUniform() {
    double const e = initialInternal();
    State const moving{{0.25, 0.5, e + 0.0625}};
    Grid grid;
    grid.initialize([&](auto const&) { return moving; });
    auto& b = globalOptions.burn;
    auto const n = b.slot.size();
    std::vector<double> x(n);
    for (std::size_t s = 0; s < n; ++s)
        x[s] = 0.5 * b.initial[b.slot[s]];
    double first, heat;
    {
#ifdef ASTROTIGER_NUCLEAR_CUDA
        astro_cuda::ScopedMode cpu(astro_cuda::Mode::cpu);
#endif
        first = nuclear::burnNode(0.5, e, dt / 2, x);
        heat = first + nuclear::burnNode(0.5, e + first, dt / 2, x);
    }
    ASSERT_GT(heat, 0.);
    ASSERT_DOUBLE_EQ(grid.advanceHydro(0., dt), dt);
    EXPECT_NEAR(grid.lastNuclearHeat() / 8, heat, 1.e-7 * heat);
    for (int i = 0; i < 8; ++i) {
        EXPECT_NEAR(grid.state()[0][0][i], 0.25, 2.e-14);
        EXPECT_NEAR(grid.state()[1][0][i], 0.5, 2.e-14);
        EXPECT_NEAR(grid.state()[2][0][i] - moving[2], heat, 1.e-7 * heat);
        double sum = 0;
        for (std::size_t s = 0; s < n; ++s) {
            double const partial = grid.species()[8 * b.slot[s] + i];
            EXPECT_NEAR(partial, x[s], 2.e-12);
            EXPECT_GE(partial, 0.);
            sum += partial;
        }
        EXPECT_NEAR(sum, 0.5, 1.e-14);
    }

    // A stiff first half-step must be discarded before trying a smaller dt.
    Grid retry, clean;
    // Cold cells are already burned when the first hot cell rejects.
    auto const contrast = [&](auto const& point) {
        auto state = moving;
        if (point[0] < 0.5)
            state.back() -= 0.1 * e;
        return state;
    };
    retry.initialize(contrast);
    clean.initialize(contrast);
    b.maxEnergyFraction = 0.75 * heat / e;
    double const accepted = retry.advanceHydro(0., dt);
    ASSERT_LT(accepted, dt);
    ASSERT_DOUBLE_EQ(clean.advanceHydro(0., accepted), accepted);
    EXPECT_TRUE(std::ranges::equal(retry.species(), clean.species()));
    EXPECT_TRUE(std::ranges::equal(retry.speciesModes(), clean.speciesModes()));
    EXPECT_TRUE(std::ranges::equal(retry.state().back()[0], clean.state().back()[0]));
    EXPECT_DOUBLE_EQ(retry.lastNuclearHeat(), clean.lastNuclearHeat());
    b.maxEnergyFraction = 0.1;

    // Both streams have the same thermal state before advection. Set the
    // cap just above that first burn. Compression at the collision heats
    // the gas enough to reject the second burn, after species commit.
    auto const colliding = [&](auto const& point) {
        auto state = moving;
        if (point[0] >= 0.5)
            state[0] = -state[0];
        return state;
    };
    retry.initialize(colliding);
    clean.initialize(colliding);
    b.maxEnergyFraction = 2. * first / e * 1.00001;
    double const shorter = retry.advanceHydro(0., dt);
    ASSERT_LT(shorter, dt);
    ASSERT_DOUBLE_EQ(clean.advanceHydro(0., shorter), shorter);
    for (int f = 0; f < 3; ++f)
        for (std::size_t m = 0; m < retry.state()[f].size(); ++m)
            EXPECT_TRUE(std::ranges::equal(retry.state()[f][m], clean.state()[f][m]));
    EXPECT_TRUE(std::ranges::equal(retry.species(), clean.species()));
    EXPECT_TRUE(std::ranges::equal(retry.speciesModes(), clean.speciesModes()));
    EXPECT_DOUBLE_EQ(retry.lastNuclearHeat(), clean.lastNuclearHeat());
    b.maxEnergyFraction = 0.1;

    auto const path = std::string("nuclear_uniform_") + nuclear::hydroNetwork() + ".chk.h5";
    grid.writeCheckpoint(path, 1, dt);
    Grid resumed;
    b.hydro = false;
    EXPECT_THROW(resumed.readCheckpoint(path, 2 * dt, int(n)), std::runtime_error);
    b.hydro = true;
    b.timeUnit *= 2;
    EXPECT_THROW(resumed.readCheckpoint(path, 2 * dt, int(n)), std::runtime_error);
    b.timeUnit *= 0.5;
    auto const saved = resumed.readCheckpoint(path, 2 * dt, int(n));
    std::filesystem::remove(path);
    EXPECT_EQ(saved.time, dt);
    EXPECT_EQ(resumed.advanceHydro(dt, 2 * dt), grid.advanceHydro(dt, 2 * dt));
    EXPECT_TRUE(std::ranges::equal(resumed.species(), grid.species()));
    EXPECT_TRUE(std::ranges::equal(resumed.state().back()[0], grid.state().back()[0]));
}

void checkFeedback() {
    // Pressure-balanced contact. Only a burn before the flux evaluation
    // launches a pressure wave within this first step.
    auto const& h = getOptions().hydro;
    auto const mix = h.composition.plasma(getOptions().burn.initial, 0);
    double const p = stellar_eos::fromEnergy(0.5, 2 * initialInternal(), mix).pressure;
    auto const left = State::fromPrimitive(0.5, {}, p, mix);
    auto const right = State::fromPrimitive(0.45, {}, p, mix);
    Grid live, passive;
    for (Grid* g : {&live, &passive})
        g->initialize([&](auto const& x) { return x[0] < 0.5 ? left : right; });
    ASSERT_DOUBLE_EQ(live.advanceHydro(0., dt), dt);
    globalOptions.burn.hydro = false;
    ASSERT_DOUBLE_EQ(passive.advanceHydro(0., dt), dt);
    globalOptions.burn.hydro = true;
    double const impulse = std::abs(live.state()[0][0][3] - passive.state()[0][0][3]);
    EXPECT_GT(impulse, 1.e-11);
    EXPECT_NEAR(live.state()[0][0].sum(), 0., 1.e-13);
    EXPECT_NEAR(live.state().back()[0].sum() - passive.state().back()[0].sum(),
        live.lastNuclearHeat(), 1.e-12);
}

void checkAmr() {
    Mesh mesh(4, 1);
    mesh.reset({{0, {{0, 0}, {2, 4}}}, {1, {{4, 0}, {8, 8}}}});
    double const e = initialInternal();
    mesh.initialize([&](auto const&) { return Mesh::State{{0., 0., 0.5, e}}; });
    auto const initial = mesh.totals();
    auto const step = amr::TimeStepping::subcycle;
    ASSERT_DOUBLE_EQ(mesh.advance(0., dt, step), dt);
    EXPECT_EQ(mesh.lastFineSteps(), 2);
    double const heat = mesh.lastNuclearHeat();
    EXPECT_GT(heat, 0.);
    EXPECT_NEAR(mesh.totals().back() - initial.back(), heat, 1.e-12);
    for (std::size_t p = 0; p < mesh.size(); ++p) {
        for (double energy : mesh.state(p).back()[0])
            EXPECT_NEAR(energy, e + heat, 1.e-11);
        int const cells = mesh.region(p).box.volume();
        for (int s = 0; s < mesh.speciesCount(); ++s)
            EXPECT_NEAR(mesh.species(p)[s * cells], mesh.species(0)[s * 8], 1.e-11);
    }
    auto const path = std::string("nuclear_amr_") + nuclear::hydroNetwork() + ".chk.h5";
    amr::writeCheckpoint(mesh, path, 1, dt);
    Mesh resumed(4, 1);
    amr::readCheckpoint(resumed, path, 2 * dt, std::nullopt, mesh.speciesCount());
    std::filesystem::remove(path);
    globalOptions.burn.maxEnergyFraction = 0.75 * heat / e;
    double const accepted = mesh.advance(dt, 2 * dt, step);
    ASSERT_LT(accepted, dt);
    ASSERT_NEAR(resumed.advance(dt, dt + accepted, step), accepted, 1.e-18);
    for (std::size_t p = 0; p < mesh.size(); ++p) {
        EXPECT_TRUE(std::ranges::equal(mesh.species(p), resumed.species(p)));
        EXPECT_TRUE(std::ranges::equal(mesh.state(p).back()[0], resumed.state(p).back()[0]));
    }
}

TEST(ReactingHydro, SplitConservationFeedbackRetryAndRestart) {
#ifdef ASTROTIGER_NUCLEAR_CUDA
    auto const* mode = std::getenv("ASTROTIGER_CUDA");
    if (mode && std::string_view(mode) == "1" && !astro_cuda::available())
        GTEST_SKIP() << "No CUDA device";
#endif
    char name[] = "nuclear_hydro_test";
    char mask[] = "--hpx:use-process-mask";
    char* argv[] = {name, mask, nullptr};
    hpx::init_params params;
    params.cfg = {"hpx.os_threads=1", "hpx.stacks.small_size=1048576"};
    EXPECT_EQ(hpx::init([](int, char**) {
        configure();
#ifdef ASTROTIGER_NUCLEAR_CUDA
        auto const start = nuclear::gpu::completed();
#endif
        checkUniform();
        checkFeedback();
#ifdef ASTROTIGER_NUCLEAR_CUDA
        auto const uniform = nuclear::gpu::completed();
#endif
        checkAmr();
#ifdef ASTROTIGER_NUCLEAR_CUDA
        if (astro_cuda::enabled(1)) {
            EXPECT_GT(uniform, start);
            EXPECT_GT(nuclear::gpu::completed(), uniform);
        }
#endif
        return hpx::local::finalize();
    }, 2, argv, params), 0);
}

}    // namespace
