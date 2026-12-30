#include <array>
#include <cmath>
#include <cstddef>
#include <utility>

#include <gtest/gtest.h>

#include "mcfld/core.hpp"

namespace {

using namespace mcfld;

Config leafConfig(Boundary boundary) {
    Config config;
    config.nx = config.ny = config.nz = 2;
    config.amrLevels = 1;
    config.length = make<Length>(2.);
    config.lightSpeed = make<Velocity>(1.);
    config.radiationConstant = make<RadiationConstant>(1.);
    config.cv = make<SpecificHeat>(1.);
    config.materialOpacity.model = OpacityModel::prescribed;
    config.linearTolerance = 1.e-13;
    config.couplingTolerance = 1.e-11;
    config.packetsPerCell = 64;
    config.boundary = boundary;
    return config;
}

// Replace the root at (0,0,0) with its eight children. The other roots
// have unit volume and the fine leaves have volume 1/8 in CGS.
Grid refinedCorner(Config const& config) {
    auto leaves = uniformlyRooted(2);
    leaves.erase(leaves.begin());
    for (auto const& octant : uniformlyRooted(2)) {
        leaves.push_back({octant.index, 1});
    }
    Grid grid(config,
        LeafMesh::build(
            2, config.boundary == Boundary::periodic, std::move(leaves), config.maxCells));
    for (auto& gas : grid.gas) {
        gas.density = make<Density>(1.);
        gas.energy = gas.thermalEnergy = make<EnergyDensity>(1.);
    }
    return grid;
}

TEST(McfldAmr, DiffusionUsesBothHalfCellResistancesAndSharedArea) {
    for (auto const boundary : {Boundary::periodic, Boundary::reflecting}) {
        auto config = leafConfig(boundary);
        config.mode = RadiationMode::diffusion;
        auto grid = refinedCorner(config);
        // Manufacture the midpoint E*=1 on the fine octant and 2 elsewhere.
        // Only coarse/fine faces then carry flux. Their half-cell optical
        // depths are 16/4 and 12/2, giving flux density 1/[3(4+6)] = 1/30.
        // A fine leaf receives 1/15 per incident face after dividing by V.
        auto const dt = make<Time>(.3);
        for (std::size_t i = 0; i < grid.size(); ++i) {
            auto const p = grid.coordinates(i);
            int const sum = p[0] + p[1] + p[2];
            bool const fine = grid.level(i) == 1;
            double const rate = fine ?
                (boundary == Boundary::periodic ? 3 : sum) / 15. :
                (sum == 1 ? (boundary == Boundary::periodic ? -2. : -1.) / 30. : 0.);
            grid.kappaScattering[i] = make<MassOpacity>(fine ? 16. : 12.);
            grid.radiation[i] = make<EnergyDensity>((fine ? 1. : 2.) - .5 * dt.value() * rate);
        }
        auto const initial = grid.radiation;
        Radiation radiation(config);
        radiation.initialize(grid);
        Diagnostics diagnostics;
        radiation.step(grid, dt, diagnostics);
        EXPECT_EQ(diagnostics.radiationSubsteps, 1);
        EXPECT_TRUE(radiation.packets().empty());
        for (std::size_t i = 0; i < grid.size(); ++i) {
            double const midpoint = grid.level(i) ? 1. : 2.;
            EXPECT_NEAR(grid.radiation[i].value(), 2. * midpoint - initial[i].value(), 2.e-12);
        }
        EXPECT_NEAR(totalEnergy(grid).value(), 23., 2.e-12);
    }
}

TEST(McfldAmr, UniformMovingBathPreservesPressureAtFineCellCfl) {
    auto config = leafConfig(Boundary::periodic);
    config.hydro = true;
    auto grid = refinedCorner(config);
    Vec3 const velocity{.08, -.04, .03};
    for (std::size_t i = 0; i < grid.size(); ++i) {
        for (int d = 0; d < 3; ++d) {
            grid.gas[i].momentum[d] = make<MomentumDensity>(velocity[d]);
            grid.gas[i].energy += make<EnergyDensity>(.5 * velocity[d] * velocity[d]);
        }
        grid.diffusion[i] = 1;
        grid.radiation[i] = make<EnergyDensity>(.5);
    }
    double const acoustic = std::sqrt(config.gamma * (config.gamma - 1.) + 2. / 9.);
    auto const dt = hydroTimeStep(grid, config);
    EXPECT_NEAR(dt.value(), config.cfl * .5 / (.15 + 3. * acoustic), 1.e-14);
    Diagnostics diagnostics;
    hydroStep(grid, config, dt, diagnostics);
    for (std::size_t i = 0; i < grid.size(); ++i) {
        EXPECT_NEAR(grid.gas[i].density.value(), 1., 2.e-14);
        EXPECT_NEAR(pressure(grid.gas[i], config.gamma).value(), config.gamma - 1., 2.e-14);
        EXPECT_NEAR(grid.radiation[i].value(), .5, 2.e-14);
        for (int d = 0; d < 3; ++d) {
            EXPECT_NEAR(grid.gas[i].momentum[d].value(), velocity[d], 2.e-14);
        }
    }
}

TEST(McfldAmr, SharedHydroFluxConservesGasAndRadiation) {
    auto config = leafConfig(Boundary::periodic);
    config.hydro = true;
    auto grid = refinedCorner(config);
    for (std::size_t i = 0; i < grid.size(); ++i) {
        bool const fine = grid.level(i) == 1;
        if (fine) {
            grid.gas[i].density = make<Density>(1.2);
            grid.gas[i].energy = grid.gas[i].thermalEnergy = make<EnergyDensity>(2.);
        }
        grid.diffusion[i] = 1;
        grid.radiation[i] = make<EnergyDensity>(fine ? 1. : .25);
    }
    Diagnostics diagnostics;
    hydroStep(grid, config, hydroTimeStep(grid, config), diagnostics);
    double mass = 0.;
    Vec3 momentum{};
    for (std::size_t i = 0; i < grid.size(); ++i) {
        double const volume = grid.level(i) ? .125 : 1.;
        mass += volume * grid.gas[i].density.value();
        for (int d = 0; d < 3; ++d) {
            momentum[d] += volume * grid.gas[i].momentum[d].value();
        }
    }
    EXPECT_GT(grid.gas[grid.index(1, 0, 0)].density.value(), 1.);
    EXPECT_LT(grid.gas[grid.mesh->locate({1, 0, 0}, 1)].density.value(), 1.2);
    EXPECT_NEAR(mass, 8.2, 2.e-13);
    for (double const component : momentum) {
        EXPECT_NEAR(component, 0., 2.e-13);
    }
    EXPECT_NEAR(totalEnergy(grid).value(), 11.75, 2.e-13);
    EXPECT_EQ(diagnostics.externalWork.value(), 0.);
}

TEST(McfldAmr, PrescribedExpansionAccountsForVolumeWeightedWork) {
    auto const config = leafConfig(Boundary::periodic);
    auto grid = refinedCorner(config);
    for (std::size_t i = 0; i < grid.size(); ++i) {
        bool const fine = grid.level(i) == 1;
        if (fine) {
            grid.gas[i].momentum[0] = make<MomentumDensity>(grid.coordinates(i)[0] ? .1 : -.1);
            grid.gas[i].energy += make<EnergyDensity>(.005);
        }
        grid.diffusion[i] = 1;
        grid.radiation[i] = make<EnergyDensity>(fine ? 1. : .25);
    }
    auto const initial = totalEnergy(grid);
    auto const gas = grid.gas;
    Diagnostics diagnostics;
    hydroStep(grid, config, make<Time>(.01), diagnostics);
    EXPECT_TRUE(grid.gas == gas);
    EXPECT_GT(diagnostics.externalWork.value(), 0.);
    EXPECT_NEAR((totalEnergy(grid) + diagnostics.externalWork - initial).value(), 0., 2.e-13);
}

TEST(McfldAmr, VacuumRaysWrapBetweenLevelsInBothDirections) {
    auto config = leafConfig(Boundary::periodic);
    config.mode = RadiationMode::imc;
    auto grid = refinedCorner(config);
    for (auto& energy : grid.radiation) {
        energy = make<EnergyDensity>(1.);
    }
    Radiation radiation(config);
    radiation.initialize(grid);
    auto const initial = radiation.packets();
    ASSERT_EQ(initial.size(), grid.size() * config.packetsPerCell);
    Diagnostics diagnostics;
    auto const dt = make<Time>(.37);
    radiation.step(grid, dt, diagnostics);
    ASSERT_EQ(radiation.packets().size(), initial.size());
    bool toFine = false;
    bool toCoarse = false;
    for (std::size_t i = 0; i < initial.size(); ++i) {
        auto const& before = initial[i];
        auto const& after = radiation.packets()[i];
        EXPECT_EQ(before.energy.value(), after.energy.value());
        std::array<int, 3> index{};
        int crossings = 0;
        bool wrap = false;
        for (int d = 0; d < 3; ++d) {
            double const start = before.position[d].value();
            double const end = start + dt.value() * before.direction[d];
            crossings += std::floor(start) != std::floor(end);
            wrap = wrap || end < 0. || end >= 2.;
            double const expected = end - 2. * std::floor(.5 * end);
            EXPECT_NEAR(after.position[d].value(), expected, 2.e-13);
            index[d] = static_cast<int>(2. * expected);
        }
        ASSERT_EQ(after.cell, grid.mesh->locate(index, 1));
        // With exactly one root crossing, a change of level occurred at
        // the wrapped face itself, not at a separate interior crossing.
        if (wrap && crossings == 1) {
            toFine = toFine || grid.level(before.cell) < grid.level(after.cell);
            toCoarse = toCoarse || grid.level(before.cell) > grid.level(after.cell);
        }
    }
    EXPECT_TRUE(toFine);
    EXPECT_TRUE(toCoarse);
    EXPECT_NEAR(totalEnergy(grid).value(), 16., 2.e-12);
}

void checkCoarseLeakage(bool p1) {
    auto config = leafConfig(Boundary::reflecting);
    config.p1Interface = p1;
    config.subcellInterface = p1;
    auto grid = refinedCorner(config);
    auto const source = grid.index(1, 0, 0);
    grid.radiation[source] = make<EnergyDensity>(1.);
    grid.kappaScattering[source] = make<MassOpacity>(12.);
    Radiation radiation(config);
    radiation.initialize(grid);
    ASSERT_TRUE(radiation.packets().empty());
    Diagnostics diagnostics;
    auto const dt = make<Time>(1.e-7);
    radiation.step(grid, dt, diagnostics);
    // Three unit-area faces leak at q = 2/(3*12+4). The negative x face
    // spans four streaming leaves, while positive y and z each span one.
    double const perFace = .05 * dt.value() / (1. + .5 * .15 * dt.value());
    EXPECT_NEAR(diagnostics.diffusionToMc.value(), 3. * perFace, 1.e-16);
    EXPECT_EQ(diagnostics.mcToDiffusion.value(), 0.);
    EXPECT_NEAR(grid.radiation[source].value(), 1. - 3. * perFace, 2.e-13);
    for (auto const& packet : radiation.packets()) {
        ASSERT_LT(packet.cell, grid.size());
        auto const center = grid.center(packet.cell);
        double const width = grid.level(packet.cell) ? .5 : 1.;
        for (int d = 0; d < 3; ++d) {
            EXPECT_LE(std::abs(packet.position[d].value() - center[d].value()), .5 * width);
        }
    }
    for (int y : {0, 1}) {
        for (int z : {0, 1}) {
            auto const leaf = grid.mesh->locate({1, y, z}, 1);
            EXPECT_NEAR(.125 * grid.radiationLab[leaf].value(), .25 * perFace, 1.e-16);
        }
    }
    EXPECT_NEAR(totalEnergy(grid).value(), 9., 2.e-12);
}

TEST(McfldAmr, CoarseLeakagePopulatesAllFineFaceQuadrants) {
    checkCoarseLeakage(false);
}

TEST(McfldAmr, P1SubcellLeakagePopulatesAllFineFaceQuadrants) {
    checkCoarseLeakage(true);
}

void checkFineEndpoint(bool p1) {
    auto config = leafConfig(Boundary::reflecting);
    config.packetsPerCell = 1;
    config.p1Interface = p1;
    config.seed = 137;    // First ray hits x=1 at (y,z) approximately (.721,.233).
    auto grid = refinedCorner(config);
    grid.radiation[grid.index(1, 0, 0)] = make<EnergyDensity>(1.);
    for (std::size_t i = 0; i < grid.size(); ++i) {
        if (grid.level(i)) {
            grid.kappaScattering[i] = make<MassOpacity>(12.);
        }
    }
    Radiation radiation(config);
    radiation.initialize(grid);
    ASSERT_EQ(radiation.packets().size(), 1u);
    auto const& ray = radiation.packets().front();
    ASSERT_LT(ray.direction[0], 0.);
    auto const flight = (ray.position[0] - make<Length>(1.)) / -ray.direction[0];
    Diagnostics diagnostics;
    radiation.step(grid, flight / config.lightSpeed, diagnostics);
    // Fine optical depth is six. An endpoint arrival has no time to
    // diffuse or leak, so only the selected fine cell can gain energy.
    double const accepted = 8. / (3. * 6. + 4.);
    double const returned = p1 ? 1. - accepted : 0.;
    EXPECT_NEAR(diagnostics.mcToDiffusion.value(), accepted + returned, 2.e-12);
    EXPECT_NEAR(diagnostics.diffusionToMc.value(), returned, 2.e-12);
    auto const target = grid.mesh->locate({1, 1, 0}, 1);
    EXPECT_NEAR(.125 * grid.radiation[target].value(), accepted, 2.e-12);
    ASSERT_EQ(radiation.packets().size(), 1u);
    EXPECT_NEAR(radiation.packets().front().energy.value(), 1. - accepted, 2.e-12);
    EXPECT_NEAR(totalEnergy(grid).value(), 9., 2.e-12);
}

TEST(McfldAmr, CoarseRayDepositsOnceIntoSelectedFineLeaf) {
    checkFineEndpoint(false);
}

TEST(McfldAmr, P1ReturnsThroughTheSelectedFineAperture) {
    checkFineEndpoint(true);
}

}    // namespace
