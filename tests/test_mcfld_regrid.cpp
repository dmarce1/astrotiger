#include <algorithm>
#include <array>
#include <cmath>
#include <set>
#include <stdexcept>
#include <utility>

#include <gtest/gtest.h>

#include "mcfld/core.hpp"

namespace {
using namespace mcfld;

Config regridCase() {
    Config c;
    c.nx = c.ny = c.nz = 2;
    c.length = make<Length>(1.);
    c.amrLevels = 2;
    c.packetsPerCell = 4;
    return c;
}

void setRegridState(Grid& grid, bool jump, double extinction) {
    for (size_t i = 0; i < grid.size(); ++i) {
        auto& g = grid.gas[i];
        g.density = make<Density>(jump && i == 0 ? 2. : 1.);
        g.energy = g.thermalEnergy = make<EnergyDensity>(10.);
        grid.radiation[i] = make<EnergyDensity>(1.);
        grid.kappaScattering[i] = make<MassOpacity>(extinction / g.density.value());
    }
}

TEST(McfldRegrid, PreservesPacketHistoriesOnRefinement) {
    auto c = regridCase();
    c.mode = RadiationMode::imc;
    Grid grid(c);
    setRegridState(grid, true, 0);
    Radiation solver(c);
    Diagnostics d;
    solver.initialize(grid, &d);
    auto const before = solver.packets();
    auto const energy = totalEnergy(grid);
    ASSERT_TRUE(solver.regrid(grid, d));
    EXPECT_EQ(grid.size(), 36u);
    ASSERT_EQ(before.size(), solver.packets().size());
    size_t reassigned = 0;
    for (size_t i = 0; i < before.size(); ++i) {
        auto const& packet = solver.packets()[i];
        EXPECT_EQ(packet.energy, before[i].energy);
        EXPECT_EQ(packet.direction, before[i].direction);
        EXPECT_EQ(packet.position, before[i].position);
        EXPECT_EQ(packet.randomState, before[i].randomState);
        auto const center = grid.center(packet.cell);
        for (int axis = 0; axis < 3; ++axis) {
            EXPECT_LE(std::abs((packet.position[axis] - center[axis]).value()),
                .5 * grid.spacing(packet.cell)[axis].value());
        }
        reassigned += packet.cell != before[i].cell;
    }
    EXPECT_GT(reassigned, 0u);
    EXPECT_NEAR(totalEnergy(grid).value(), energy.value(), 1.e-12);
}

TEST(McfldRegrid, ReclassifiesByLeafDepthAndCollapsesSiblingFamilies) {
    auto c = regridCase();
    Grid grid(c);
    setRegridState(grid, true, 8.);
    Radiation solver(c);
    Diagnostics d;
    solver.initialize(grid, &d);
    ASSERT_TRUE(solver.packets().empty());
    auto const energy = totalEnergy(grid);
    ASSERT_TRUE(solver.regrid(grid, d));
    EXPECT_EQ(grid.size(), 36u);
    EXPECT_EQ(solver.packets().size(), 32 * c.packetsPerCell);
    EXPECT_NEAR(totalEnergy(grid).value(), energy.value(), 1.e-12);
    for (size_t i = 0; i < grid.size(); ++i) {
        EXPECT_EQ(grid.diffusion[i], grid.level(i) == 0);
        grid.gas[i].density = make<Density>(1.);
        grid.kappaScattering[i] = make<MassOpacity>(8.);
    }
    ASSERT_TRUE(solver.regrid(grid, d));
    EXPECT_EQ(grid.size(), 8u);
    EXPECT_TRUE(solver.packets().empty());
    EXPECT_NEAR(totalEnergy(grid).value(), energy.value(), 1.e-12);
    EXPECT_FALSE(solver.regrid(grid, d));
}

// Freeze a bisecting plane, as at an accepted endpoint before the next
// material update. Only the right half of each leaf stores diffusion energy.
void bisect(Grid& grid, size_t i) {
    auto& r = grid.diffusionRegion[i];
    r.cut = true;
    r.fraction = .5;
    r.plane = cut_cell::Plane({1., 0., 0.}, grid.center(i)[0]);
    r.centroid = cut_cell::centroid(diffusionPolyhedron(grid, i));
}

TEST(McfldRegrid, ReleasesOnlyOccupiedChildrenAndRollsBackOnPacketLimit) {
    for (bool veto : {true, false}) {
        auto c = regridCase();
        c.subcellInterface = true;
        if (veto) c.maxPackets = c.packetsPerCell;
        Grid grid(c);
        setRegridState(grid, true, 8.);
        Radiation solver(c);
        Diagnostics d;
        solver.initialize(grid, &d);
        ASSERT_TRUE(solver.packets().empty());
        for (size_t i = 0; i < grid.size(); ++i) bisect(grid, i);
        auto const before = totalEnergy(grid);
        auto const mesh = grid.mesh;
        if (veto) {
            EXPECT_THROW(solver.regrid(grid, d), std::length_error);
            EXPECT_EQ(grid.mesh, mesh);
            EXPECT_EQ(totalEnergy(grid), before);
            EXPECT_TRUE(solver.packets().empty());
            EXPECT_EQ(d.externalWork, Energy{});
            continue;
        }
        ASSERT_TRUE(solver.regrid(grid, d));
        ASSERT_EQ(grid.size(), 36u);
        // Four refined parents, each with four occupied children.
        ASSERT_EQ(solver.packets().size(), 16 * c.packetsPerCell);
        for (auto const& p : solver.packets()) {
            EXPECT_EQ(grid.level(p.cell), 1);
            EXPECT_EQ(grid.mesh->leaves[p.cell].index[0] % 2, 1);
        }
        for (size_t i = 0; i < grid.size(); ++i)
            if (!grid.level(i)) EXPECT_DOUBLE_EQ(grid.radiation[i].value(), .5);
        EXPECT_NEAR((totalEnergy(grid) - before).value(), 0., 1.e-13);
    }
}

TEST(McfldRegrid, RestrictsEightClippedReservoirsWithoutDuplicatingHistories) {
    for (bool release : {true, false}) {
        auto c = regridCase();
        c.nx = c.ny = c.nz = 1;
        c.subcellInterface = true;
        c.amrThreshold = .8;
        auto leaves = uniformlyRooted(2);
        for (auto& leaf : leaves) leaf.level = 1;
        Grid grid(c, LeafMesh::build(1, false, std::move(leaves), c.maxCells));
        setRegridState(grid, false, 8.);
        Radiation solver(c);
        Diagnostics d;
        solver.initialize(grid, &d);
        ASSERT_TRUE(solver.packets().empty());
        double expected = 0.;
        for (size_t i = 0; i < grid.size(); ++i) {
            bisect(grid, i);
            grid.radiation[i] = make<EnergyDensity>(1. + .01 * i);
            expected += grid.radiation[i].value() / 16.;
            if (release) grid.kappaScattering[i] = {};
        }
        auto const before = totalEnergy(grid);
        ASSERT_TRUE(solver.regrid(grid, d));
        ASSERT_EQ(grid.size(), 1u);
        EXPECT_NEAR(radiationEnergyAverage(grid, 0).value(), expected, 1.e-14);
        EXPECT_NEAR((totalEnergy(grid) - before).value(), 0., 1.e-13);
        if (!release) {
            EXPECT_TRUE(solver.packets().empty());
            EXPECT_DOUBLE_EQ(diffusionFraction(grid, 0), 1.);
            continue;
        }
        ASSERT_EQ(solver.packets().size(), 8 * c.packetsPerCell);
        std::set<uint64_t> histories;
        for (auto const& p : solver.packets()) {
            double const x = p.position[0].value();
            EXPECT_TRUE((x >= .25 && x <= .5) || (x >= .75 && x <= 1.));
            EXPECT_TRUE(histories.insert(p.randomState).second);
        }
    }
}

TEST(McfldRegrid, FailedTransferPreservesOriginalState) {
    for (bool limitPackets : {false, true}) {
        auto c = regridCase();
        if (limitPackets)
            c.maxPackets = 4;
        else
            c.maxCells = 8;
        Grid grid(c);
        setRegridState(grid, true, 8.);
        Radiation solver(c);
        Diagnostics d;
        solver.initialize(grid, &d);
        auto const before = grid;
        d.crossings = 13;
        EXPECT_THROW(solver.regrid(grid, d), std::length_error);
        EXPECT_EQ(grid.mesh, before.mesh);
        EXPECT_EQ(grid.gas, before.gas);
        EXPECT_EQ(grid.radiation, before.radiation);
        EXPECT_EQ(grid.diffusion, before.diffusion);
        EXPECT_EQ(d.crossings, 13u);
        EXPECT_TRUE(solver.packets().empty());
    }
}

TEST(McfldRegrid, AdaptivePulseConservesGasRadiationAndVolume) {
    auto c = regridCase();
    c.nx = c.ny = c.nz = 4;
    c.length = make<Length>(100.);
    c.hydro = true;
    c.boundary = Boundary::periodic;
    Grid grid(c);
    initializeProblem(grid, c);
    Radiation solver(c);
    Diagnostics d;
    solver.initialize(grid, &d);
    auto const before = totalEnergy(grid);
    auto const dt = .02 * c.length / c.lightSpeed;
    bool changed = false;
    for (int step = 0; step < 4; ++step) {
        if (step > 0)
            changed |= solver.regrid(grid, d);
        advanceStep(grid, solver, c, dt, d);
        EXPECT_NEAR((totalEnergy(grid) - before) / before, 0., 1.e-11);
        validateState(grid, c);
    }
    EXPECT_TRUE(changed);
    double volume = 0;
    for (size_t i = 0; i < grid.size(); ++i)
        volume += grid.cellVolume(i).value();
    EXPECT_DOUBLE_EQ(volume, 1.e6);
    EXPECT_GT(d.mcToDiffusion.value(), 0.);
    EXPECT_GT(d.diffusionToMc.value(), 0.);
}

TEST(McfldRegrid, RejectsUnsupportedGeometry) {
    auto c = regridCase();
    c.subcellInterface = true;
    EXPECT_NO_THROW(validateConfig(c));
    c.cuda = true;
#ifdef OCTOII_MCFLD_CUDA
    EXPECT_NO_THROW(validateConfig(c));
    c.amrLevels = 0;
#endif
    EXPECT_THROW(validateConfig(c), std::invalid_argument);
    c.cuda = false;
    c.subcellInterface = false;
    c.amrLevels = 7;
    EXPECT_THROW(validateConfig(c), std::invalid_argument);
    c.amrLevels = 1;
    c.nz = 3;
    EXPECT_THROW(validateConfig(c), std::invalid_argument);
#ifndef OCTOII_MCFLD_CUDA
    c.nz = 2;
    c.cuda = true;
    EXPECT_THROW(validateConfig(c), std::invalid_argument);
#endif
}
}    // namespace
