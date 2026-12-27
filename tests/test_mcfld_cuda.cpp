#include <cmath>
#include <cstddef>
#include <memory>
#include <utility>
#include <vector>

#include <gtest/gtest.h>

#include "mcfld/cuda_transport.hpp"

namespace {

using namespace mcfld;

Config setup(bool refined, RadiationMode mode) {
    Config c;
    c.nx = c.ny = c.nz = 2;
    c.length = make<Length>(1.);
    c.lightSpeed = make<Velocity>(10.);
    c.cv = make<SpecificHeat>(1.);
    c.radiationConstant = make<RadiationConstant>(.02);
    c.materialOpacity.model = OpacityModel::prescribed;
    c.packetsPerCell = 24;
    c.mode = mode;
    c.boundary = Boundary::periodic;
    c.amrLevels = refined ? 1 : 0;
    c.couplingTolerance = 1.e-10;
    c.linearTolerance = 1.e-13;
    return c;
}

std::shared_ptr<LeafMesh const> refinedOrigin() {
    auto leaves = uniformlyRooted(2);
    leaves.erase(leaves.begin());
    for (auto child : uniformlyRooted(2)) {
        child.level = 1;
        leaves.push_back(child);
    }
    return LeafMesh::build(2, true, std::move(leaves), 15);
}

TEST(McfldCuda, BallisticCoarseFineAndPeriodicCrossings) {
    if (!cudaTransportAvailable()) {
        GTEST_SKIP() << "MCFLD needs a CUDA device with SM 6.0 or newer";
    }
    auto c = setup(true, RadiationMode::imc);
    c.lightSpeed = make<Velocity>(1.);
    Grid grid(c, refinedOrigin());
    auto const dt = make<Time>(.25);
    // Shoot through every quadrant in both directions, including wrapped
    // faces. Each ray starts and ends 1/8 of the domain away from its face.
    std::vector<Packet> rays;
    std::vector<std::size_t> destination;
    for (int d = 0; d < 3; ++d) {
        for (int side : {-1, 1}) {
            for (int q = 0; q < 4; ++q) {
                Packet coarse;
                coarse.remaining = dt;
                coarse.energy = make<Energy>(1.);
                coarse.direction[d] = side;
                coarse.position[d] = make<Length>(side < 0 ? .625 : .875);
                coarse.position[(d + 1) % 3] = make<Length>(.125 + .25 * (q % 2));
                coarse.position[(d + 2) % 3] = make<Length>(.125 + .25 * (q / 2));
                coarse.cell = (1u << d) - 1;
                Packet fine = coarse;
                fine.direction[d] = -side;
                fine.position[d] = make<Length>(side < 0 ? .375 : .125);
                fine.cell = grid.across(coarse.cell, d, side, coarse.position);
                ASSERT_EQ(grid.level(fine.cell), 1);
                rays.push_back(coarse);
                destination.push_back(fine.cell);
                rays.push_back(fine);
                destination.push_back(coarse.cell);
            }
        }
    }
    std::vector<double> const fleck(grid.size(), 1.);
    std::vector<VelocityVector> const velocity(grid.size());
    auto const before = rays;
    auto const result = transportCuda(grid, c, rays, fleck, velocity, dt);
    ASSERT_EQ(rays.size(), before.size());
    EXPECT_EQ(result.crossings, rays.size());
    for (std::size_t i = 0; i < rays.size(); ++i) {
        EXPECT_EQ(rays[i].cell, destination[i]);
        EXPECT_EQ(rays[i].energy, before[i].energy);
        EXPECT_EQ(rays[i].randomState, before[i].randomState);
        for (int d = 0; d < 3; ++d) {
            EXPECT_NEAR(rays[i].position[d].value(), before[i ^ 1].position[d].value(), 2.e-15);
        }
    }
}

void compareBackends(bool refined, RadiationMode mode, bool subcycle = false) {
    SCOPED_TRACE(refined ? "octree" : "uniform");
    auto c = setup(refined, mode);
    c.subcycle = subcycle;
    // Exercise both momentum feedback and prescribed-velocity work.
    c.hydro = mode == RadiationMode::imc;
    if (c.hydro && !refined) {
        c.boundary = Boundary::outflow;
    }
    Grid cpu(c, refined ? refinedOrigin() : nullptr);
    for (std::size_t i = 0; i < cpu.size(); ++i) {
        auto& gas = cpu.gas[i];
        gas.density = make<Density>(1.);
        gas.energy = gas.thermalEnergy = make<EnergyDensity>(1.);
        Vec3 const v{.15, -.06, .09};
        for (int d = 0; d < 3; ++d) {
            auto const u = make<Velocity>(v[d]);
            gas.momentum[d] = gas.density * u;
            gas.energy += .5 * gas.density * u * u;
        }
        bool const thick = mode == RadiationMode::hybrid && cpu.center(i)[0].value() > .5;
        cpu.radiation[i] = make<EnergyDensity>(thick ? .03 : .04);
        cpu.kappaAbsorption[i] = make<MassOpacity>(.18);
        cpu.kappaScattering[i] = make<MassOpacity>(thick ? 15. : .75);
    }
    Grid gpu = cpu;
    Radiation reference(c);
    c.cuda = true;
    Radiation device(c);
    reference.initialize(cpu);
    device.initialize(gpu);
    auto const initial = totalEnergy(cpu);
    Diagnostics a, b;
    auto const dt = make<Time>(.017);
    reference.step(cpu, dt, a);
    device.step(gpu, dt, b);
    EXPECT_EQ(cpu.diffusion, gpu.diffusion);
    EXPECT_GT(b.crossings, 0u);
    EXPECT_EQ(a.crossings, b.crossings);
    EXPECT_EQ(a.radiationRetries, b.radiationRetries);
    EXPECT_EQ(a.radiationSubsteps, b.radiationSubsteps);
    EXPECT_EQ(a.diffusionLeafSteps, b.diffusionLeafSteps);
    if (subcycle) {
        EXPECT_EQ(b.radiationSubsteps, 2);
        EXPECT_EQ(b.diffusionLeafSteps, 4u);
    }
    EXPECT_NEAR((a.mcToDiffusion - b.mcToDiffusion).value(), 0., 2.e-12);
    EXPECT_NEAR((a.diffusionToMc - b.diffusionToMc).value(), 0., 2.e-12);
    EXPECT_NEAR((a.externalWork - b.externalWork).value(), 0., 2.e-12);
    EXPECT_NEAR((a.escapedRadiation - b.escapedRadiation).value(), 0., 2.e-12);
    EXPECT_NEAR(
        (totalEnergy(gpu) + b.externalWork + b.escapedRadiation - initial).value(), 0., 2.e-10);
    if (mode == RadiationMode::hybrid) {
        EXPECT_GT(b.mcToDiffusion.value(), 0.);
        EXPECT_GT(b.diffusionToMc.value(), 0.);
        EXPECT_GT(std::abs(b.externalWork.value()), 0.);
    } else if (c.boundary == Boundary::outflow) {
        EXPECT_GT(b.escapedRadiation.value(), 0.);
    }
    for (std::size_t i = 0; i < cpu.size(); ++i) {
        EXPECT_NEAR((cpu.gas[i].energy - gpu.gas[i].energy).value(), 0., 2.e-11);
        EXPECT_NEAR((cpu.radiation[i] - gpu.radiation[i]).value(), 0., 2.e-11);
        for (int d = 0; d < 3; ++d) {
            EXPECT_NEAR((cpu.gas[i].momentum[d] - gpu.gas[i].momentum[d]).value(), 0., 2.e-11);
        }
    }
    // Census order and history streams should match even though device
    // reductions may accumulate individual cell tallies in a different order.
    ASSERT_EQ(reference.packets().size(), device.packets().size());
    ASSERT_FALSE(device.packets().empty());
    for (std::size_t i = 0; i < device.packets().size(); ++i) {
        auto const& p = reference.packets()[i];
        auto const& q = device.packets()[i];
        ASSERT_EQ(p.cell, q.cell);
        ASSERT_EQ(p.randomState, q.randomState);
        EXPECT_NEAR((p.energy - q.energy).value(), 0., 2.e-14);
        for (int d = 0; d < 3; ++d) {
            EXPECT_NEAR((p.position[d] - q.position[d]).value(), 0., 2.e-11);
            EXPECT_NEAR(p.direction[d], q.direction[d], 2.e-11);
        }
    }
}

TEST(McfldCuda, MovingImcMatchesCpu) {
    if (!cudaTransportAvailable()) {
        GTEST_SKIP() << "MCFLD needs a CUDA device with SM 6.0 or newer";
    }
    compareBackends(false, RadiationMode::imc);
    compareBackends(true, RadiationMode::imc);
}

TEST(McfldCuda, MovingHybridMatchesCpu) {
    if (!cudaTransportAvailable()) {
        GTEST_SKIP() << "MCFLD needs a CUDA device with SM 6.0 or newer";
    }
    compareBackends(false, RadiationMode::hybrid);
    compareBackends(true, RadiationMode::hybrid);
}

TEST(McfldCuda, SubcycledHybridMatchesCpu) {
    if (!cudaTransportAvailable()) {
        GTEST_SKIP() << "MCFLD needs a CUDA device with SM 6.0 or newer";
    }
    compareBackends(true, RadiationMode::hybrid, true);
}

TEST(McfldCuda, DiffusionMatchesCpuOnMultipleBlocksAndSplitFaces) {
    if (!cudaTransportAvailable()) {
        GTEST_SKIP() << "MCFLD needs a CUDA device with SM 6.0 or newer";
    }
    for (bool refined : {false, true}) {
        SCOPED_TRACE(refined ? "octree" : "uniform");
        auto c = setup(refined, RadiationMode::diffusion);
        c.nx = c.ny = c.nz = 6;
        c.linearTolerance = 1.e-12;
        std::shared_ptr<LeafMesh const> mesh;
        if (refined) {
            auto leaves = uniformlyRooted(6);
            leaves.erase(leaves.begin());
            for (auto child : uniformlyRooted(2)) {
                child.level = 1;
                leaves.push_back(child);
            }
            mesh = LeafMesh::build(6, true, std::move(leaves), 223);
        }
        Grid cpu(c, mesh);
        for (size_t i = 0; i < cpu.size(); ++i) {
            auto& gas = cpu.gas[i];
            gas.density = make<Density>(1.);
            gas.energy = gas.thermalEnergy = make<EnergyDensity>(1.);
            cpu.radiation[i] = make<EnergyDensity>(.2 + double((i * 23) % 19) / 100.);
            cpu.kappaScattering[i] = make<MassOpacity>(40. + double(i % 5));
        }
        Grid gpu = cpu;
        Radiation reference(c);
        c.cuda = true;
        Radiation device(c);
        reference.initialize(cpu);
        device.initialize(gpu);
        Diagnostics a, b;
        auto const initial = totalEnergy(cpu);
        for (int step = 0; step < 3; ++step) {
            auto const dt = make<Time>(.035);
            reference.step(cpu, dt, a);
            device.step(gpu, dt, b);
            EXPECT_GT(b.linearIterations, 0);
            EXPECT_LE(b.linearResidual, 2 * c.linearTolerance);
            EXPECT_NEAR((totalEnergy(gpu) - initial).value(), 0., 3.e-12);
            for (size_t i = 0; i < cpu.size(); ++i) {
                EXPECT_NEAR(cpu.radiation[i].value(), gpu.radiation[i].value(), 5.e-12);
            }
        }
    }
}

}    // namespace
