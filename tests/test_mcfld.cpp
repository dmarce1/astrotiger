#include <array>
#include <cmath>
#include <cstddef>
#include <stdexcept>
#include <string>
#include <vector>

#include <gtest/gtest.h>

#include "../src/mcfld/distribution.hpp"
#include "../src/mcfld/p1_interface.hpp"
#include "../src/mcfld/radiation_detail.hpp"
#include "../src/mcfld/volume_sampler.hpp"
#include "mcfld/core.hpp"

namespace {

using namespace mcfld;

// The original MCFLD verification problems use a one-metre cube and SI
// coefficients. Keep the same optical depths and flight times in CGS.
constexpr auto metre = make<Length>(100.);
constexpr auto speed = make<Velocity>(100.);
constexpr auto rho = make<Density>(1.e-3);
constexpr auto opacity = make<MassOpacity>(10.);
constexpr auto energyDensity = make<EnergyDensity>(10.);
constexpr auto joule = make<Energy>(1.e7);

Config benchmark(int nx, double c = 1.) {
    Config config;
    config.nx = nx;
    config.ny = config.nz = 1;
    config.length = metre;
    config.lightSpeed = c * speed;
    config.radiationConstant = make<RadiationConstant>(10.);
    config.cv = make<SpecificHeat>(1.e4);
    config.materialOpacity.model = OpacityModel::prescribed;
    config.boundary = Boundary::reflecting;
    config.mode = RadiationMode::hybrid;
    config.hydro = false;
    config.linearTolerance = 1.e-13;
    config.couplingTolerance = 1.e-11;
    return config;
}

void setCell(Grid& grid, std::size_t i, double radiation, double absorption, double scattering,
    double density = 1.) {
    auto const thermal = density * energyDensity;
    grid.gas[i] = {density * rho, {}, thermal, thermal};
    grid.radiation[i] = radiation * energyDensity;
    grid.kappaAbsorption[i] = absorption * opacity;
    grid.kappaScattering[i] = scattering * opacity;
}

TEST(Mcfld, VolumeSamplerKeepsFaceOrderAcrossRepeatedDraws) {
    using namespace cut_cell;
    auto const unit = make<Length>(1.);
    auto const cube = box(Position{}, Position{unit, unit, unit});
    VolumeSampler const sampler(cube);

    // The cube has twelve equal-volume tetrahedra. Select each one from
    // its interval interior and recover the three face vertices in order.
    for (std::size_t i = 0; i < 12; ++i) {
        auto const &face = cube.faces[i / 2].vertices;
        double const q = (i + .5) / 12.;
        auto const a = sampler.draw({q, 0., 1., 1.});
        auto const b = sampler.draw({q, 0., 0., 1.});
        auto const c = sampler.draw({q, 0., 0., 0.});
        for (std::size_t d = 0; d < 3; ++d) {
            EXPECT_DOUBLE_EQ(a[d].value(), face[0][d].value());
            EXPECT_DOUBLE_EQ(b[d].value(), face[1 + i % 2][d].value());
            EXPECT_DOUBLE_EQ(c[d].value(), face[2 + i % 2][d].value());
        }
    }

    // Truncating a corner grows the face fan beyond a box. Interleave
    // both regions, including the last interval and a repeated draw.
    auto const clipped = clip(cube, Plane({1., 1., 1.}, .125 * unit));
    VolumeSampler const cut(clipped);
    for (double q : {1., 0., .375, 1.}) {
        std::array<double, 4> const u{q, .875, .125, .375};
        auto const point = cut.draw(u);
        EXPECT_TRUE(contains(clipped, point));
        EXPECT_EQ(point, sampleVolume(clipped, u));
        EXPECT_EQ(sampler.draw(u), sampleVolume(cube, u));
    }
    EXPECT_THROW(sampleVolume(cube, {-.5, 0., 0., 0.}), std::invalid_argument);
    EXPECT_THROW(sampleVolume(Polyhedron{}, {0., 0., 0., 0.}), std::invalid_argument);
}

TEST(Mcfld, IncomingPacketKeepsItsEventBudget) {
    auto c = benchmark(1);
    c.mode = RadiationMode::imc;
    Grid grid(c);
    setCell(grid, 0, 1., 0., 0.);
    Time const dt = make<Time>(.01);
    std::vector<Packet> packets{{grid.center(0), {1., 0., 0.}, joule, 0, 123, dt}};
    std::vector<Ticket> tickets{{37, 999999}};
    auto trace = [&] {
        tracePackets(grid, c, DiffusionFaces(1), packets, dt, {1.},
            std::vector<VelocityVector>(1), 1, &tickets);
    };
    trace();
    ASSERT_EQ(packets.size(), 1u);
    ASSERT_EQ(tickets.size(), 1u);
    EXPECT_EQ(tickets[0].index, 37u);
    EXPECT_EQ(tickets[0].events, 1000000u);
    packets[0].remaining = dt;
    try {
        trace();
        FAIL() << "Incoming packet exceeded the event limit";
    } catch (radiation_detail::RetryRadiationStep const& error) {
        std::string const message = error.what();
        EXPECT_TRUE(message.starts_with("packet exceeded 1 million events"));
#ifndef NDEBUG
        EXPECT_NE(message.find("Last event:"), std::string::npos);
#endif
    }
}

TEST(Mcfld, StandaloneHydroChecksItsOwnInputs) {
    auto c = benchmark(1);
    c.hydro = true;
    Grid grid(c);
    setCell(grid, 0, 1., 0., 0.);
    Diagnostics diagnostics;
    grid.gas[0].density = Density{};
    EXPECT_THROW(hydroStep(grid, c, make<Time>(.001), diagnostics), std::runtime_error);
    EXPECT_THROW(hydroTimeStep(grid, c), std::runtime_error);
}

TEST(Mcfld, VacuumPacketsWrapOrEscape) {
    auto config = benchmark(5, 10.);
    config.ny = 2;
    config.mode = RadiationMode::imc;
    config.packetsPerCell = 16;
    for (auto const boundary : {Boundary::periodic, Boundary::outflow}) {
        config.boundary = boundary;
        Grid grid(config);
        for (std::size_t i = 0; i < grid.size(); ++i) {
            setCell(grid, i, 1., 0., 0.);
        }
        Radiation radiation(config);
        radiation.initialize(grid);
        auto const initial = radiation.packets();
        ASSERT_EQ(initial.size(), grid.size() * config.packetsPerCell);
        Diagnostics diagnostics;
        auto const dt = make<Time>(boundary == Boundary::periodic ? .173 : .3);
        radiation.step(grid, dt, diagnostics);
        EXPECT_NEAR((totalEnergy(grid) + diagnostics.escapedRadiation) / joule, 2., 2.e-13);
        if (boundary == Boundary::outflow) {
            EXPECT_TRUE(radiation.packets().empty());
            EXPECT_NEAR(diagnostics.escapedRadiation / joule, 1., 2.e-13);
            continue;
        }
        ASSERT_EQ(radiation.packets().size(), initial.size());
        for (std::size_t i = 0; i < initial.size(); ++i) {
            auto const& packet = radiation.packets()[i];
            EXPECT_EQ(packet.energy.value(), initial[i].energy.value());
            for (int d = 0; d < 3; ++d) {
                double const position =
                    (initial[i].position[d] + config.lightSpeed * dt * initial[i].direction[d]) /
                    metre;
                EXPECT_NEAR(packet.position[d] / metre, position - std::floor(position), 2.e-13);
            }
        }
    }
}

TEST(Mcfld, CenteredFleckExchangeAndEquilibrium) {
    auto config = benchmark(1, 10.);
    config.mode = RadiationMode::diffusion;
    for (double const initial : {4., 1.}) {
        Grid grid(config);
        setCell(grid, 0, initial, 20., 0.);
        Radiation radiation(config);
        radiation.initialize(grid);
        Diagnostics diagnostics;
        radiation.step(grid, make<Time>(.1), diagnostics);
        // c sigma_a dt = 20, beta = 4, alpha = 1/2.
        double const absorption = 20. / 41.;
        double const expected =
            ((1. - .5 * absorption) * initial + absorption) / (1. + .5 * absorption);
        EXPECT_NEAR(grid.radiation[0] / energyDensity, expected, 1.e-12);
        EXPECT_NEAR(grid.gas[0].energy / energyDensity, initial + 1. - expected, 1.e-12);
        EXPECT_TRUE(radiation.packets().empty());
    }
}

TEST(Mcfld, KineticEnergyRange) {
    Conserved g{};
    // v_x = 1/4, specific internal energy = 1. Deliberately supply a
    // different advected value to detect spurious dual-energy fallback.
    for (double const density : {0x1p540, 0x1p-540, 1.}) {
        g.density = make<Density>(density);
        g.momentum[0] = make<MomentumDensity>(density / 4.);
        g.energy = make<EnergyDensity>(density + density / 32.);
        g.thermalEnergy = make<EnergyDensity>(density / 2.);
        EXPECT_EQ(internalEnergy(g).value(), density);
        g.thermalEnergy = EnergyDensity{};
        EXPECT_EQ(internalEnergy(g).value(), density);
    }
    // Each square fits, but their sum does not.
    g.density = make<Density>(0x1p514);
    g.momentum.fill(make<MomentumDensity>(1.5 * 0x1p511));
    g.energy = make<EnergyDensity>(0x1p514 + 27. * 0x1p505);
    EXPECT_EQ(internalEnergy(g).value(), 0x1p514);

    g.density = make<Density>(1.);
    g.momentum = {make<MomentumDensity>(2.), {}, {}};
    g.energy = make<EnergyDensity>(2.001);
    g.thermalEnergy = make<EnergyDensity>(.0008);
    EXPECT_EQ(internalEnergy(g), g.thermalEnergy);
    g.energy = make<EnergyDensity>(3.);
    g.thermalEnergy = make<EnergyDensity>(-1.);
    EXPECT_EQ(internalEnergy(g), g.thermalEnergy);
}

TEST(Mcfld, UniformDiffusionRange) {
    auto c = benchmark(2);
    c.mode = RadiationMode::diffusion;
    c.length = make<Length>(.02);
    c.lightSpeed = make<Velocity>(1.);
    // With dx=.01 and dt=3*sigma*dx^2, the centered difference mode
    // damps to zero in one step. Either sigma+sigma or 3*sigma can overflow.
    for (double const sigma : {1.e308, 8.e307}) {
        Grid grid(c);
        for (std::size_t i = 0; i < grid.size(); ++i) {
            grid.gas[i] = {make<Density>(1.), {}, energyDensity, energyDensity};
            grid.kappaScattering[i] = make<MassOpacity>(sigma);
        }
        grid.radiation[0] = energyDensity;
        validateState(grid, c);
        Radiation radiation(c);
        radiation.initialize(grid);
        Diagnostics diag;
        radiation.step(grid, make<Time>(3.e-4 * sigma), diag);
        EXPECT_EQ(diag.radiationRetries, 0);
        for (auto const& e : grid.radiation)
            EXPECT_NEAR(e / energyDensity, .5, 2.e-12);
    }
}

TEST(Mcfld, HarmonicFaceDiffusionIntoDarkCell) {
    auto config = benchmark(2);
    config.mode = RadiationMode::diffusion;
    Grid grid(config);
    setCell(grid, 0, 4., 0., 3., 2.);
    setCell(grid, 1, 0., 0., 18., 3.);
    Radiation radiation(config);
    radiation.initialize(grid);
    auto const gas = grid.gas;
    Diagnostics diagnostics;
    radiation.step(grid, make<Time>(5.), diagnostics);
    // D_left = 1/18 and D_right = 1/162 m^2/s. The difference mode
    // decays at 2 D_harmonic / dx^2, with dx = 1/2 m.
    double const rate = 2. / (90. * .5 * .5);
    double const damping = (1. - 2.5 * rate) / (1. + 2.5 * rate);
    EXPECT_NEAR(grid.radiation[0] / energyDensity, 2. + 2. * damping, 2.e-12);
    EXPECT_NEAR(grid.radiation[1] / energyDensity, 2. - 2. * damping, 2.e-12);
    EXPECT_TRUE(grid.gas == gas);
    EXPECT_EQ(diagnostics.radiationRetries, 0);
}

TEST(Mcfld, StiffAbsorptionResolvesTinyBackwardEulerEndpoint) {
    auto config = benchmark(1);
    config.mode = RadiationMode::diffusion;
    config.radiationConstant *= 1.e-30;
    Grid grid(config);
    setCell(grid, 0, 1., 1.e14, 0.);
    Radiation radiation(config);
    radiation.initialize(grid);
    Diagnostics diagnostics;
    radiation.step(grid, make<Time>(1.), diagnostics);
    double const absorption = 1.e14 / (1. + 4.e-16);
    double const rhs = 1. + absorption * 1.e-30;
    double const endpoint = grid.radiation[0] / energyDensity;
    EXPECT_EQ(diagnostics.stiffRadiationSteps, 1u);
    EXPECT_EQ(diagnostics.radiationRetries, 1);
    EXPECT_EQ(diagnostics.radiationSubsteps, 1);
    EXPECT_GT(endpoint, 0.);
    EXPECT_NEAR((1. + absorption) * endpoint / rhs, 1., 2. * config.linearTolerance);
    EXPECT_NEAR(totalEnergy(grid) / joule, 2., 2.e-13);
}

TEST(Mcfld, RetriedLeakageCountsOnlyAcceptedEscape) {
    auto config = benchmark(1);
    config.mode = RadiationMode::diffusion;
    config.boundary = Boundary::outflow;
    Grid grid(config);
    setCell(grid, 0, 1., 0., 6.);
    Radiation radiation(config);
    radiation.initialize(grid);
    Diagnostics diagnostics;
    radiation.step(grid, make<Time>(8.), diagnostics);
    EXPECT_GT(diagnostics.radiationRetries, 0);
    EXPECT_GT(diagnostics.radiationSubsteps, 1);
    EXPECT_GT(grid.radiation[0].value(), 0.);
    EXPECT_GT(diagnostics.escapedRadiation.value(), 0.);
    EXPECT_NEAR((totalEnergy(grid) + diagnostics.escapedRadiation) / joule, 2., 2.e-11);
}

TEST(Mcfld, HybridSlabConservesPacketAndDiffusionEnergy) {
    auto config = benchmark(8, 10.);
    config.ny = config.nz = 2;
    config.packetsPerCell = 64;
    config.seed = 9371;
    config.linearTolerance = 1.e-12;
    config.couplingTolerance = 1.e-9;
    Grid grid(config);
    for (std::size_t i = 0; i < grid.size(); ++i) {
        bool const thick = grid.coordinates(i)[0] >= 4;
        setCell(grid, i, thick ? .5 : 1., 0., thick ? 64. : .05);
    }
    Radiation radiation(config);
    radiation.initialize(grid);
    auto const gas = grid.gas;
    Diagnostics diagnostics;
    for (int step = 0; step < 6; ++step) {
        radiation.step(grid, make<Time>(.01), diagnostics);
        std::vector<Energy> census(grid.size());
        for (auto const& packet : radiation.packets()) {
            ASSERT_LT(packet.cell, grid.size());
            ASSERT_FALSE(grid.diffusion[packet.cell]);
            census[packet.cell] += packet.energy;
        }
        Energy represented{};
        for (std::size_t i = 0; i < grid.size(); ++i) {
            auto const field = grid.radiation[i] * grid.volume;
            if (!grid.diffusion[i]) {
                EXPECT_NEAR((census[i] - field) / joule, 0., 2.e-13);
            }
            represented += grid.diffusion[i] ? field : census[i];
        }
        EXPECT_NEAR(represented / joule, .75, 2.e-10);
        EXPECT_TRUE(grid.gas == gas);
    }
    EXPECT_GT(diagnostics.mcToDiffusion.value(), 0.);
    EXPECT_GT(diagnostics.diffusionToMc.value(), 0.);
    EXPECT_EQ(diagnostics.escapedRadiation.value(), 0.);
}

void checkTimedLeakage(bool p1) {
    auto config = benchmark(2);
    config.p1Interface = p1;
    config.packetsPerCell = 1;
    config.seed = 24;    // The initial ray reaches the internal x face first at t ~ 0.02783 s.
    for (double const remaining : {0., .04, .12}) {
        Grid grid(config);
        setCell(grid, 0, 1., 0., 0.);
        setCell(grid, 1, 0., 0., 6.);
        Radiation radiation(config);
        radiation.initialize(grid);
        ASSERT_EQ(radiation.packets().size(), 1u);
        auto const& ray = radiation.packets().front();
        ASSERT_GT(ray.direction[0], 0.);
        auto const arrival = (grid.h[0] - ray.position[0]) / (config.lightSpeed * ray.direction[0]);
        auto const dt = arrival + make<Time>(remaining);
        Diagnostics diagnostics;
        radiation.step(grid, dt, diagnostics);
        // Optical depth 3 gives p = 8/13 and q/dx = 4/13 per second.
        // No escaped or reflected ray can return during these intervals.
        double const accepted = .5 * 8. / 13.;
        double const rate = 4. / 13.;
        double const leaked = accepted * rate * remaining / (1. + .5 * rate * dt.value());
        // P1 tallies the entire incident ray and emits the return current
        // with the source. The net transfer retains the arrival-time moment.
        if (p1 && remaining == 0.) {
            ASSERT_EQ(radiation.packets().size(), 1u);
            EXPECT_NEAR(radiation.packets().front().position[0] / grid.h[0], 1., 1.e-14);
        }
        double const returned = p1 ? .5 - accepted : 0.;
        EXPECT_NEAR(diagnostics.mcToDiffusion / joule, accepted + returned, 2.e-12);
        EXPECT_NEAR(diagnostics.diffusionToMc / joule, leaked + returned, 2.e-12);
        EXPECT_NEAR(grid.radiation[1] * grid.volume / joule, accepted - leaked, 2.e-11);
        EXPECT_NEAR(totalEnergy(grid) / joule, 1.5, 2.e-11);
    }
}

TEST(Mcfld, LeakageUsesTimeRemainingAfterPacketArrival) {
    checkTimedLeakage(false);
}

TEST(Mcfld, P1LeakageUsesTimeRemainingAfterPacketArrival) {
    checkTimedLeakage(true);
}

void checkMovingHybrid(bool p1) {
    auto config = benchmark(4);
    config.p1Interface = p1;
    config.boundary = Boundary::periodic;
    config.hydro = true;
    config.packetsPerCell = 256;
    config.linearTolerance = 1.e-11;
    config.couplingTolerance = 1.e-8;
    Grid grid(config);
    Vec3 const velocity{.03, -.02, .015};
    for (std::size_t i = 0; i < grid.size(); ++i) {
        setCell(grid, i, .05, 0., i < 2 ? 16. : 0.);
        auto& gas = grid.gas[i];
        gas.energy = gas.thermalEnergy = 2. * energyDensity;
        for (int d = 0; d < 3; ++d) {
            auto const u = velocity[d] * speed;
            gas.momentum[d] = rho * u;
            gas.energy += .5 * rho * u * u;
        }
    }
    Radiation radiation(config);
    radiation.initialize(grid);
    auto momentum = [&]() {
        MomentumVector result{};
        for (int d = 0; d < 3; ++d) {
            for (auto const& gas : grid.gas) {
                result[d] += grid.volume * gas.momentum[d];
            }
            for (auto const& packet : radiation.packets()) {
                result[d] += packet.energy * packet.direction[d] / config.lightSpeed;
            }
        }
        return result;
    };
    auto const initialMomentum = momentum();
    auto const initialEnergy = totalEnergy(grid);
    Diagnostics diagnostics;
    for (int step = 0; step < 3; ++step) {
        advanceStep(grid, radiation, config, make<Time>(.002), diagnostics);
    }
    auto const finalMomentum = momentum();
    for (int d = 0; d < 3; ++d) {
        EXPECT_NEAR((finalMomentum[d] - initialMomentum[d]) * speed / joule, 0., 3.e-12);
    }
    EXPECT_NEAR((totalEnergy(grid) - initialEnergy) / joule, 0., 5.e-12);
    EXPECT_EQ(diagnostics.externalWork.value(), 0.);
}

TEST(Mcfld, MovingHybridCouplesGasAndPacketMomentum) {
    checkMovingHybrid(false);
}

TEST(Mcfld, P1MovingHybridCouplesGasAndPacketMomentum) {
    checkMovingHybrid(true);
}

void checkEmbeddedPlane(bool p1, double threshold = 12.) {
    auto config = benchmark(5, 10.);
    config.p1Interface = p1;
    config.problem = "sphere";
    config.sphereLuminosity = Power{};
    config.length = 5. * metre;
    config.subcellInterface = true;
    config.diffusionThreshold = threshold;
    config.packetsPerCell = 16;
    config.materialOpacity.model = OpacityModel::kramers;
    config.materialOpacity.kramersCoefficient = KramersCoefficient{};
    config.materialOpacity.scattering = opacity;
    Grid grid(config);
    for (std::size_t i = 0; i < grid.size(); ++i) {
        double const x = grid.center(i)[0] / metre;
        setCell(grid, i, 0., 0., 1., 12. + 4. * x);
    }
    Radiation radiation(config);
    radiation.initialize(grid);
    if (!p1 && threshold > 12.) {
        EXPECT_FALSE(grid.diffusion[2]);
        return;
    }
    double const fraction = .5 - (threshold - 12.) / 4.;
    ASSERT_TRUE(grid.diffusionRegion[2].cut);
    EXPECT_NEAR(diffusionFraction(grid, 2), fraction, 2.e-14);
    EXPECT_NEAR(grid.radiation[2] / energyDensity, 1., 2.e-14);
    EXPECT_NEAR(radiationEnergyAverage(grid, 2) / energyDensity, fraction, 2.e-14);
    ASSERT_TRUE(radiation.packets().empty());

    auto const initial = totalEnergy(grid);
    Diagnostics diagnostics;
    radiation.step(grid, make<Time>(1.e-5), diagnostics);
    bool sameCell = false;
    for (auto const& packet : radiation.packets()) {
        ASSERT_LT(packet.cell, grid.size());
        EXPECT_FALSE(containsDiffusion(grid, packet.cell, packet.position));
        sameCell = sameCell || packet.cell == 2;
    }
    EXPECT_TRUE(sameCell);
    EXPECT_GT(diagnostics.diffusionToMc.value(), 0.);
    EXPECT_NEAR((totalEnergy(grid) + diagnostics.externalWork - initial) / joule, 0., 2.e-10);
}

TEST(Mcfld, EmbeddedPlaneLeaksIntoSameCellStreamingFragment) {
    checkEmbeddedPlane(false);
}

TEST(Mcfld, P1EmbeddedPlaneLeaksIntoSameCellStreamingFragment) {
    checkEmbeddedPlane(true);
}

TEST(Mcfld, ThinFragmentCanEmitWithoutAPacketSplit) {
    // Five percent of one cell, centroid-to-interface depth about .346.
    checkEmbeddedPlane(false, 13.8);
    checkEmbeddedPlane(true, 13.8);
}

TEST(Mcfld, P1MidpointSlabMatchesSplitCurrentWithoutReflection) {
    for (bool const p1 : {false, true}) {
        SCOPED_TRACE(p1);
        auto c = benchmark(2);
        c.p1Interface = p1;
        c.packetsPerCell = 1;
        c.seed = 24;
        Grid grid(c);
        setCell(grid, 0, .01, 0., 0.);
        setCell(grid, 1, 1., 0., 6.);
        Radiation radiation(c);
        radiation.initialize(grid);
        auto const initial = totalEnergy(grid);
        auto const gas = grid.gas;
        ASSERT_EQ(radiation.packets().size(), 1u);
        auto const ray = radiation.packets().front();
        ASSERT_GT(ray.direction[0], 0.);
        auto const dt = 2. * (grid.h[0] - ray.position[0]) / (c.lightSpeed * ray.direction[0]);
        ASSERT_LT(c.lightSpeed * dt, grid.h[0]);
        Diagnostics d;
        radiation.step(grid, dt, d);
        ASSERT_EQ(d.radiationRetries, 0);
        // tau_cell=3, p=8/13, q/dx=4/13 per second. The incident packet
        // reaches the face halfway through the centered step.
        double const incident = ray.energy / joule;
        double const accepted = incident * 8. / 13.;
        double const rate = dt.value() * 4. / 13.;
        double const emitted = rate * (.5 + .5 * accepted) / (1. + .5 * rate);
        double const net = accepted - emitted;
        double const converted = p1 ? incident : accepted;
        EXPECT_NEAR(d.mcToDiffusion / joule, converted, 2.e-12);
        EXPECT_NEAR(d.diffusionToMc / joule, converted - net, 2.e-12);
        EXPECT_NEAR(grid.radiation[1] * grid.volume / joule, .5 + net, 2.e-12);
        EXPECT_NEAR((totalEnergy(grid) - initial) / joule, 0., 2.e-12);
        EXPECT_TRUE(grid.gas == gas);
        // Only the split mode retains the incident ray in addition to the new packet.
        ASSERT_EQ(radiation.packets().size(), p1 ? 1u : 2u);
        if (p1) {
            EXPECT_NEAR(radiation.packets()[0].energy / joule, incident - net, 2.e-12);
        }
    }
}

TEST(Mcfld, P1OutgoingVacuumHalfRangeMoments) {
    for (bool const p1 : {false, true}) {
        SCOPED_TRACE(p1);
        auto c = benchmark(2);
        c.p1Interface = p1;
        c.packetsPerCell = 8192;
        Grid grid(c);
        setCell(grid, 0, 0., 0., 0.);
        setCell(grid, 1, 1., 0., 6.);
        Radiation radiation(c);
        radiation.initialize(grid);
        Diagnostics d;
        radiation.step(grid, make<Time>(.05), d);
        ASSERT_EQ(radiation.packets().size(), c.packetsPerCell);
        double first = 0., second = 0.;
        for (auto const& packet : radiation.packets()) {
            double const mu = -packet.direction[0];
            ASSERT_GT(mu, 0.);
            first += mu;
            second += mu * mu;
        }
        // Vacuum gives F_n=cE_face/2. The outgoing current PDF is
        // mu + 1.5 mu^2 for P1 and 2 mu for the legacy isotropic source.
        EXPECT_NEAR(first / c.packetsPerCell, p1 ? 17. / 24. : 2. / 3., .015);
        EXPECT_NEAR(second / c.packetsPerCell, p1 ? .55 : .5, .017);
        EXPECT_EQ(d.mcToDiffusion, Energy{});
        EXPECT_NEAR(totalEnergy(grid) / joule, 1.5, 2.e-11);
    }
}

TEST(Mcfld, P1LeavesStreamingToStreamingCrossingUnchanged) {
    auto c = benchmark(2);
    c.p1Interface = true;
    c.packetsPerCell = 1;
    c.seed = 24;
    Grid grid(c);
    setCell(grid, 0, 1., 0., 0.);
    setCell(grid, 1, 0., 0., 0.);
    Radiation radiation(c);
    radiation.initialize(grid);
    ASSERT_EQ(radiation.packets().size(), 1u);
    auto const ray = radiation.packets().front();
    Diagnostics d;
    radiation.step(grid, make<Time>(.04), d);
    ASSERT_EQ(radiation.packets().size(), 1u);
    auto const& after = radiation.packets().front();
    EXPECT_EQ(after.cell, 1u);
    EXPECT_EQ(after.energy, ray.energy);
    EXPECT_EQ(after.randomState, ray.randomState);
    EXPECT_EQ(after.direction[0], ray.direction[0]);
    EXPECT_EQ(d.mcToDiffusion, Energy{});
    EXPECT_EQ(d.diffusionToMc, Energy{});
}

TEST(Mcfld, P1ThinFaceBalancesAndRejectsNegativeIntensity) {
    P1Currents currents;
    auto const key = P1Currents::face(0, 0, 1, 1);
    auto& record = currents.entries[key];
    record.previous = joule;
    record.previousMoment = .5 * joule;
    Energy incident{};
    double arrival = 0.;
    // At equilibrium q E = p J_in even when p > 1.
    auto const outward = currents.outgoing(key, 1.5 * joule, 1.5, incident, arrival);
    EXPECT_EQ(outward, joule);
    P1Emission const equilibrium(0, outward, incident, 1.5 * joule, arrival, {}, speed,
        Vec3{1., 0., 0.});
    EXPECT_DOUBLE_EQ(equilibrium.radial(.25), .25);
    EXPECT_DOUBLE_EQ(equilibrium.remaining(.75), .75);
    EXPECT_THROW(currents.outgoing(key, .4 * joule, 1.5, incident, arrival), KineticFace);
    // Even a positive outgoing current can require negative intensity at mu=1.
    EXPECT_THROW(P1Emission(0, .1 * joule, joule, .1 * joule, .5, {}, speed,
        (Vec3{1., 0., 0.})), KineticFace);
}

TEST(Mcfld, P1InadmissibleCurrentRestoresTheIncidentHistory) {
    auto c = benchmark(2);
    c.p1Interface = true;
    c.packetsPerCell = 1;
    c.seed = 24;
    Grid grid(c);
    setCell(grid, 0, 1., 0., 0.);
    setCell(grid, 1, 0., 0., 6.);
    // The empty reservoir moves away at c/2. For an endpoint arrival,
    // p > 1 and Q = 0, so the computed outgoing current is negative.
    auto const u = .5 * speed;
    grid.gas[1].momentum[0] = rho * u;
    grid.gas[1].energy += .5 * rho * u * u;
    Radiation radiation(c);
    radiation.initialize(grid);
    ASSERT_TRUE(grid.diffusion[1]);
    ASSERT_EQ(radiation.packets().size(), 1u);
    auto const ray = radiation.packets().front();
    auto const initial = totalEnergy(grid);
    auto const dt = (grid.h[0] - ray.position[0]) / (c.lightSpeed * ray.direction[0]);
    Diagnostics d;
    radiation.step(grid, dt, d);
    EXPECT_FALSE(grid.diffusion[1]);
    EXPECT_EQ(d.interfaceFallbackCells, 1u);
    EXPECT_EQ(d.mcToDiffusion, Energy{});
    EXPECT_EQ(d.diffusionToMc, Energy{});
    ASSERT_EQ(radiation.packets().size(), 1u);
    EXPECT_EQ(radiation.packets().front().energy, ray.energy);
    EXPECT_NEAR((totalEnergy(grid) - initial) / joule, 0., 2.e-12);
}

TEST(Mcfld, P1AndSplitCpuPulseEnergyBudgets) {
    for (bool const p1 : {false, true}) {
        Config c;
        c.nx = c.ny = c.nz = 4;
        c.p1Interface = p1;
        Grid grid(c);
        initializeProblem(grid, c);
        Radiation radiation(c);
        Diagnostics d;
        radiation.initialize(grid, &d);
        auto const initial = totalEnergy(grid);
        for (int step = 0; step < 2; ++step)
            advanceStep(grid, radiation, c, .02 * (c.length / c.lightSpeed), d);
        EXPECT_GT(d.mcToDiffusion.value(), 0.);
        EXPECT_GT(d.diffusionToMc.value(), 0.);
        EXPECT_NEAR((totalEnergy(grid) - initial) / initial, 0., 1.e-12);
        auto const prefix = std::string(p1 ? "p1_" : "split_");
        RecordProperty(prefix + "packets", int(radiation.packets().size()));
        RecordProperty(prefix + "crossings", int(d.crossings));
        RecordProperty(prefix + "incoming_erg", std::to_string(d.mcToDiffusion.value()));
        RecordProperty(prefix + "outgoing_erg", std::to_string(d.diffusionToMc.value()));
        RecordProperty(prefix + "net_erg",
            std::to_string((d.mcToDiffusion - d.diffusionToMc).value()));
    }
}

TEST(Mcfld, MatchesOriginalCpuInterface) {
    // Original MCFLD CPU benchmark, 100 cm cube, 4^3, 8 packets per cell,
    // seed 42, two dt=0.02 L/c steps. Compare transfers separately: the
    // material reservoir is much larger than the radiation pulse.
    Config c;
    c.nx = c.ny = c.nz = 4;
    Grid grid(c);
    initializeProblem(grid, c);
    Radiation radiation(c);
    Diagnostics d;
    radiation.initialize(grid, &d);
    for (int i = 0; i < 2; ++i) {
        advanceStep(grid, radiation, c, .02 * (c.length / c.lightSpeed), d);
    }
    Energy total{};
    for (size_t i = 0; i < grid.size(); ++i) {
        total += radiationEnergyAverage(grid, i) * grid.volume;
    }
    EXPECT_EQ(radiation.packets().size(), 1024u);
    EXPECT_EQ(d.crossings, 140u);
    EXPECT_NEAR(total.value(), 12464.031612708404, 2.e-8);
    EXPECT_NEAR(d.mcToDiffusion.value(), 9.8452082001110632, 1.e-10);
    EXPECT_NEAR(d.diffusionToMc.value(), .50258709946038516, 1.e-10);
}

TEST(Mcfld, ChangesRepresentationWithoutDoubleCounting) {
    auto c = benchmark(1);
    c.packetsPerCell = 16;
    Grid grid(c);
    setCell(grid, 0, 1., 0., 0.);
    Radiation radiation(c);
    radiation.initialize(grid);
    Diagnostics d;
    auto const energy = totalEnergy(grid);
    for (int pass = 0; pass < 2; ++pass) {
        grid.kappaScattering[0] = 4. * opacity;
        radiation.step(grid, make<Time>(.01), d);
        EXPECT_TRUE(grid.diffusion[0]);
        EXPECT_TRUE(radiation.packets().empty());
        EXPECT_NEAR(grid.radiation[0] / energyDensity, 1., 2.e-13);
        grid.kappaScattering[0] = MassOpacity{};
        radiation.step(grid, make<Time>(.01), d);
        EXPECT_FALSE(grid.diffusion[0]);
        EXPECT_EQ(radiation.packets().size(), c.packetsPerCell);
        EXPECT_NEAR((totalEnergy(grid) - energy) / joule, 0., 2.e-13);
    }
}

TEST(Mcfld, ExhaustedCouplingReportsOnlyFailedChecksAndRollsBack) {
    for (bool const p1 : {false, true}) {
        auto c = benchmark(2);
        c.p1Interface = p1;
        c.hydro = !p1;
        c.couplingIterations = 1;
        c.packetsPerCell = 1;
        c.seed = 24;
        Grid grid(c);
        // In P1 the ray hits the interior face and supplies a nonzero moment.
        // With absorption and hydro the emitted packets cause recoil before
        // the ray reaches the face, so only the frame fails on the last retry.
        setCell(grid, 0, 1., p1 ? 0. : .1, 0.);
        setCell(grid, 1, 0., 0., 6.);
        Radiation radiation(c);
        radiation.initialize(grid);
        auto const field = grid.radiation;
        auto const gas = grid.gas;
        Diagnostics d;
        d.couplingIterations = 17;
        try {
            radiation.step(grid, make<Time>(.04), d);
            FAIL() << "Accepted an unconverged replay";
        } catch (std::runtime_error const& error) {
            std::string const message = error.what();
            EXPECT_TRUE(message.starts_with("radiation subdivision limit reached: "
                "MC-diffusion source iteration failed to converge after 1 pass")) << message;
            EXPECT_EQ(message.contains("[P1 face currents]"), p1) << message;
            EXPECT_EQ(message.contains("[diffusion cell moment]"), p1) << message;
            EXPECT_EQ(message.contains("[material frame velocity]"), !p1) << message;
            EXPECT_TRUE(message.contains("12/12 halvings")) << message;
        }
        EXPECT_EQ(d.couplingIterations, 17);
        EXPECT_TRUE(grid.radiation == field);
        EXPECT_TRUE(grid.gas == gas);
    }
}

TEST(Mcfld, FailedStepRestoresFieldsAndDiagnostics) {
    auto c = benchmark(2);
    c.mode = RadiationMode::diffusion;
    Grid grid(c);
    setCell(grid, 0, 1., 0., 12.);
    setCell(grid, 1, .5, 0., 12.);
    Radiation radiation(c);
    radiation.initialize(grid);
    Diagnostics d;
    d.radiationRetries = 17;
    // A zero extinction is illegal for forced diffusion. Reject the entire
    // transaction and preserve the state, including previous diagnostics.
    grid.kappaScattering[0] = MassOpacity{};
    auto const field = grid.radiation;
    auto const gas = grid.gas;
    EXPECT_THROW(radiation.step(grid, make<Time>(.5), d), std::runtime_error);
    EXPECT_EQ(d.radiationRetries, 17);
    EXPECT_TRUE(grid.radiation == field);
    EXPECT_TRUE(grid.gas == gas);
    grid.kappaScattering[0] = 12. * opacity;
    radiation.step(grid, make<Time>(.01), d);
    EXPECT_NEAR(totalEnergy(grid) / joule, 1.75, 2.e-13);
}

TEST(Mcfld, RejectsMismatchedGridAndRollsBackPacketOverflow) {
    auto c = benchmark(2);
    c.maxPackets = 2 * c.packetsPerCell;
    Grid grid(c);
    setCell(grid, 0, 1., .01, 0.);
    setCell(grid, 1, 1., .01, 0.);
    Radiation radiation(c);
    radiation.initialize(grid);
    auto const before = radiation.packets();
    ASSERT_EQ(before.size(), c.maxPackets);
    Diagnostics d;
    auto const initial = totalEnergy(grid);
    EXPECT_THROW(radiation.step(grid, make<Time>(.1), d), std::length_error);
    EXPECT_EQ(totalEnergy(grid).value(), initial.value());
    ASSERT_EQ(radiation.packets().size(), before.size());
    for (size_t i = 0; i < before.size(); ++i) {
        EXPECT_EQ(radiation.packets()[i].randomState, before[i].randomState);
        EXPECT_EQ(radiation.packets()[i].energy.value(), before[i].energy.value());
        EXPECT_EQ(radiation.packets()[i].remaining.value(), before[i].remaining.value());
    }
    Grid smaller(benchmark(1));
    EXPECT_THROW(radiation.updateCensus(smaller), std::invalid_argument);
    EXPECT_THROW(radiation.step(smaller, make<Time>(.1), d), std::invalid_argument);
    c.problem = "sphere";
    Grid shifted(c);
    EXPECT_THROW(radiation.initialize(shifted), std::invalid_argument);
}

}    // namespace
