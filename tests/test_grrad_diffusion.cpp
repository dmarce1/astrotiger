#include <array>
#include <cmath>
#include <numbers>
#include <random>
#include <stdexcept>

#include <gtest/gtest.h>

#include "grrad_diffusion.hpp"
#include "kerr_schild.hpp"

namespace {
using namespace grrad;

Frame flat() {
    return Frame(fo_ccz4::AdmData{});
}

TEST(GrRadDiffusion, TolmanEquilibriumAndProperGradient) {
    fo_ccz4::AdmData adm{};
    adm.lapse = .5;
    adm.dLapse = {.125, 0, 0};
    adm.spatial[0] = 4;
    Frame const frame(adm);
    auto gradient = stationaryGradient(frame, {-3, 0, 0});
    auto const equilibrium = diffusion(frame, 3, {}, gradient, 1);
    EXPECT_NEAR(dot(equilibrium.flux, equilibrium.flux), 0, 1.e-28);
    EXPECT_NEAR(equilibrium.pressure[0][0], 1, 1.e-14);
    gradient.spatial[0] = 0;
    auto const ordinary = diffusion(frame, 3, {}, gradient, 2, false);
    EXPECT_NEAR(ordinary.flux[0], -.25, 1.e-14);
    EXPECT_NEAR(frame.flux(ordinary, 0)[0], -.125, 1.e-14);
    EXPECT_THROW(diffusion(frame, 3, {}, gradient, 0, false), std::domain_error);
}

TEST(GrRadDiffusion, TransparentLimitAndPressureTrace) {
    Frame const frame = flat();
    DiffusionGradient const gradient{{3, -4, 0}};
    for (double const opacity : {0., .1, 1., 10., 1.e12}) {
        auto const m = diffusion(frame, 2, {}, gradient, opacity);
        EXPECT_LE(dot(m.flux, m.flux), 4 + 1.e-14);
        EXPECT_NEAR(m.pressure[0][0] + m.pressure[1][1] + m.pressure[2][2], 2, 1.e-14);
        EXPECT_LE(m.flux[1] * m.flux[1], m.energy * m.pressure[1][1] + 1.e-14);
    }
    auto const beam = diffusion(frame, 2, {}, gradient, 0);
    EXPECT_NEAR(beam.flux[0], -1.2, 1.e-14);
    EXPECT_NEAR(beam.flux[1], 1.6, 1.e-14);
    EXPECT_NEAR(beam.pressure[0][1], -.96, 1.e-14);
    EXPECT_THROW(diffusion(frame, 2, {1, 0, 0}, gradient, 1), std::domain_error);
    EXPECT_THROW(diffusion(frame, 2, {}, gradient, -1), std::domain_error);
}

TEST(GrRadDiffusion, TemporalDerivativeAndAccelerationAreProjectedInFluidFrame) {
    Vec const v{.6, 0, 0};
    Frame const frame = flat();
    DiffusionGradient const gradient{{1, 0, 0}, 2, {0, .125, 0}};
    auto const m = diffusion(frame, 2, v, gradient, 2, false);
    auto const rest = boost(m, Vec{-.6, 0, 0});
    EXPECT_NEAR(rest.energy, 2, 1.e-13);
    EXPECT_NEAR(rest.flux[0], -2.75 / 6, 1.e-13);
    EXPECT_NEAR(rest.flux[1], -1. / 6, 1.e-13);
    Mat expansion{};
    expansion[1][1] = .3;
    auto const balance = diffusionBalance(frame, m, v, gradient.acceleration, expansion);
    EXPECT_NEAR(balance.density, 1.25 * (2 - .6 * 2.75 / 6), 1.e-13);
    EXPECT_NEAR(balance.flux[0], 1.25 * (1.2 - 2.75 / 6), 1.e-13);
    EXPECT_NEAR(balance.work, .125 / 6 - .2, 1.e-13);
}

TEST(GrRadDiffusion, FiniteVolumeConservationAndStiffEmission) {
    Frame const frame = flat();
    Vec const v{0, .6, 0};
    auto const left = diffusionBalance(frame, diffusion(frame, 2, v, {}, 2), v, {}, {});
    auto const right = diffusionBalance(frame, diffusion(frame, 1, v, {}, 2), v, {}, {});
    auto const face = diffusion(frame, 1.5, v, DiffusionGradient{{-1, 0, 0}}, 2, false);
    double const flux = diffusionBalance(frame, face, v, {}, {}).flux[0];
    double const a = advanceDiffusion(left, flux, .1, frame, 1.25, 0, 0);
    double const b = advanceDiffusion(right, -flux, .1, frame, 1.25, 0, 0);
    EXPECT_NEAR(a + b, 3, 1.e-13);
    EXPECT_NEAR(a, 2 - .1 / (6 * 1.25), 1.e-13);
    EXPECT_NEAR(advanceDiffusion(left, 0, 1, frame, 1.25, 1.e15, 3), 3, 1.e-13);
    EXPECT_THROW(advanceDiffusion(right, 10, 1, frame, 1.25, 0, 0), std::domain_error);
}

TEST(GrRadPacket, CovariantGeodesicIncludesShiftAndSpatialGradient) {
    fo_ccz4::AdmData adm{};
    adm.lapse = .75;
    adm.dLapse[0] = .125;
    adm.shift[0] = -.1;
    adm.dShift[0][0] = -.25;
    adm.spatial[0] = 4;
    adm.dSpatial[0][0] = .5;
    Frame const frame(adm);
    Packet const packet{{}, {4, 0, 0}};
    auto const rates = packetRates(frame, packet, {.6, 0, 0});
    EXPECT_NEAR(rates.velocity[0], .475, 1.e-14);
    EXPECT_NEAR(rates.force[0], -.25 - 1 + .75 * .125, 1.e-14);
    EXPECT_NEAR(rates.path, .375, 1.e-14);
}

TEST(GrRadPacket, KillingEnergyAndSecondOrderRedshift) {
    auto metric = [](double, Vec const &x) {
        fo_ccz4::AdmData adm{};
        adm.lapse = 1 + x[0];
        adm.dLapse[0] = 1;
        return Frame(adm);
    };
    double previous = 1;
    for (int const steps : {16, 32, 64}) {
        Packet packet{{}, {1, 0, 0}};
        double const h = 1. / steps;
        for (int i = 0; i < steps; ++i) {
            auto const step = advancePacket(packet, metric, i * h, h, {}, 0, 0, 1, .5, .5);
            EXPECT_DOUBLE_EQ(step.elapsed, h);
            EXPECT_DOUBLE_EQ(step.deposited.energy, 0);
        }
        double const error = std::abs(packet.momentum[0] - std::exp(-1.));
        EXPECT_LT(error, previous / 3.8);
        previous = error;
        EXPECT_NEAR((1 + packet.position[0]) * packet.momentum[0], 1, .3 * h * h * h);
    }
}

TEST(GrRadPacket, AbsorptionAndScatteringInMovingMaterial) {
    Frame const frame = flat();
    auto metric = [&](double, Vec const &) { return frame; };
    Packet packet{{}, {1, 0, 0}};
    Vec const v{.6, 0, 0};
    auto const absorbed = advancePacket(packet, metric, 0, 1, v, 2, 0, 1, .5, 0);
    EXPECT_NEAR(absorbed.deposited.energy, 1 - std::exp(-1.), 1.e-14);
    EXPECT_NEAR(absorbed.deposited.momentum[0], absorbed.deposited.energy, 1.e-14);
    double const initial = packet.momentum[0];
    auto const collision = advancePacket(packet, metric, 1, 1, v, 0, 2, .3, .5, .5);
    EXPECT_TRUE(collision.scattered);
    EXPECT_NEAR(collision.elapsed, .3, 1.e-14);
    Force const after = packetMomentum(frame, packet);
    EXPECT_NEAR(after.energy - dot(v, after.momentum), .4 * initial, 1.e-14);
    EXPECT_NEAR(collision.deposited.energy, initial - after.energy, 1.e-14);
    EXPECT_NEAR(dot(v, collision.deposited.momentum), collision.deposited.energy, 1.e-14);
    EXPECT_NEAR(packet.position[0], 1.3, 1.e-14);
}

TEST(GrRadHybrid, UniformIsotropicInterfaceInBalance) {
    Frame const frame = flat();
    HybridFace const face(frame, 0, 1, {}, 4, 1);
    EXPECT_DOUBLE_EQ(face.acceptance(), .5);
    EXPECT_DOUBLE_EQ(face.leakage(), .125);
    double J = 2;
    Packet incident{{}, {-.125, 0, 0}}, outgoing{};
    auto const receive = face.admit(J, incident, .25, .5);
    EXPECT_NEAR(J, 2.0625, 1.e-14);
    EXPECT_NEAR(packetMomentum(frame, incident).energy, .0625, 1.e-14);
    EXPECT_GT(incident.momentum[0], 0);
    EXPECT_NEAR(receive.energy, 0, 1.e-14);
    auto const emit = face.release(J, outgoing, .25 * 2 / J, .25, .5);
    EXPECT_NEAR(packetMomentum(frame, outgoing).energy, .0625, 1.e-14);
    EXPECT_NEAR(emit.energy, 0, 1.e-14);
    EXPECT_NEAR(J, 2, 1.e-14);
    EXPECT_THROW(face.admit(J, outgoing, .5, 0), std::domain_error);
    EXPECT_THROW(face.release(J, outgoing, 10, .5, 0), std::domain_error);
    EXPECT_NEAR(J, 2, 1.e-14);
}

TEST(GrRadHybrid, ShiftedMovingInterfaceConservesFourMomentum) {
    fo_ccz4::AdmData adm{};
    adm.lapse = .8;
    adm.spatial[0] = 4;
    adm.shift[0] = .08;
    Frame const frame(adm);
    Vec const v{.3, -.4, 0};
    HybridFace const face(frame, 0, 1, v, 10, .5, 2);
    double J = 2;
    Packet p{{}, {-1, 0, 0}};
    auto check = [&](double old, Force const &initial, Force const &matter) {
        auto const end = packetMomentum(frame, p);
        auto const reservoir = diffusion(frame, std::abs(J - old), v, {}, 10, false);
        double const volume = std::copysign(2., J - old);
        EXPECT_GT(packetRates(frame, p, v).velocity[0], 0);
        EXPECT_NEAR(matter.energy, dot(v, matter.momentum), 1.e-13);
        EXPECT_NEAR(initial.energy, matter.energy + end.energy + volume * reservoir.energy, 1.e-13);
        for (int i = 0; i < 3; ++i) {
            EXPECT_NEAR(initial.momentum[i],
                matter.momentum[i] + end.momentum[i] + volume * reservoir.flux[i], 1.e-13);
        }
    };
    auto const initial = packetMomentum(frame, p);
    auto const receive = face.admit(J, p, .3, .8);
    check(2, initial, receive);
    double const before = J;
    auto const emit = face.release(J, p, .1, .05, .35);
    check(before, {}, emit);
}

TEST(GrRadHybrid, CallbackUpdatesAffectOnlyTheNextStep) {
    HybridLayer layer{};
    layer.opacity = 4;
    layer.stream.absorption = 2;
    Packet const packet{{1, 0, 0}, {1, 0, 0}};
    auto metric = [&](double, Vec const &) {
        layer.stream.absorption = -1;
        return flat();
    };
    std::mt19937_64 rng(42);
    auto const step = advanceHybrid({&packet, 1}, 0, layer, metric, 0, .25, rng);
    ASSERT_EQ(step.census.size(), 1u);
    EXPECT_NEAR(step.census.front().momentum[0], std::exp(-.5), 1.e-14);
    EXPECT_THROW(advanceHybrid({&packet, 1}, 0, layer, metric, 0, .25, rng), std::domain_error);
}

TEST(GrRadHybrid, AdvanceCensusAcrossInterface) {
    Frame const frame = flat();
    auto metric = [&](double, Vec const &) { return frame; };
    HybridLayer layer{};
    layer.opacity = 4;
    Packet const incident{{.02, 0, 0}, {-1, 0, 0}};
    std::mt19937_64 rng(42);
    Force gain{};
    auto deposit = [&](double time, Vec const &x, Force const &change) {
        EXPECT_NEAR(x[0], 0, 1.e-14);
        EXPECT_GE(time, 0);
        EXPECT_LE(time, .1);
        gain.energy += change.energy;
        for (int i = 0; i < 3; ++i) {
            gain.momentum[i] += change.momentum[i];
        }
    };
    auto const result = advanceHybrid({&incident, 1}, 1, layer, metric, 0, .1, rng, deposit);
    EXPECT_EQ(result.admissions, 1u);
    EXPECT_EQ(result.scatterings, 0u);
    ASSERT_EQ(result.census.size(), 2u);
    EXPECT_NEAR(result.J, 1 - .0125 + .5, 1.e-14);
    double energy = result.J + gain.energy;
    for (Packet const &p : result.census) {
        EXPECT_GT(p.position[0], 0);
        EXPECT_GT(p.momentum[0], 0);
        energy += packetMomentum(frame, p).energy;
        for (int i = 0; i < 3; ++i) {
            gain.momentum[i] += p.momentum[i];
        }
    }
    EXPECT_NEAR(energy, 2, 1.e-14);
    for (int i = 0; i < 3; ++i) {
        EXPECT_NEAR(gain.momentum[i], incident.momentum[i], 1.e-14);
    }
}

TEST(GrRadHybrid, AttenuateOnlyToTheCrossingBeforeReflecting) {
    Frame const frame = flat();
    auto metric = [&](double, Vec const &) { return frame; };
    HybridLayer layer{};
    layer.opacity = 4;
    layer.stream.absorption = 10;
    layer.side = -1;
    layer.axis = 1;
    Packet const initial{{0, -.1, 0}, {0, 1, 0}};
    std::mt19937_64 rng(42);
    double gain = 0;
    auto deposit = [&](double, Vec const &, Force const &change) { gain += change.energy; };
    auto const step = advanceHybrid({&initial, 1}, 0, layer, metric, 0, .2, rng, deposit);
    ASSERT_EQ(step.census.size(), 1u);
    EXPECT_EQ(step.admissions, 1u);
    EXPECT_NEAR(step.J, .5 * std::exp(-1.), 1.e-14);
    double const radiation = packetMomentum(frame, step.census.front()).energy;
    EXPECT_NEAR(radiation, .5 * std::exp(-2.), 1.e-14);
    EXPECT_NEAR(step.J + radiation + gain, 1, 1.e-14);
}

TEST(GrRadPacket, ProperTimeFleckFactorAndEmissionFourVolume) {
    fo_ccz4::AdmData adm{};
    adm.lapse = .5;
    adm.spatial[0] = 4;
    Frame const frame(adm);
    Material const material{{.6, 0, 0}, 2, 1, 3};
    auto const effective = implicitMaterial(frame, material, .5, 5);
    EXPECT_NEAR(effective.absorption, 1, 1.e-14);
    EXPECT_NEAR(effective.scattering, 2, 1.e-14);
    Packet packet{};
    auto const matter = emitPacket(packet, frame, effective, .25, .5, 0);
    auto const photon = packetMomentum(frame, packet);
    EXPECT_NEAR(1.25 * (photon.energy - .6 * photon.momentum[0]), .75, 1.e-14);
    EXPECT_NEAR(matter.energy, -photon.energy, 1.e-14);
    EXPECT_NEAR(matter.momentum[0], -photon.momentum[0], 1.e-14);
}

TEST(GrRadHybrid, ThermalEmissionAndScatteringConserveWithGas) {
    auto metric = [](double, Vec const &) { return flat(); };
    HybridLayer layer{};
    layer.opacity = 4;
    layer.stream = {{.3, .1, 0}, 1, 100, 2};
    layer.emittingWidth = 1;
    std::mt19937_64 rng(3);
    double gain = 0;
    auto deposit = [&](double, Vec const &, Force const &change) { gain += change.energy; };
    auto const step = advanceHybrid({}, 0, layer, metric, 0, .5, rng, deposit);
    ASSERT_EQ(step.census.size(), 1u);
    EXPECT_GT(step.scatterings, 0u);
    auto const photon = packetMomentum(flat(), step.census.front());
    EXPECT_NEAR(step.J + photon.energy + gain, 0, 1.e-13);
}

TEST(GrRadDiffusion, ImplicitStaticLinePreservesTolmanAndKillingEnergy) {
    std::array<Frame, 2> frames{flat(), flat()};
    std::array<Material, 2> matter{};
    matter[0].scattering = matter[1].scattering = 1;
    std::array<double, 2> J{2, 0};
    advanceStaticDiffusion(J, frames, matter, 0, 1, 3);
    EXPECT_NEAR(J[0], 4. / 3, 1.e-14);
    EXPECT_NEAR(J[1], 2. / 3, 1.e-14);
    fo_ccz4::AdmData adm{};
    adm.lapse = .5;
    adm.spatial[0] = 9;
    frames[0] = Frame(adm);
    matter[0].scattering = 12;
    J = {16, 1};
    advanceStaticDiffusion(J, frames, matter, 0, .1, 1.e12);
    EXPECT_NEAR(J[0], 16, 1.e-13);
    EXPECT_NEAR(J[1], 1, 1.e-13);
    J = {1, 2};
    advanceStaticDiffusion(J, frames, matter, 0, .1, 10);
    EXPECT_NEAR(1.5 * J[0] + J[1], 3.5, 1.e-13);
    EXPECT_GT(J[0], 1);
    matter[0].velocity[0] = .5;
    EXPECT_THROW(advanceStaticDiffusion(J, frames, matter, 0, 1, 1), std::domain_error);
}

TEST(GrRadDiffusion, CircularPhotonOrbitsInCartesianKerrSchild) {
    // Equatorial null circular solutions, Cardoso et al. (2009), Eqs. (79)-(81).
    // Kerr-Schild azimuth and coordinate time differ from Boyer-Lindquist
    // by functions of r alone. A circular trajectory has the same omega.
    for (double const a : {0., .8}) {
        PacketMetric const metric = [a](double, Vec const &x) {
            return Frame(fo_ccz4::kerr_schild::sample(x, a).state);
        };
        for (double const sign : {-1., 1.}) {
            SCOPED_TRACE(a);
            SCOPED_TRACE(sign);
            double const r = 2 * (1 + std::cos(2 * std::acos(-sign * a) / 3));
            double const radius = std::hypot(r, a);
            double const omega = sign / (r * std::sqrt(r) + sign * a);
            Packet start{{radius, 0, 0}, {}};
            Frame const frame = metric(0, start.position);
            Vec direction = frame.adm.shift;
            direction[1] += radius * omega;
            for (double &x : direction)
                x /= frame.adm.lapse;
            Vec const n = frame.toLocal(direction);
            ASSERT_NEAR(dot(n, n), 1, 2.e-14);
            start.momentum = frame.lower(n);
            auto const rates = packetRates(frame, start, {});
            EXPECT_NEAR(rates.velocity[0], 0, 1.e-14);
            EXPECT_NEAR(rates.velocity[1], radius * omega, 1.e-14);
            EXPECT_NEAR(rates.force[0], -omega * start.momentum[1], 1.e-14);
            EXPECT_NEAR(rates.force[1], omega * start.momentum[0], 1.e-14);
            double previous = 0;
            for (int const steps : {32, 64, 128}) {
                Packet packet = start;
                double const dt = std::numbers::pi / (2 * steps * std::abs(omega));
                for (int i = 0; i < steps; ++i)
                    advancePacket(packet, metric, i * dt, dt, {}, 0, 0, 1, .5, .5);
                auto const &x = packet.position;
                double const error = std::hypot(x[0], x[1] - sign * radius, x[2]) / radius;
                if (steps > 32)
                    EXPECT_GT(previous / error, 3.7);
                previous = error;
            }
            EXPECT_LT(previous, 2.e-4);
        }
    }
}

} // namespace
