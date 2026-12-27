#include <array>
#include <cmath>
#include <cstddef>
#include <random>
#include <stdexcept>
#include <vector>

#include <gtest/gtest.h>

#include "grrad_cuda_packets.hpp"
#include "grrad_parallel.hpp"

namespace {

using namespace grrad;

// Independent off-diagonal metric, shift and varying lapse to exercise all
// three covariant momenta, the triad, and the sampled midpoint position.
Frame background(double t, Vec const &x) {
    fo_ccz4::AdmData a;
    a.lapse = .93 + .04 * std::sin(x[0] + t);
    a.dLapse[0] = .04 * std::cos(x[0] + t);
    a.shift = {.03, -.07, .02 * std::sin(x[1])};
    a.dShift[1][2] = .02 * std::cos(x[1]);
    a.spatial = {1.2, .03, -.02, .95, .06 * std::cos(x[2]), 1.1};
    a.dSpatial[2][4] = -.06 * std::sin(x[2]);
    return Frame(a);
}

void compare(Force const &cpu, Force const &gpu) {
    EXPECT_EQ(cpu.energy, gpu.energy);
    EXPECT_EQ(cpu.momentum, gpu.momentum);
}

void compare(Packet const &cpu, Packet const &gpu) {
    EXPECT_EQ(cpu.position, gpu.position);
    EXPECT_EQ(cpu.momentum, gpu.momentum);
}

TEST(GrRadCudaPackets, BatchClosuresAndTail) {
    if (!gpu::available()) {
        GTEST_SKIP();
    }
    Frame const frame = background(.1, {.3, -.1, .2});
    std::vector<gpu::DiffusionCell> cells(1037);
    std::vector<Moments> result(cells.size());
    for (std::size_t k = 0; k < cells.size(); ++k) {
        double const s = (k + .5) / cells.size();
        cells[k] = {1 + s, {.15, -.2, .4 * s}, {{s, -s, -.18}, .04, {.03, -.04, s / 20}},
            k % 3 ? 12. : 0., k % 3 != 1};
    }
    cells[0].energy = 0;
    gpu::diffusionBatch({&frame, 1}, cells, result);
    for (std::size_t k = 0; k < cells.size(); ++k) {
        SCOPED_TRACE(k);
        auto const &c = cells[k];
        Moments const expected = diffusion(frame, c.energy, c.velocity, c.gradient,
            c.opacity, c.limited);
        ASSERT_EQ(expected.energy, result[k].energy);
        ASSERT_EQ(expected.flux, result[k].flux);
        ASSERT_EQ(expected.pressure, result[k].pressure);
    }
    cells[0].energy = 1;
    cells[0].opacity = .001;
    cells[0].limited = false;
    EXPECT_THROW(gpu::diffusionBatch({&frame, 1}, cells, result), std::domain_error);
}

TEST(GrRadCudaPackets, BatchedMidpointsAbsorptionScatteringAndClockRefinement) {
    if (!gpu::available()) {
        GTEST_SKIP();
    }
    auto const metric = PacketMetric(background);
    std::vector<Packet> packets(1029);
    std::vector<gpu::PacketSample> samples(packets.size());
    std::vector<PacketStep> steps(packets.size());
    Vec const velocity{.13, -.17, .07};
    for (std::size_t k = 0; k < packets.size(); ++k) {
        double const s = (k + .5) / packets.size();
        packets[k] = {{s, -.1, .2}, {.5, .25 - s, -.35}};
        samples[k] = {k % 2 ? 2. : .04 * s, .6 * s, 1 - s};
    }
    auto serial = packets;
    gpu::advancePackets(packets, metric, .1, .04, velocity, .45, 3, samples, steps);
    for (std::size_t i = 0; i < packets.size(); ++i) {
        SCOPED_TRACE(i);
        auto const &s = samples[i];
        auto const expected = grrad::advancePacket(serial[i], metric, .1, .04, velocity,
            .45, 3, s.scatterDepth, s.radial, s.azimuth);
        ASSERT_EQ(expected.elapsed, steps[i].elapsed);
        ASSERT_EQ(expected.scattered, steps[i].scattered);
        compare(expected.deposited, steps[i].deposited);
        compare(serial[i], packets[i]);
        ASSERT_FALSE(HasFailure());
    }
}

TEST(GrRadCudaPackets, TransparentTrajectoryAndRejectedInput) {
    if (!gpu::available()) {
        GTEST_SKIP();
    }
    Packet cpu{{.4, .2, -.3}, {.8, -.5, .7}};
    Packet actual = cpu;
    for (int i = 0; i < 16; ++i) {
        auto const expected = grrad::advancePacket(cpu, background, .01 * i, .01,
            {}, 0, 0, 1, .5, .5);
        auto const step = gpu::advancePacket(actual, background, .01 * i, .01,
            {}, 0, 0, 1, .5, .5);
        compare(cpu, actual);
        compare(expected.deposited, step.deposited);
        ASSERT_EQ(expected.elapsed, step.elapsed);
    }
    Packet zero{};
    EXPECT_THROW(gpu::advancePacket(zero, background, 0, .1, {}, 0, 0, 1, .5, 0),
        std::domain_error);
    EXPECT_THROW(gpu::advancePacket(actual, background, 0, .1, {}, 0, 0, 1, 1.1, 0),
        std::domain_error);
}

struct Deposit {
    double time;
    Vec position;
    Force recoil;
};

TEST(GrRadCudaPackets, HybridCensusOrderRngAndRecoil) {
    if (!gpu::available()) {
        GTEST_SKIP();
    }
    HybridLayer layer;
    layer.face = {.5, 0, 0};
    layer.velocity = {.07, .03, -.02};
    layer.opacity = 40;
    layer.width = .25;
    layer.area = .75;
    layer.stream = {{-.2, .1, 0}, .5, 8, 1};
    layer.emittingWidth = .1;
    std::vector<Packet> census;
    for (int i = 0; i < 24; ++i) {
        double const x = i == 0 ? .5 : .5 + .003 * i;
        census.push_back({{x, -.02, .05}, {i % 2 ? .1 : -.1, .01, .02}});
    }
    double J = 1;
    std::mt19937_64 cpuRng(42), deviceRng(42);
    std::size_t admissions = 0, scatterings = 0;
    for (int i = 0; i < 3; ++i) {
        SCOPED_TRACE(i);
        std::vector<Deposit> cpu, device;
        auto record = [](std::vector<Deposit> &list) {
            return [&list](double t, Vec const &x, Force const &p) { list.push_back({t, x, p}); };
        };
        auto expected = grrad::advanceHybrid(census, J, layer, background, i * .04, .04,
            cpuRng, record(cpu));
        auto const result = gpu::advanceHybrid(census, J, layer, background, i * .04, .04,
            deviceRng, record(device));
        ASSERT_TRUE(cpuRng == deviceRng);
        ASSERT_EQ(expected.admissions, result.admissions);
        ASSERT_EQ(expected.scatterings, result.scatterings);
        ASSERT_EQ(expected.J, result.J);
        ASSERT_EQ(expected.census.size(), result.census.size());
        for (std::size_t k = 0; k < expected.census.size(); ++k) {
            compare(expected.census[k], result.census[k]);
        }
        ASSERT_EQ(cpu.size(), device.size());
        for (std::size_t k = 0; k < cpu.size(); ++k) {
            EXPECT_EQ(cpu[k].time, device[k].time);
            EXPECT_EQ(cpu[k].position, device[k].position);
            compare(cpu[k].recoil, device[k].recoil);
        }
        ASSERT_FALSE(HasFailure());
        admissions += result.admissions;
        scatterings += result.scatterings;
        J = expected.J;
        census.swap(expected.census);
    }
    EXPECT_GT(admissions, 0u);
    EXPECT_GT(scatterings, 0u);
}

} // namespace
