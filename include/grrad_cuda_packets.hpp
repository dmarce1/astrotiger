#pragma once

#include <random>
#include <span>

#include "grrad_diffusion.hpp"

namespace grrad::gpu {

struct DiffusionCell {
    double energy{};
    Vec velocity{};
    DiffusionGradient gradient{};
    double opacity{};
    bool limited = true;
};

// Supply one shared frame or one per point. Results are Eulerian moments.
void diffusionBatch(std::span<Frame const> frames, std::span<DiffusionCell const> cells,
    std::span<Moments> result);

struct PacketSample {
    double scatterDepth{}, radial{}, azimuth{};
};

// One independent scattering clock and two independent direction samples
// per packet. Each packet stops at its first event or the step end.
void advancePackets(std::span<Packet> packets, PacketMetric const &metric, double time,
    double dt, Vec const &velocity, double absorption, double scattering,
    std::span<PacketSample const> samples, std::span<PacketStep> steps);

PacketStep advancePacket(Packet &packet, PacketMetric const &metric, double time, double dt,
    Vec const &velocity, double absorption, double scattering, double scatterDepth,
    double radial, double azimuth);

HybridStep advanceHybrid(std::span<Packet const> census, double J, HybridLayer const &layer,
    PacketMetric const &metric, double time, double dt, std::mt19937_64 &rng,
    PacketDeposit const &deposit = {});

} // namespace grrad::gpu
