// Private, collective restart of the accepted prescribed-opacity IMC pilot.
#pragma once

#include <cstddef>
#include <cstdint>
#include <functional>
#include <memory>
#include <span>
#include <string>
#include <vector>

#include "packet_owners.hpp"

namespace mcfld {

struct PacketClock {
    std::uint64_t steps;
    Time time, last, next;
    bool operator==(PacketClock const &) const = default;
};

// Logical remote payloads counted once on the console. Excludes framing
// and synchronization. Metadata includes the replicated leaf keys.
struct CheckpointTraffic {
    std::size_t fieldBytes = 0, fieldBuffers = 0;
    std::size_t packetBytes = 0, packetBuffers = 0;
    std::size_t metadataBytes = 0, metadataBuffers = 0;
    std::size_t blocks = 0, peak = 0;
};

struct PacketRestart {
    PacketClock clock;
    std::shared_ptr<LeafMesh const> mesh;
    std::vector<unsigned> owners;
    PacketPatch::Transfer data;
    CheckpointTraffic traffic;

    void advance();
};

struct PacketCheckpoint {
    static constexpr std::size_t rows = 32;
    static CheckpointTraffic save(std::string const &path, PacketClock const &clock,
        LeafMesh const &mesh, std::span<unsigned const> owners,
        PacketPatch::Transfer const &accepted);

    // Only the console opens the file. The placement is selected at read
    // time. Callers keep their previous state until load returns everywhere.
    static PacketRestart load(std::string const &path, Config const &expected,
        std::function<unsigned(Leaf const &)> const &placement);
};

} // namespace mcfld
