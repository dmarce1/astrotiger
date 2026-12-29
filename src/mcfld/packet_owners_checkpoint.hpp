// Private, collective restart of the accepted fixed-step IMC pilot.
#pragma once

#include <cstddef>
#include <cstdint>
#include <functional>
#include <limits>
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

// Per-owner physical payload counters. One face buffer includes its
// request and reply. Tags count one copy per remote destination. Completed
// exchanges are counted even if the final resident limit vetoes a step.
struct PacketWork {
    std::size_t accepted = 0, regrids = 0;
    std::size_t passes = 0; // Includes every recoil replay.
    // Successful halves count here even if a later owner vetoes publication.
    std::size_t substeps = 0, retries = 0, acceptedPasses = 0;
    unsigned maxDepth = 0;
    // Synchronized periodic gas half steps. Each stage pulls one
    // primitive per distinct face ghost, including failed RK attempts.
    std::size_t gasSteps = 0, gasRetries = 0, gasStages = 0;
    std::size_t gasSamples = 0, gasBytes = 0, gasBuffers = 0, gasPeak = 0;
    std::size_t gasInterfaces = 0, gasMixed = 0;
    void account(PacketPatch::Result const &flight);
    std::size_t sent = 0, received = 0, resumed = 0, terminal = 0;
    std::size_t flightBuffers = 0, peakFlight = 0;
    std::size_t flightPeers = 0, migrationPeers = 0, handoffRounds = 0;
    std::size_t samples = 0, faceBytes = 0, faceBuffers = 0, tagBytes = 0, tagBuffers = 0;
    std::size_t fields = 0, fieldsReceived = 0, rays = 0, raysReceived = 0;
    std::size_t migrationBytes = 0, migrationBuffers = 0, peakMigration = 0;
};

using PacketPlacement = std::function<unsigned(Leaf const &)>;
using PacketInitializer = std::function<void(std::span<std::uint32_t const>,
    std::span<PacketPatch::Medium>, std::vector<flight::Ray> &)>;

struct PacketRestart {
    PacketClock clock;
    std::shared_ptr<LeafMesh const> mesh;
    std::vector<unsigned> owners;
    PacketPatch::Transfer data;
    CheckpointTraffic traffic;

    // Private fixed-step IMC only. No material opacity update, hydro,
    // subcycling, diffusion interface or cut cells. The initializer receives
    // only owned global indices and supplies sorted zero-time histories.
    static PacketRestart start(Config const &config, std::shared_ptr<LeafMesh const> mesh,
        Time dt, PacketPlacement const &placement, PacketInitializer const &initialize);

    // Radiation substep only, with moving gas, Kramers absorption and a
    // zero initial census. Positive sphere luminosity requires explicit
    // Kramers opacity. As in Radiation::step, mix thermal and external
    // energy in one packet ensemble, rejecting any in-support input
    // lost to rounding. Subdivide on physical rejection and regrid
    // once per completed interval. No gas fluxes or diffusion.
    using GasInitializer = std::function<Conserved(std::uint32_t)>;
    static PacketRestart startThermal(Config const &config, std::shared_ptr<LeafMesh const> mesh,
        Time dt, PacketPlacement const &placement, GasInitializer const &initialize);

    // The placement applies on each actual regrid. On rejection the last
    // accepted interval is intact. Retry with the same target and a revised
    // local admission limit. No checkpoint is required between intervals.
    void evolveTo(std::uint64_t target, PacketPlacement const &placement, PacketWork &work,
        std::size_t residentLimit = std::numeric_limits<std::size_t>::max());
    // As in advanceStep, bracket each radiation interval by two
    // synchronized half steps. Explicit call after restart selects
    // the same split without changing the accepted checkpoint format.
    void evolveHydroTo(std::uint64_t target, PacketPlacement const &placement, PacketWork &work,
        std::size_t residentLimit = std::numeric_limits<std::size_t>::max());
    CheckpointTraffic save(std::string const &path) const;

    void advance(); // Single fixed-mesh prescribed control.

private:
    static PacketRestart begin(Config const &, std::shared_ptr<LeafMesh const>, Time,
        PacketPlacement const &, PacketInitializer const &, GasInitializer const &);
    void evolve(std::uint64_t target, PacketPlacement const &, PacketWork &,
        std::size_t residentLimit, bool hydro);
    void hydroHalf(std::vector<Conserved> &gas, std::vector<PacketPatch::Medium> &material,
        PacketWork &work, bool first) const;
    PacketPatch::Result thermalStep(std::vector<Conserved> &trial,
        std::vector<PacketPatch::Medium> &medium, PacketWork &work,
        std::uint64_t &cursor, std::uint64_t &epoch, bool hydro) const;
    PacketPatch::Result thermalAttempt(Time dt, std::uint64_t cursor, std::uint64_t epoch,
        std::span<Conserved const> initial, std::vector<PacketPatch::Medium> const &material,
        PacketPatch::Result const &old, std::vector<Conserved> &trial,
        std::vector<PacketPatch::Medium> &medium, PacketWork &work) const;
};

struct PacketCheckpoint {
    static constexpr std::size_t rows = 32;
    static CheckpointTraffic save(std::string const &path, PacketClock const &clock,
        LeafMesh const &mesh, std::span<unsigned const> owners,
        PacketPatch::Transfer const &accepted);

    // Only the console opens the file. The placement is selected at read
    // time. Callers keep their previous state until load returns everywhere.
    static PacketRestart load(std::string const &path, Config const &expected,
        PacketPlacement const &placement);
};

} // namespace mcfld
