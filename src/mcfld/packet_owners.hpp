// Private CPU flight intervals on face-balanced MCFLD octrees.
// All sites enter in order, even those with no packets or no owned leaves.
#pragma once

#include <cstddef>
#include <cstdint>
#include <memory>
#include <span>
#include <unordered_map>
#include <utility>
#include <vector>

#include "distribution.hpp"
#include "flight.hpp"

namespace mcfld {

namespace flight {
    // The same CGS wire format as the native distributed flight worker.
    Ray pack(Packet const &packet, Ticket ticket, std::uint32_t cell);
    Packet unpack(Ray const &ray, std::uint32_t cell);
}

struct PacketPatch {
    // Logical HPX payloads without the archive and action headers.
    static constexpr std::size_t batchLimit = 1024;
    static constexpr std::size_t rayBytes =
        8 * sizeof(double) + sizeof(std::uint64_t) + 3 * sizeof(std::uint32_t);
    static constexpr std::size_t fieldBytes = 4 * sizeof(std::uint16_t) + 11 * sizeof(double);

    struct Medium {
        Density density = make<Density>(1.);
        Extinction absorption{}, scattering{};
        double fleck = 1.;
        VelocityVector frame{};
    };

    // Cumulative sampled laboratory four-momentum supplied by the source.
    // Material tallies continue to contain gas exchange alone.
    struct Injection {
        Energy energy{};
        MomentumVector momentum{};
        bool operator==(Injection const &) const = default;
    };

    struct Result {
        Injection injected;
        std::vector<flight::Ray> census;
        PacketTally tally;
        std::size_t sent = 0, terminal = 0, received = 0, resumed = 0, batches = 0, largestBatch = 0;
        // Largest number of different destinations posted in a round.
        std::size_t peakPeers = 0, handoffRounds = 0;
        explicit Result(std::size_t n) : tally(n) {}
    };

    enum class Mark : unsigned char { keep, refine, eligible };

    // One face buffer is one request/reply pair. Byte totals count
    // requested indices, returned values and delivered tag payloads.
    struct Adaptation {
        std::shared_ptr<LeafMesh const> mesh;
        std::vector<Mark> local; // Raw decisions before sibling closure and balancing.
        std::size_t faceSamples = 0, faceBuffers = 0, faceBytes = 0;
        std::size_t tagBuffers = 0, tagBytes = 0;
    };

    struct Transfer {
        std::unique_ptr<PacketPatch> patch;
        std::vector<Medium> material;
        Result state;
        // Each accepted thermal substep reserves global leaves * packetsPerCell
        // IDs, including dark leaves. Escapes, regrids and restart never reclaim
        // IDs. The one-past cursor can reach 2^32 while Ray::index ends at 2^32-1.
        std::uint64_t nextID = 0;
        std::uint64_t thermalSteps = 0; // Accepted RNG epochs, including both halves of a split.
        std::size_t fieldsSent = 0, raysSent = 0, batches = 0;
        std::size_t fieldsReceived = 0, raysReceived = 0;
        std::size_t bytes = 0, largestBatch = 0; // Logical payload, excluding HPX framing.
        std::size_t peers = 0;
        explicit Transfer(std::unique_ptr<PacketPatch> next)
          : patch(std::move(next)), material(patch->leaves().size()), state(material.size()) {}
    };

    // Only topology and the owner directory are shared at construction.
    PacketPatch(Config const &config, LeafMesh const &mesh, std::span<unsigned const> owners);
    std::span<std::uint32_t const> leaves() const { return global_; }
    std::size_t ghosts() const { return remote_.size(); }

    // Only the coupled driver populates the conserved gas. Ghosts carry
    // topology alone and are never part of this view.
    std::span<Conserved const> gas() const { return {grid_.gas.data(), global_.size()}; }
    bool coupled() const { return usesMaterialOpacity(config_); }

    // Frozen, prescribed material in leaves() order. IDs are unique across
    // the input census. Cell indices on input and output are global. The
    // caller retains its starting census for retries and coupling replays.
    Result stream(std::span<Medium const> material, std::span<flight::Ray const> input, Time dt);

    // Only geometry and the directory are replicated. Rebuild the radiation
    // field from this owner's completed census, then apply native jump tags.
    Adaptation adapt(std::shared_ptr<LeafMesh const> const &mesh,
        std::span<unsigned const> owners, std::span<Medium const> material,
        Result const &current, bool initial = false) const;

    // At a completed census, all sites supply the same next topology and
    // directory (one native adaptation pass). No input is consumed on veto.
    // Escapes and crossing counts remain site totals, deposits follow leaves.
    Transfer regrid(LeafMesh const &mesh, std::span<unsigned const> owners,
        std::span<Medium const> material, Result const &current,
        std::span<Conserved const> evolved = {}) const;

    // Reset the per-interval event budget, never the packet's random stream.
    // Return cumulative tallies and this interval's traffic counters.
    Result resume(std::span<Medium const> material, Result const &current, Time dt);

private:
    friend struct PacketCheckpoint;
    friend struct PacketRestart;
    void checkAccepted(LeafMesh const &mesh, std::span<unsigned const> owners,
        std::span<Medium const> material, Result const &current) const;

    Result trace(std::span<Medium const> material, std::span<flight::Ray const> input,
        Time dt, PacketTally const *carry, std::vector<flight::Ray> work = {});

    struct Route {
        std::uint32_t cell;
        unsigned owner;
    };

    std::shared_ptr<LeafMesh const> topology(LeafMesh const &mesh, std::span<unsigned const> owners);

    Config config_;
    std::vector<std::uint32_t> global_;
    std::unordered_map<std::uint32_t, std::uint32_t> local_;
    std::vector<Route> remote_;
    std::size_t signature_ = 0;
    Grid grid_;
    // Rebuilt from the replicated octree at construction, remap and restart.
    double nearestSquared_ = 0., weightSum_ = 0.;
    void normalizeSource(LeafMesh const &mesh);
    double sourceWeight(Leaf const &leaf) const;
};

} // namespace mcfld
