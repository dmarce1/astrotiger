#pragma once

#include <cstdint>
#include <memory>
#include <span>
#include <vector>

#include "diffusion_matrix.hpp"
#include "flight.hpp"
#include "mcfld/core.hpp"

namespace mcfld {

// The census index survives migration so replay does not depend on action
// completion order. Carry the event budget across locality boundaries too.
struct Ticket {
    std::uint32_t index;
    std::uint32_t events;
};

struct PacketTally {
    std::vector<Energy> materialEnergy, incoming, incomingMoment;
    std::vector<MomentumVector> materialMomentum;
    Energy escaped{}, converted{};
    size_t crossings = 0;
    size_t interfaceUnderflowTerminations = 0;
    size_t interfaceAnalogTailEncounters = 0;
    size_t interfaceAnalogTailConversions = 0;
    explicit PacketTally(size_t size)
      : materialEnergy(size)
      , incoming(size)
      , incomingMoment(size)
      , materialMomentum(size) {}

    void deposit(size_t cell, Energy energy, Vec3 const& direction, Velocity lightSpeed) {
        materialEnergy[cell] += energy;
        for (int d = 0; d < 3; ++d)
            materialMomentum[cell][d] += energy * direction[d] / lightSpeed;
    }
};

DiffusionFaces buildEntryFaces(Grid const& grid, Config const& config, size_t owned);

PacketTally tracePackets(Grid const& grid, Config const& config, DiffusionFaces const& faces,
    std::vector<Packet>& packets, Time dt, std::vector<double> const& fleck,
    std::vector<VelocityVector> const& frame, size_t owned, std::vector<Ticket>* tickets = nullptr,
    std::span<flight::Reference const> references = {}, P1Currents* currents = nullptr);

struct HydroBatch;

enum class Partition { level, domain, morton };

// The standalone numerical library and unit tests need no HPX runtime.
// The application supplies this backend for distributed octrees and uniform CPU grids.
class Distribution {
public:
    virtual ~Distribution() = default;
    virtual unsigned sites() const = 0;
    virtual unsigned cudaPacketSites() const = 0;
    virtual unsigned cudaDiffusionSites() const = 0;
    virtual std::vector<unsigned> const& ownership(Grid const& grid) = 0;
    virtual void hydro(HydroBatch& batch) = 0;
    virtual CgResult solve(Grid const& grid, DiffusionMatrix const& rows,
        std::vector<double> const& diagonal, std::vector<double>& values,
        double target, int iterations) = 0;
    virtual PacketTally stream(Grid const& grid, Config const& config, std::vector<Packet>& packets,
        Time dt, std::vector<double> const& fleck, std::vector<VelocityVector> const& frame,
        Diagnostics& diagnostics) = 0;
};

std::shared_ptr<Distribution> makeDistribution(Partition partition, bool cuda);

}    // namespace mcfld
