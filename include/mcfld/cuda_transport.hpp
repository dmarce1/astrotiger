#pragma once

#include <cstddef>
#include <cstdint>
#include <memory>
#include <stdexcept>
#include <vector>

#ifndef __CUDACC__
#include "mcfld/core.hpp"
#endif

namespace mcfld {

bool cudaTransportAvailable();

class CudaTransportRetry : public std::runtime_error {
public:
    using std::runtime_error::runtime_error;
};

#ifndef __CUDACC__
// The material exchange and accepted energy moments are integrated over
// the cell. Only the CPU stage converts them to densities using leaf volume.
struct CudaTransportResult {
    std::vector<Energy> materialEnergy, incoming, incomingMoment;
    std::vector<MomentumVector> materialMomentum;
    Energy escaped{}, converted{};
    std::size_t crossings = 0;
    std::size_t interfaceUnderflowTerminations = 0;
    std::size_t interfaceAnalogTailEncounters = 0;
    std::size_t interfaceAnalogTailConversions = 0;
};

void reconstructDiffusionRegionsCuda(Grid &grid, Config const &config);

// Compact survivors in original census order only after a successful replay.
CudaTransportResult transportCuda(Grid const& grid, Config const& config,
    std::vector<Packet>& packets, std::vector<double> const& fleck,
    std::vector<VelocityVector> const& frameVelocity, Time dt,
    DiffusionFaces const* faces = nullptr);
#endif

// Keep Boost.Units and the AMR host types out of the CUDA translation unit.
// The plain data crossing this boundary use the same CGS values as the CPU.
namespace cuda_detail {

    struct Ray {
        double position[3], direction[3], energy, remaining;
        std::uint64_t randomState;
        int cell;
        unsigned events;    // Cumulative across ownership changes in this flight.
    };

    struct Material {
        double absorption, scattering, velocity[3], gamma, fleck;
        bool diffusion;
        int plane = -1;    // Uses the padding following the diffusion flag.
    };

    struct Plane {
        double normal[3], offset;
        unsigned char axes[3];
    };

    struct Point {
        double x[3];
    };

    struct Entry {
        double normal[3], probability;
        int source, face, begin, end;
    };

    // Only partial leaves need planes. Store only uncoupled apertures
    // reachable from owned streaming cells, in target order.
    struct CutData {
        std::vector<Plane> planes;
        std::vector<int> offsets;
        std::vector<Entry> entries;
        std::vector<Point> vertices;
    };

    struct Reference {
        double energy, direction[3];
    };

    struct Slopes {
        double absorption[3], scattering[3];
    };

    // A face stores a leaf index, -1 for a physical boundary, or -(offset+2)
    // for a run of four leaf indices in the fine-neighbor list.
    struct DeviceLeaf {
        // At most 128 roots and six dyadic subdivisions per axis.
        // Store the width in units of 1/64 of the shared root width.
        std::uint16_t index[3];
        std::uint8_t units, wraps;
        int next[6];

#ifdef __CUDACC__
        __host__ __device__
#endif
        constexpr double width(double root) const {
            return root * (units * 0x1p-6);
        }
    };
    static_assert(sizeof(DeviceLeaf) == 32);

    struct Geometry {
        int cells[3];
        double lower[3], width[3], length, lightSpeed, dt;
        bool periodic, outflow;
        int owned;    // The remaining entries are read-only face neighbors.
        bool subcell = false;
        double tail = 0.;
    };

    struct Tally {
        double energy, momentum[3], incoming, incomingMoment;
    };

    struct Summary {
        double escaped, converted;
        unsigned long long crossings, underflows, encounters, conversions;
    };

    // Geometry lives for a mesh generation. The first batch of each replay
    // replaces the material. Subsequent migrations send only ray state.
    struct Patch;
    std::shared_ptr<Patch> makePatch(Geometry geometry, std::vector<DeviceLeaf> const& leaves,
        std::vector<int> const& fine);
    Summary transport(Patch& patch, double dt, std::vector<Ray>& rays,
        std::vector<Material> const& cells, std::vector<Slopes> const& slopes,
        std::vector<Tally>& tallies, CutData const* cuts = nullptr,
        std::vector<Reference> const& references = {});

}    // namespace cuda_detail

#ifndef __CUDACC__
namespace flight {
    struct Result;
    struct Batch;

    Result runCutCuda(std::shared_ptr<cuda_detail::Patch>& patch, Batch& job,
        Grid const& grid, Config const& config, DiffusionFaces const& faces,
        std::vector<double> const& fleck, std::vector<VelocityVector> const& frame,
        std::size_t owned);
}    // namespace flight
#endif
}    // namespace mcfld
