#include <cmath>
#include <limits>
#include <stdexcept>
#include <vector>

#include "mcfld/cuda_transport.hpp"
#include "mcfld/radiation_frame.hpp"

namespace mcfld {
namespace {

    // The transverse index order is identical to Grid::across. Store the four
    // fine neighbors only at coarse faces, and no adjacency for a uniform mesh.
    void packLeaf(
        Grid const& grid, std::size_t i, cuda_detail::DeviceLeaf& leaf, std::vector<int>& fine) {
        auto const index = grid.coordinates(i);
        leaf.width = grid.spacing(i)[0].value();
        leaf.wraps = 0;
        for (int d = 0; d < 3; ++d) {
            leaf.index[d] = index[d];
            for (int side : {-1, 1}) {
                int const face = 2 * d + (side > 0);
                auto const neighbors = grid.adjacent(i, d, side);
                if (neighbors.size() == 1) {
                    leaf.next[face] = neighbors[0];
                } else if (neighbors.size() == 4 &&
                    fine.size() <= std::numeric_limits<int>::max() - 4u) {
                    leaf.next[face] = -2 - static_cast<int>(fine.size());
                    fine.insert(fine.end(), neighbors.begin(), neighbors.end());
                } else {
                    throw std::invalid_argument("Invalid MCFLD CUDA leaf neighbors");
                }
                if (grid.wraps(i, d, side)) {
                    leaf.wraps |= 1u << face;
                }
            }
        }
    }

}    // namespace

CudaTransportResult transportCuda(Grid const& grid, Config const& config,
    std::vector<Packet>& packets, std::vector<double> const& fleck,
    std::vector<VelocityVector> const& frameVelocity, Time dt) {
    using namespace cuda_detail;
    if (config.subcellInterface || !grid.diffusionRegion.empty()) {
        throw std::invalid_argument("MCFLD CUDA packet transport requires whole leaves");
    }
    auto const count = grid.size();
    bool const affine = usesMaterialOpacity(config);
    if (count == 0 || count > static_cast<std::size_t>(std::numeric_limits<int>::max()) ||
        fleck.size() != count || frameVelocity.size() != count || !(dt > Time{}) ||
        !units::isfinite(dt) ||
        (affine &&
            (grid.absorptionExtinction.size() != count ||
                grid.scatteringExtinction.size() != count))) {
        throw std::invalid_argument("Invalid MCFLD CUDA material grid or timestep");
    }
    std::vector<Ray> rays(packets.size());
    std::vector<Tally> tallies;
    Summary summary{};
    // Release the material, topology and slope staging arrays before allocating
    // the dimensional result. Retain the caller's census intact on any failure.
    if (!packets.empty()) {
        Geometry geometry{{grid.nx, grid.ny, grid.nz}, {}, {}, config.length.value(),
            config.lightSpeed.value(), dt.value(), config.boundary == Boundary::periodic,
            config.boundary == Boundary::outflow};
        for (int d = 0; d < 3; ++d) {
            geometry.lower[d] = grid.lower[d].value();
            geometry.width[d] = grid.h[d].value();
        }
        std::vector<Material> cells(count);
        std::vector<Slopes> slopes(affine ? count : 0);
        std::vector<DeviceLeaf> leaves(grid.mesh ? count : 0);
        std::vector<int> fine;
        for (std::size_t i = 0; i < count; ++i) {
            auto& cell = cells[i];
            if (affine) {
                auto const& absorption = grid.absorptionExtinction[i];
                auto const& scattering = grid.scatteringExtinction[i];
                cell.absorption = absorption.mean.value();
                cell.scattering = scattering.mean.value();
                for (int d = 0; d < 3; ++d) {
                    slopes[i].absorption[d] = absorption.slope[d].value();
                    slopes[i].scattering[d] = scattering.slope[d].value();
                }
            } else {
                cell.absorption = (grid.gas[i].density * grid.kappaAbsorption[i]).value();
                cell.scattering = (grid.gas[i].density * grid.kappaScattering[i]).value();
            }
            if (!(fleck[i] >= 0. && fleck[i] <= 1.) ||
                !(cell.absorption >= 0. && cell.scattering >= 0.) ||
                !std::isfinite(cell.absorption) || !std::isfinite(cell.scattering)) {
                throw std::invalid_argument("Invalid MCFLD CUDA Fleck factor or extinction");
            }
            for (int d = 0; d < 3; ++d) {
                cell.velocity[d] = frameVelocity[i][d].value();
            }
            cell.gamma = radiation_frame::lorentzFactor(frameVelocity[i], config.lightSpeed);
            cell.fleck = fleck[i];
            cell.diffusion = grid.diffusion[i] != 0;
            if (grid.mesh) {
                packLeaf(grid, i, leaves[i], fine);
            }
        }
        for (std::size_t i = 0; i < packets.size(); ++i) {
            auto const& packet = packets[i];
            if (packet.cell >= count || grid.diffusion[packet.cell] ||
                !(packet.energy >= Energy{}) || !units::isfinite(packet.energy) ||
                !(packet.remaining >= Time{} && packet.remaining <= dt)) {
                throw std::invalid_argument("Invalid MCFLD CUDA input packet");
            }
            auto& ray = rays[i];
            for (int d = 0; d < 3; ++d) {
                ray.position[d] = packet.position[d].value();
                ray.direction[d] = packet.direction[d];
                if (!std::isfinite(ray.position[d]) || !std::isfinite(ray.direction[d])) {
                    throw std::invalid_argument("Nonfinite MCFLD CUDA ray geometry");
                }
            }
            if (packet.direction == Vec3{}) {
                throw std::invalid_argument("MCFLD CUDA requires a nonzero packet direction");
            }
            ray.energy = packet.energy.value();
            ray.remaining = packet.remaining.value();
            ray.randomState = packet.randomState;
            ray.cell = static_cast<int>(packet.cell);
        }
        tallies.resize(count);
        summary = transport(geometry, rays, cells, slopes, leaves, fine, tallies);
    }
    CudaTransportResult result;
    result.materialEnergy.resize(count);
    result.materialMomentum.resize(count);
    result.incoming.resize(count);
    result.incomingMoment.resize(count);
    if (packets.empty()) {
        return result;
    }
    result.crossings = summary.crossings;
    result.converted = make<Energy>(summary.converted);
    result.escaped = make<Energy>(summary.escaped);
    for (std::size_t i = 0; i < count; ++i) {
        result.materialEnergy[i] = make<Energy>(tallies[i].energy);
        for (int d = 0; d < 3; ++d) {
            result.materialMomentum[i][d] = make<Momentum>(tallies[i].momentum[d]);
        }
        result.incoming[i] = make<Energy>(tallies[i].incoming);
        result.incomingMoment[i] = make<Energy>(tallies[i].incomingMoment);
    }
    std::size_t survivors = 0;
    for (auto const& ray : rays) {
        if (ray.energy == 0.) {
            continue;
        }
        auto& packet = packets[survivors++];
        for (int d = 0; d < 3; ++d) {
            packet.position[d] = make<Length>(ray.position[d]);
            packet.direction[d] = ray.direction[d];
        }
        packet.energy = make<Energy>(ray.energy);
        packet.remaining = Time{};
        packet.randomState = ray.randomState;
        packet.cell = static_cast<std::size_t>(ray.cell);
    }
    packets.resize(survivors);
    return result;
}

}    // namespace mcfld
