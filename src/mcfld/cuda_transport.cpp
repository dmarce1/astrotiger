#include <algorithm>
#include <cmath>
#include <limits>
#include <memory>
#include <stdexcept>
#include <utility>
#include <vector>

#include "flight.hpp"
#include "mcfld/cuda_transport.hpp"
#include "mcfld/moving_interface.hpp"
#include "mcfld/radiation_frame.hpp"

namespace mcfld {
namespace {

    // The transverse index order is identical to Grid::across. Store the four
    // fine neighbors only at coarse faces, and no adjacency for a uniform mesh.
    void packLeaf(
        Grid const& grid, std::size_t i, cuda_detail::DeviceLeaf& leaf, std::vector<int>& fine,
        bool owned) {
        auto const index = grid.coordinates(i);
        leaf.units = std::uint8_t(64u >> grid.level(i));
        leaf.wraps = 0;
        for (int d = 0; d < 3; ++d) {
            leaf.index[d] = std::uint16_t(index[d]);
            if (!owned)
                continue;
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

    void appendCut(Grid const& grid, std::size_t i, Config const& config,
        VelocityVector const& frame, std::vector<DiffusionFace> const& faces,
        cuda_detail::Material& cell, cuda_detail::CutData& cuts) {
        auto const& region = grid.diffusionRegion[i];
        if (region.cut) {
            cell.plane = static_cast<int>(cuts.planes.size());
            auto& plane = cuts.planes.emplace_back();
            plane.offset = region.plane.offset.value();
            std::copy_n(region.plane.normal.begin(), 3, plane.normal);
            for (int d = 0; d < 3; ++d)
                plane.axes[d] = static_cast<unsigned char>(d);
            std::sort(plane.axes, plane.axes + 3, [&](int a, int b) {
                return std::abs(plane.normal[a]) > std::abs(plane.normal[b]);
            });
        }
        for (auto const& face : faces) {
            if (face.coupled || face.other < 0)
                continue;
            if (face.polygon.vertices.empty() ||
                face.polygon.vertices.size() > std::numeric_limits<int>::max() - cuts.vertices.size())
                throw std::length_error("Invalid MCFLD CUDA aperture size");
            auto& entry = cuts.entries.emplace_back();
            entry.source = face.other;
            entry.face = face.axis < 0 ? -1 : 2 * face.axis + (face.side > 0);
            std::copy_n(face.normal.begin(), 3, entry.normal);
            // The moving frame is frozen for this replay. Use the very same
            // resistance and acceptance as the host diffusion operator.
            entry.probability = moving_interface::coefficients(frame, config.lightSpeed,
                face.opticalDepth / face.distance, 2. * face.distance, face.normal).acceptance;
            entry.begin = static_cast<int>(cuts.vertices.size());
            for (auto const& position : face.polygon.vertices) {
                auto& point = cuts.vertices.emplace_back();
                for (int d = 0; d < 3; ++d)
                    point.x[d] = position[d].value();
            }
            entry.end = static_cast<int>(cuts.vertices.size());
        }
        cuts.offsets.push_back(static_cast<int>(cuts.entries.size()));
    }

    // A shard retains the topology across replays and the frozen material
    // across migrations. Only the owned prefix has outgoing adjacency.
    void stage(std::shared_ptr<cuda_detail::Patch>& patch, Grid const& grid,
        Config const& config, std::size_t owned, DiffusionFaces const* faces,
        std::vector<double> const& fleck, std::vector<VelocityVector> const& frameVelocity,
        std::vector<cuda_detail::Material>& cells, std::vector<cuda_detail::Slopes>& slopes,
        cuda_detail::CutData& cuts) {
        using namespace cuda_detail;
        auto const count = grid.size();
        Geometry geometry{{grid.nx, grid.ny, grid.nz}, {}, {}, config.length.value(),
            config.lightSpeed.value(), 0., config.boundary == Boundary::periodic,
            config.boundary == Boundary::outflow, static_cast<int>(owned), config.subcellInterface,
            config.interfaceTailFraction};
        for (int d = 0; d < 3; ++d) {
            geometry.lower[d] = grid.lower[d].value();
            geometry.width[d] = grid.h[d].value();
        }
        cells.resize(count);
        if (usesMaterialOpacity(config))
            slopes.resize(count);
        std::vector<DeviceLeaf> leaves(grid.mesh && !patch ? count : 0);
        std::vector<int> fine;
        if (faces) {
            if (faces->size() != count || grid.diffusionRegion.size() != count)
                throw std::logic_error("Invalid MCFLD CUDA cut geometry");
            cuts.offsets.reserve(count + 1);
            cuts.offsets.push_back(0);
        }
        for (std::size_t i = 0; i < count; ++i) {
            auto& cell = cells[i];
            if (!slopes.empty()) {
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
            cell.fleck = fleck[i] == -1. && grid.diffusion[i] ? 0. : fleck[i];
            if (!(cell.fleck >= 0. && cell.fleck <= 1.) ||
                !(cell.absorption >= 0. && cell.scattering >= 0.) ||
                !std::isfinite(cell.absorption) || !std::isfinite(cell.scattering)) {
                throw std::invalid_argument("Invalid MCFLD CUDA Fleck factor or extinction");
            }
            for (int d = 0; d < 3; ++d) {
                cell.velocity[d] = frameVelocity[i][d].value();
            }
            cell.gamma = radiation_frame::lorentzFactor(frameVelocity[i], config.lightSpeed);
            cell.diffusion = grid.diffusion[i] != 0;
            if (faces)
                appendCut(grid, i, config, frameVelocity[i], (*faces)[i], cell, cuts);
            if (!leaves.empty()) {
                packLeaf(grid, i, leaves[i], fine, i < owned);
            }
        }
        if (!patch)
            patch = makePatch(geometry, leaves, fine);
    }

}    // namespace

CudaTransportResult transportCuda(Grid const& grid, Config const& config,
    std::vector<Packet>& packets, std::vector<double> const& fleck,
    std::vector<VelocityVector> const& frameVelocity, Time dt, DiffusionFaces const* faces) {
    using namespace cuda_detail;
    if (config.subcellInterface != !grid.diffusionRegion.empty() ||
        (config.subcellInterface && !grid.mesh)) {
        throw std::invalid_argument("MCFLD CUDA cut transport requires an adaptive mesh");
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
        std::shared_ptr<Patch> patch;
        std::vector<Material> cells;
        std::vector<Slopes> slopes;
        CutData cuts;
        DiffusionFaces generated;
        if (config.subcellInterface && !faces) {
            generated = buildDiffusionFaces(grid, config);
            faces = &generated;
        }
        stage(patch, grid, config, count, config.subcellInterface ? faces : nullptr, fleck,
            frameVelocity, cells, slopes, cuts);
        for (std::size_t i = 0; i < packets.size(); ++i) {
            auto const& packet = packets[i];
            if (packet.cell >= count || diffusionFraction(grid, packet.cell) == 1. ||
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
        summary = transport(*patch, dt.value(), rays, cells, slopes, tallies,
            config.subcellInterface ? &cuts : nullptr);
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
    result.interfaceUnderflowTerminations = summary.underflows;
    result.interfaceAnalogTailEncounters = summary.encounters;
    result.interfaceAnalogTailConversions = summary.conversions;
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

namespace flight {
namespace {
    Result runBatch(cuda_detail::Patch& patch, Batch& job, std::size_t owned,
        std::size_t count, std::vector<cuda_detail::Material> const& cells,
        std::vector<cuda_detail::Slopes> const& slopes = {},
        cuda_detail::CutData const* cuts = nullptr) {
        if (!job.references.empty() && job.references.size() != job.rays.size())
            throw std::logic_error("MCFLD CUDA tail reference count mismatch");
        std::vector<cuda_detail::Reference> references(job.references.size());
        for (std::size_t i = 0; i < references.size(); ++i) {
            references[i].energy = job.references[i].energy;
            std::copy_n(job.references[i].direction.begin(), 3, references[i].direction);
        }
        std::vector<cuda_detail::Ray> rays(job.rays.size());
        for (std::size_t i = 0; i < rays.size(); ++i) {
            auto const& ray = job.rays[i];
            if (ray.cell >= owned || !(ray.remaining >= 0. && ray.remaining <= job.dt) ||
                !(ray.energy >= 0.) || !std::isfinite(ray.energy))
                throw std::logic_error("Invalid MCFLD CUDA migration");
            auto& dst = rays[i];
            std::copy_n(ray.position.begin(), 3, dst.position);
            std::copy_n(ray.direction.begin(), 3, dst.direction);
            dst.cell = static_cast<int>(ray.cell);
            dst.energy = ray.energy;
            dst.randomState = ray.random;
            dst.remaining = ray.remaining;
            dst.events = ray.events;
        }
        Result result;
        std::vector<cuda_detail::Tally> tallies(count);
        try {
            auto const summary = cuda_detail::transport(
                patch, job.dt, rays, cells, slopes, tallies, cuts, references);
            result.usedCuda = true;
            result.escaped = summary.escaped;
            result.converted = summary.converted;
            result.crossings = summary.crossings;
            result.underflows = summary.underflows;
            result.encounters = summary.encounters;
            result.conversions = summary.conversions;
        } catch (CudaTransportRetry const& error) {
            result.retry = error.what();
            return result;
        }
        for (uint32_t i = 0; i < count; ++i) {
            auto const& t = tallies[i];
            if (t.energy || t.incoming || t.momentum[0] || t.momentum[1] || t.momentum[2]) {
                result.deposits.push_back({i, {t.energy, t.momentum[0], t.momentum[1],
                    t.momentum[2], t.incoming, t.incomingMoment}});
            }
        }

        // The queue writes the input slot. Preserve that slot's original
        // census ID while dropping absorbed and escaped histories.
        result.rays = std::move(job.rays);
        std::size_t survivors = 0;
        for (std::size_t i = 0; i < rays.size(); ++i) {
            auto const& ray = rays[i];
            if (!ray.energy)
                continue;
            auto& dst = result.rays[survivors++];
            dst.index = result.rays[i].index;
            std::copy_n(ray.position, 3, dst.position.begin());
            std::copy_n(ray.direction, 3, dst.direction.begin());
            dst.cell = static_cast<uint32_t>(ray.cell);
            dst.energy = ray.energy;
            dst.random = ray.randomState;
            dst.remaining = ray.remaining;
            dst.events = ray.events;
        }
        result.rays.resize(survivors);
        return result;
    }

    // Build the CUDA view directly from the owner's HPX layout. The halo
    // needs dimensions for placement and interface resistance, but no faces.
    class CudaWorker final : public Worker {
        std::shared_ptr<cuda_detail::Patch> patch;
        std::size_t count, owned;
        Velocity lightSpeed;

        std::vector<cuda_detail::Material> material(Batch const& job) const {
            if (job.material.empty())
                return {};
            if (job.material.size() != count)
                throw std::logic_error("MCFLD CUDA material/patch size mismatch");
            std::vector<cuda_detail::Material> cells(count);
            for (std::size_t i = 0; i < count; ++i) {
                auto const& value = job.material[i];
                auto& cell = cells[i];
                cell.absorption = value[0];
                cell.scattering = value[1];
                cell.diffusion = value[2] == -1.;
                cell.fleck = cell.diffusion ? 0. : value[2];
                if (!(cell.fleck >= 0. && cell.fleck <= 1.) ||
                    !(cell.absorption >= 0. && cell.scattering >= 0.) ||
                    !std::isfinite(cell.absorption) || !std::isfinite(cell.scattering))
                    throw std::invalid_argument("Invalid MCFLD CUDA leaf material");
                VelocityVector velocity;
                for (int d = 0; d < 3; ++d) {
                    cell.velocity[d] = value[d + 3];
                    velocity[d] = make<Velocity>(value[d + 3]);
                }
                cell.gamma = radiation_frame::lorentzFactor(velocity, lightSpeed);
            }
            return cells;
        }

    public:
        explicit CudaWorker(Layout const& layout)
          : count(layout.keys.size())
          , owned(layout.faces.size())
          , lightSpeed(make<Velocity>(layout.speed)) {
            if (!owned || owned > count || count > 10000000 || layout.roots <= 0)
                throw std::logic_error("Invalid MCFLD CUDA patch size");
            auto const n = layout.roots;
            auto const width = layout.length / n;
            bool const periodic = Boundary(layout.boundary) == Boundary::periodic;
            cuda_detail::Geometry geometry{{n, n, n}, {}, {width, width, width}, layout.length,
                layout.speed, 0., periodic, Boundary(layout.boundary) == Boundary::outflow,
                static_cast<int>(owned)};
            std::copy_n(layout.lower.begin(), 3, geometry.lower);
            std::vector<cuda_detail::DeviceLeaf> leaves(count);
            for (std::size_t i = 0; i < count; ++i) {
                auto key = layout.keys[i];
                auto& leaf = leaves[i];
                for (auto& index : leaf.index) {
                    index = std::uint16_t(key & 0xffff);
                    key >>= 16;
                }
                int const level = static_cast<int>(key);
                if (level > 6)
                    throw std::logic_error("Invalid MCFLD CUDA patch level");
                leaf.units = std::uint8_t(64u >> level);
                if (i >= owned)
                    continue;
                for (int face = 0; face < 6; ++face) {
                    int const target = layout.faces[i][face];
                    // HPX stores the fan number, the device its scalar offset.
                    leaf.next[face] = target >= -1 ? target : -2 - 4 * (-2 - target);
                    if (periodic && leaf.index[face / 2] == (face % 2 ? (n << level) - 1 : 0))
                        leaf.wraps |= 1u << face;
                }
            }
            std::vector<int> fine;
            fine.reserve(4 * layout.fans.size());
            for (auto const& fan : layout.fans)
                fine.insert(fine.end(), fan.begin(), fan.end());
            patch = cuda_detail::makePatch(geometry, leaves, fine);
        }

        Result run(Batch& job) override {
            return runBatch(*patch, job, owned, count, material(job));
        }
    };
}    // namespace

Result runCutCuda(std::shared_ptr<cuda_detail::Patch>& patch, Batch& job,
    Grid const& grid, Config const& config, DiffusionFaces const& faces,
    std::vector<double> const& fleck, std::vector<VelocityVector> const& frame,
    std::size_t owned) {
    std::vector<cuda_detail::Material> cells;
    std::vector<cuda_detail::Slopes> slopes;
    cuda_detail::CutData cuts;
    if (!job.material.empty())
        stage(patch, grid, config, owned, &faces, fleck, frame, cells, slopes, cuts);
    if (!patch)
        throw std::logic_error("Missing MCFLD CUDA cut-cell patch");
    for (auto const& ray : job.rays)
        if (ray.cell >= owned || diffusionFraction(grid, ray.cell) == 1.)
            throw std::logic_error("MCFLD CUDA photon sent to an invalid leaf");
    return runBatch(*patch, job, owned, grid.size(), cells, slopes,
        job.material.empty() ? nullptr : &cuts);
}

std::shared_ptr<Worker> makeCudaWorker(Layout const& layout) {
    return std::make_shared<CudaWorker>(layout);
}

}    // namespace flight

}    // namespace mcfld
