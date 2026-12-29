#include <algorithm>
#include <array>
#include <atomic>
#include <cstdint>
#include <exception>
#include <limits>
#include <memory>
#include <mutex>
#include <numeric>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

#include <hpx/hpx.hpp>
#include <hpx/serialization/array.hpp>
#include <hpx/serialization/string.hpp>
#include <hpx/serialization/vector.hpp>

#include "distribution.hpp"
#include "flight.hpp"
#ifdef OCTOII_MCFLD_CUDA
#include "mcfld/cuda_transport.hpp"
#endif
#include "radiation_detail.hpp"

namespace mcfld {
namespace flight {
    Ray pack(Packet const& p, Ticket t, uint32_t cell) {
        return {{p.position[0].value(), p.position[1].value(), p.position[2].value()},
            p.direction, p.energy.value(), p.remaining.value(), p.randomState,
            cell, t.index, t.events};
    }

    Packet unpack(Ray const& ray, uint32_t cell) {
        Packet p;
        for (int d = 0; d < 3; ++d)
            p.position[d] = make<Length>(ray.position[d]);
        p.direction = ray.direction;
        p.energy = make<Energy>(ray.energy);
        p.remaining = make<Time>(ray.remaining);
        p.randomState = ray.random;
        p.cell = cell;
        return p;
    }
}    // namespace flight

// A patch only contains owned leaves followed by unique face neighbors.
// No worker constructs the full octree, its node index, or a global census.
struct TransportPatch final : flight::Worker {
    Config config;
    Grid grid;
    size_t owned;
    std::vector<VelocityVector> frame;
    std::vector<double> fleck;
    DiffusionFaces faces;
#ifdef OCTOII_MCFLD_CUDA
    std::shared_ptr<cuda_detail::Patch> device;
#endif

    static Config settings(flight::Layout const& data) {
        Config c;
        c.nx = c.ny = c.nz = data.roots;
        c.length = make<Length>(data.length);
        c.lightSpeed = make<Velocity>(data.speed);
        c.boundary = Boundary(data.boundary);
        if (data.shape[0]) {
            c.nx = data.shape[0];
            c.ny = data.shape[1];
            c.nz = data.shape[2];
        } else {
            c.amrLevels = 6;
        }
        c.subcellInterface = data.subcell;
        c.cuda = data.cuda;
        c.interfaceTailFraction = data.tail;
        if (data.affine)
            c.materialOpacity.model = OpacityModel::kramers;
        c.maxCells = 10000000;
        return c;
    }

    static std::shared_ptr<LeafMesh const> topology(flight::Layout& data) {
        auto m = std::make_shared<LeafMesh>();
        m->n_ = data.roots;
        m->periodic_ = Boundary(data.boundary) == Boundary::periodic;
        m->faces_ = std::move(data.faces);
        m->fans_ = std::move(data.fans);
        m->leaves.reserve(data.keys.size());
        for (auto key : data.keys) {
            Leaf leaf{};
            for (int& index : leaf.index) {
                index = int(key & 0xffff);
                key >>= 16;
            }
            leaf.level = int(key);
            m->deepest_ = std::max(m->deepest_, leaf.level);
            m->leaves.push_back(leaf);
        }
        return m;
    }

    explicit TransportPatch(flight::Layout& layout)
      : config(settings(layout))
      , grid(config, topology(layout), true)
      , owned(grid.mesh->faces_.size())
      , frame(grid.size())
      , fleck(grid.size()) {
        for (int d = 0; d < 3; ++d)
            grid.lower[d] = make<Length>(layout.lower[d]);
        if (layout.affine) {
            grid.absorptionExtinction.resize(grid.size());
            grid.scatteringExtinction.resize(grid.size());
        }
        // Except for prescribed cuts the material message contains rho*kappa.
        for (auto& g : grid.gas)
            g.density = make<Density>(1.);
    }

    flight::Result run(flight::Batch& job) override {
        if (!job.material.empty()) {
            bool const affine = usesMaterialOpacity(config);
            if (job.material.size() != grid.size() ||
                (config.subcellInterface && !affine && job.density.size() != grid.size()))
                throw std::logic_error("MCFLD material/patch size mismatch");
            for (size_t i = 0; i < grid.size(); ++i) {
                auto const& value = job.material[i];
                if (affine) {
                    grid.absorptionExtinction[i] = {make<Extinction>(value[0]), {}};
                    grid.scatteringExtinction[i] = {make<Extinction>(value[1]), {}};
                } else {
                    if (config.subcellInterface)
                        grid.gas[i].density = make<Density>(job.density[i]);
                    grid.kappaAbsorption[i] = make<MassOpacity>(value[0]);
                    grid.kappaScattering[i] = make<MassOpacity>(value[1]);
                }
                fleck[i] = value[2];
                grid.diffusion[i] = fleck[i] < 0;
                if (config.subcellInterface) {
                    grid.diffusionRegion[i] = {};
                    grid.diffusionRegion[i].fraction = grid.diffusion[i];
                }
                for (int d = 0; d < 3; ++d)
                    frame[i][d] = make<Velocity>(value[d + 3]);
            }
            for (auto const& p : job.slopes) {
                for (int d = 0; d < 3; ++d) {
                    grid.absorptionExtinction.at(p.cell).slope[d] = make<Extinction>(p.absorption[d]);
                    grid.scatteringExtinction.at(p.cell).slope[d] = make<Extinction>(p.scattering[d]);
                }
            }
            for (auto const& cut : job.cuts) {
                auto& region = grid.diffusionRegion.at(cut.cell);
                grid.diffusion[cut.cell] = 1;
                region.cut = true;
                region.fraction = cut.fraction;
                region.plane.normal = cut.normal;
                region.plane.offset = make<Length>(cut.offset);
                for (int d = 0; d < 3; ++d)
                    region.centroid[d] = make<Length>(cut.centroid[d]);
            }
            if (config.subcellInterface) {
                faces.clear();
                faces = buildEntryFaces(grid, config, owned);
            }
        }
#ifdef OCTOII_MCFLD_CUDA
        if (config.cuda)
            return flight::runCutCuda(device, job, grid, config, faces, fleck, frame, owned);
#endif
        std::vector<Packet> packets;
        std::vector<Ticket> tickets;
        packets.reserve(job.rays.size());
        tickets.reserve(job.rays.size());
        for (auto const& ray : job.rays) {
            if (ray.cell >= owned || diffusionFraction(grid, ray.cell) == 1.)
                throw std::logic_error("MCFLD photon sent to an invalid leaf");
            packets.push_back(flight::unpack(ray, ray.cell));
            tickets.push_back({ray.index, ray.events});
        }
        auto tally = tracePackets(grid, config, faces, packets, make<Time>(job.dt),
            fleck, frame, owned, &tickets, job.references);
        flight::Result result;
        result.escaped = tally.escaped.value();
        result.converted = tally.converted.value();
        result.crossings = tally.crossings;
        result.underflows = tally.interfaceUnderflowTerminations;
        result.encounters = tally.interfaceAnalogTailEncounters;
        result.conversions = tally.interfaceAnalogTailConversions;
        for (uint32_t i = 0; i < grid.size(); ++i) {
            auto const& m = tally.materialMomentum[i];
            if (tally.materialEnergy[i] != Energy{} || m != MomentumVector{} ||
                tally.incoming[i] != Energy{}) {
                result.deposits.push_back({i, {tally.materialEnergy[i].value(),
                    m[0].value(), m[1].value(), m[2].value(), tally.incoming[i].value(),
                    tally.incomingMoment[i].value()}});
            }
        }
        result.rays = std::move(job.rays);
        result.rays.resize(packets.size());
        for (size_t i = 0; i < packets.size(); ++i) {
            auto const& packet = packets[i];
            result.rays[i] = flight::pack(packet, tickets[i], uint32_t(packet.cell));
        }
        return result;
    }
};

namespace flight {
    // One batch per owner per round. Rounds drain before another replay
    // starts, so the frozen material is sent just once per receiving owner.
    Result march(Batch job) {
        static std::mutex guard;
        static std::unordered_map<uint64_t, std::shared_ptr<Worker>> cache;
        std::shared_ptr<Worker> patch;
        if (job.topology.roots) {
            if (job.topology.cuda) {
#ifdef OCTOII_MCFLD_CUDA
                if (job.topology.subcell)
                    patch = std::make_shared<TransportPatch>(job.topology);
                else
                    patch = makeCudaWorker(job.topology);
#else
                throw std::runtime_error("MCFLD CUDA worker unavailable in CPU build");
#endif
            } else {
                patch = std::make_shared<TransportPatch>(job.topology);
            }
        }
        {
            std::lock_guard lock(guard);
            if (job.close) {
                cache.erase(job.session);
                return {};
            }
            if (patch)
                cache[job.session] = patch;
            else
                patch = cache.at(job.session);
        }
        try {
            return patch->run(job);
        } catch (radiation_detail::RetryRadiationStep const& error) {
            Result result;
            result.retry = error.what();
            return result;
        }
    }
}    // namespace flight
}    // namespace mcfld

HPX_PLAIN_ACTION(mcfld::flight::march, mcfldFlightAction);
#ifdef OCTOII_MCFLD_CUDA
HPX_PLAIN_ACTION(mcfld::cudaTransportAvailable, mcfldCudaAvailableAction);
#endif

namespace mcfld {
void distributeHydro(HydroBatch& batch, std::vector<hpx::id_type> const& nodes);

namespace {

    uint64_t key(Leaf const& leaf) {
        uint64_t value = leaf.level;
        for (int d = 2; d >= 0; --d)
            value = (value << 16) | uint64_t(leaf.index[d]);
        return value;
    }

    // At most 128 roots and six refinements fit in 13 bits per coordinate.
    uint64_t ordering(Leaf const& leaf, Partition policy) {
        if (policy == Partition::level)
            return uint64_t(leaf.level);
        uint64_t value = 0;
        for (int d = 0; d < 3; ++d) {
            auto const x = uint64_t(leaf.index[d]) << (6 - leaf.level);
            if (policy == Partition::domain) {
                value = (value << 13) | x;
            } else {
                for (int bit = 0; bit < 13; ++bit)
                    value |= ((x >> bit) & 1) << (3 * bit + d);
            }
        }
        return value;
    }

    struct Shard {
        std::vector<uint32_t> global;
        size_t owned = 0;
        bool installed = false, touched = false, usedCuda = false;
    };

    struct Geometry {
        Position lower;
        Length length;
        Velocity speed;
        Boundary boundary;
        bool affine, subcell;
        double tail;

        bool operator==(Geometry const&) const = default;
    };

    void packMaterial(flight::Batch& batch, Shard const& shard, Grid const& grid,
        Config const& config, std::vector<double> const& fleck,
        std::vector<VelocityVector> const& frame) {
        bool const affine = usesMaterialOpacity(config) && (!grid.mesh || config.subcellInterface);
        bool const factors = config.subcellInterface && !affine;
        batch.material.reserve(shard.global.size());
        if (factors)
            batch.density.reserve(shard.global.size());
        for (uint32_t k = 0; k < shard.global.size(); ++k) {
            auto const i = shard.global[k];
            bool const cut = config.subcellInterface && grid.diffusionRegion[i].cut;
            if (cut) {
                auto const& r = grid.diffusionRegion[i];
                batch.cuts.push_back({k, r.fraction, r.plane.offset.value(), r.plane.normal,
                    {r.centroid[0].value(), r.centroid[1].value(), r.centroid[2].value()}});
            }
            std::array<double, 6> m;
            if (factors) {
                batch.density.push_back(grid.gas[i].density.value());
                m[0] = grid.kappaAbsorption[i].value();
                m[1] = grid.kappaScattering[i].value();
            } else {
                auto const a = radiation_detail::absorptionPolynomial(grid, config, i);
                auto const b = radiation_detail::scatteringPolynomial(grid, config, i);
                m[0] = a.mean.value();
                m[1] = b.mean.value();
                if (affine && (a.slope != Vector3<Extinction>{} || b.slope != Vector3<Extinction>{})) {
                    auto& p = batch.slopes.emplace_back();
                    p.cell = k;
                    for (int d = 0; d < 3; ++d) {
                        p.absorption[d] = a.slope[d].value();
                        p.scattering[d] = b.slope[d].value();
                    }
                }
            }
            m[2] = grid.diffusion[i] && !cut ? -1. : fleck[i];
            for (int d = 0; d < 3; ++d)
                m[d + 3] = frame[i][d].value();
            batch.material.push_back(m);
        }
    }

    class HpxDistribution final : public Distribution {
        Partition policy;
        bool cuda;
        unsigned diffusionSites = 0;
        std::vector<hpx::id_type> nodes = hpx::find_all_localities();
        uint64_t session;
        std::shared_ptr<LeafMesh const> current;
        std::array<int, 3> dimensions{};
        Geometry geometry{};
        std::vector<unsigned> owners;
        std::vector<uint32_t> local;
        std::vector<Shard> shards;

        flight::Layout build(Grid const& grid, Config const& c, unsigned site) {
            auto& shard = shards[site];
            shard.global.resize(shard.owned);
            flight::Layout data;
            data.cuda = cuda;
            data.roots = grid.nx;
            if (!grid.mesh)
                data.shape = dimensions;
            data.affine = geometry.affine && (!grid.mesh || geometry.subcell);
            data.subcell = geometry.subcell;
            data.tail = geometry.tail;
            data.length = c.length.value();
            data.speed = c.lightSpeed.value();
            data.boundary = int(c.boundary);
            for (int d = 0; d < 3; ++d)
                data.lower[d] = grid.lower[d].value();
            std::unordered_map<int, int> ghosts;
            auto translate = [&](int j) -> int {
                if (j < 0)
                    return -1;
                if (owners[j] == site)
                    return int(local[j]);
                auto [it, inserted] = ghosts.try_emplace(j, int(shard.global.size()));
                if (inserted)
                    shard.global.push_back(j);
                return it->second;
            };
            data.faces.resize(shard.owned);
            for (size_t i = 0; i < shard.owned; ++i) {
                auto const cell = shard.global[i];
                for (int axis = 0; axis < 3; ++axis) {
                    for (int side : {-1, 1}) {
                        int& face = data.faces[i][2 * axis + (side > 0)];
                        if (!grid.mesh) {
                            face = translate(grid.neighbor(cell, axis, side, c.boundary));
                            continue;
                        }
                        auto const adj = grid.adjacent(cell, axis, side);
                        if (adj.size() == 1) {
                            face = translate(adj.front());
                        } else {
                            face = -2 - int(data.fans.size());
                            auto& fan = data.fans.emplace_back();
                            for (int n = 0; n < 4; ++n)
                                fan[n] = translate(adj[n]);
                        }
                    }
                }
            }
            data.keys.reserve(shard.global.size());
            for (auto i : shard.global)
                data.keys.push_back(key(current ? current->leaves[i] : Leaf{grid.coordinates(i), 0}));
            return data;
        }

    public:
        HpxDistribution(Partition p, bool useCuda)
          : policy(p)
          , cuda(useCuda)
          , shards(nodes.size()) {
            if (nodes.size() < 2 || hpx::get_locality_id() != 0)
                throw std::invalid_argument("Distributed MCFLD needs two or more HPX localities");
            // A forced backend applies to every owner, including those that
            // receive their first packet only after a later mesh change.
            if (cuda) {
#ifdef OCTOII_MCFLD_CUDA
                std::vector<hpx::future<bool>> devices;
                devices.reserve(nodes.size());
                for (auto const& node : nodes)
                    devices.push_back(hpx::async<mcfldCudaAvailableAction>(node));
                hpx::wait_all(devices);
                for (auto& device : devices) {
                    if (!device.get())
                        throw std::runtime_error("Distributed MCFLD CUDA requires a usable device "
                                                 "on every HPX locality");
                }
#else
                throw std::invalid_argument("MCFLD CUDA requires a build with OCTOII_CUDA=ON");
#endif
            }
            static std::atomic<uint64_t> next{1};
            session = next++;
        }

        ~HpxDistribution() override {
            // The application releases its session while HPX is still running.
            // Cleanup is also needed on a failed stage or failed CSV write.
            for (unsigned site = 0; site < sites(); ++site) {
                if (shards[site].touched) {
                    try {
                        flight::Batch close;
                        close.session = session;
                        close.close = true;
                        hpx::async<mcfldFlightAction>(nodes[site], std::move(close)).get();
                    } catch (...) {
                        // A failed locality must not mask a numerical exception.
                    }
                }
            }
        }

        unsigned sites() const override {
            return unsigned(nodes.size());
        }

        unsigned cudaPacketSites() const override {
            return unsigned(std::count_if(shards.begin(), shards.end(),
                [](Shard const& shard) { return shard.usedCuda; }));
        }

        unsigned cudaDiffusionSites() const override {
            return diffusionSites;
        }

        std::vector<unsigned> const& ownership(Grid const& grid) override {
            std::array<int, 3> const shape{grid.nx, grid.ny, grid.nz};
            if (current == grid.mesh && dimensions == shape)
                return owners;
            if (cuda && !grid.mesh)
                throw std::invalid_argument("Distributed uniform MCFLD requires CPU transport");
            std::vector<std::pair<uint64_t, uint32_t>> order;
            // Level order on a uniform grid is already the native Cartesian
            // order. Avoid an extra sort and a grid-sized temporary there.
            if (grid.mesh || policy != Partition::level) {
                order.reserve(grid.size());
                for (uint32_t i = 0; i < grid.size(); ++i) {
                    // Uniform indices need no dyadic alignment shift.
                    auto const leaf = grid.mesh ? grid.mesh->leaves[i] : Leaf{grid.coordinates(i), 6};
                    order.emplace_back(ordering(leaf, policy), i);
                }
                std::sort(order.begin(), order.end());
            }
            for (auto& shard : shards) {
                shard.global.clear();
                shard.installed = false;
            }
            owners.resize(grid.size());
            local.resize(grid.size());
            unsigned const active = std::min<size_t>(sites(), grid.size());
            for (size_t k = 0; k < grid.size(); ++k) {
                uint32_t const i = order.empty() ? uint32_t(k) : order[k].second;
                unsigned const site = k * active / grid.size();
                owners[i] = site;
                auto& ids = shards[site].global;
                local[i] = uint32_t(ids.size());
                ids.push_back(i);
            }
            for (auto& shard : shards)
                shard.owned = shard.global.size();
            current = grid.mesh;
            dimensions = shape;
            return owners;
        }

        void hydro(HydroBatch& batch) override {
            distributeHydro(batch, nodes);
        }

        CgResult solve(Grid const& grid, DiffusionMatrix const& rows,
            std::vector<double> const& diagonal, std::vector<double>& values,
            double target, int iterations) override {
            auto const result = solveDiffusionHpx(rows, diagonal, values, target, iterations,
                ownership(grid), sites(), cuda);
            diffusionSites = std::max(diffusionSites, result.cudaSites);
            return result;
        }

        PacketTally stream(Grid const& grid, Config const& config, std::vector<Packet>& packets,
            Time dt, std::vector<double> const& fleck, std::vector<VelocityVector> const& frame,
            Diagnostics& diagnostics) override;
    };

    PacketTally HpxDistribution::stream(Grid const& grid, Config const& config,
        std::vector<Packet>& packets, Time dt, std::vector<double> const& fleck,
        std::vector<VelocityVector> const& frame, Diagnostics& diagnostics) {
        ownership(grid);
        Geometry const next{grid.lower, config.length, config.lightSpeed, config.boundary,
            usesMaterialOpacity(config), config.subcellInterface, config.interfaceTailFraction};
        if (geometry != next) {
            geometry = next;
            for (auto& shard : shards)
                shard.installed = false;
        }
        PacketTally tally(grid.size());
        if (packets.size() > std::numeric_limits<uint32_t>::max())
            throw std::length_error("MCFLD distributed census index overflow");
        // Keep each original photon immutable until census for analog tail
        // decisions. Only second and later flights need a reference on the wire.
        bool const tails = config.subcellInterface && config.interfaceTailFraction > 0.;
        std::vector<bool> survived(tails ? packets.size() : 0);
        std::vector<flight::Batch> work(sites());
        for (size_t i = 0; i < packets.size(); ++i) {
            auto& p = packets[i];
            work[owners[p.cell]].rays.push_back(flight::pack(p, {uint32_t(i), 0}, local[p.cell]));
            if (!tails)
                p.energy = Energy{};
        }

        std::vector<bool> sent(sites(), false);
        bool pending = !packets.empty();
        while (pending) {
            pending = false;
            std::vector<hpx::future<flight::Result>> jobs(sites());
            std::exception_ptr failure;
            try {
                for (unsigned s = 0; s < sites(); ++s) {
                    auto& batch = work[s];
                    if (batch.rays.empty())
                        continue;
                    auto& shard = shards[s];
                    batch.session = session;
                    batch.dt = dt.value();
                    if (!shard.installed)
                        batch.topology = build(grid, config, s);
                    if (!sent[s]) {
                        packMaterial(batch, shard, grid, config, fleck, frame);
                        sent[s] = true;
                    }
                    shard.touched = true;
                    jobs[s] = hpx::async<mcfldFlightAction>(nodes[s], std::move(batch));
                    batch = {};
                }
            } catch (...) {
                failure = std::current_exception();
            }
            // Drain every outstanding action before a retry can replace the
            // material. Merge in owner order and retain immutable census IDs.
            for (unsigned s = 0; s < sites(); ++s) {
                if (!jobs[s].valid())
                    continue;
                try {
                    auto result = jobs[s].get();
                    auto& shard = shards[s];
                    shard.installed = true;
                    if (!result.retry.empty())
                        throw radiation_detail::RetryRadiationStep(result.retry);
                    if (result.usedCuda != cuda)
                        throw std::logic_error("MCFLD packet owner used the wrong backend");
                    shard.usedCuda |= result.usedCuda;
                    tally.crossings += result.crossings;
                    tally.interfaceUnderflowTerminations += result.underflows;
                    tally.interfaceAnalogTailEncounters += result.encounters;
                    tally.interfaceAnalogTailConversions += result.conversions;
                    tally.escaped += make<Energy>(result.escaped);
                    tally.converted += make<Energy>(result.converted);
                    for (auto const& [cell, values] : result.deposits) {
                        auto const i = shard.global.at(cell);
                        tally.materialEnergy[i] += make<Energy>(values[0]);
                        for (int d = 0; d < 3; ++d)
                            tally.materialMomentum[i][d] += make<Momentum>(values[1 + d]);
                        tally.incoming[i] += make<Energy>(values[4]);
                        tally.incomingMoment[i] += make<Energy>(values[5]);
                    }
                    for (auto& ray : result.rays) {
                        auto const global = shard.global.at(ray.cell);
                        if (ray.remaining > 0.) {
                            if (owners[global] == s)
                                throw std::logic_error("MCFLD migration did not change owner");
                            ray.cell = local[global];
                            auto& destination = work[owners[global]];
                            destination.rays.push_back(ray);
                            if (tails) {
                                auto const& start = packets.at(ray.index);
                                destination.references.push_back({start.energy.value(), start.direction});
                            }
                            ++diagnostics.migrations;
                            pending = true;
                        } else {
                            packets.at(ray.index) = flight::unpack(ray, global);
                            if (tails)
                                survived[ray.index] = true;
                        }
                    }
                } catch (...) {
                    if (!failure)
                        failure = std::current_exception();
                }
            }
            if (failure)
                std::rethrow_exception(failure);
        }
        size_t count = 0;
        for (size_t i = 0; i < packets.size(); ++i) {
            if (tails ? survived[i] : packets[i].energy != Energy{}) {
                if (count != i)
                    packets[count] = packets[i];
                ++count;
            }
        }
        packets.resize(count);
        return tally;
    }
}    // namespace

std::shared_ptr<Distribution> makeDistribution(Partition partition, bool cuda) {
    return std::make_shared<HpxDistribution>(partition, cuda);
}

}    // namespace mcfld
