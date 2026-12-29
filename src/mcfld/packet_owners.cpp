#include <algorithm>
#include <array>
#include <atomic>
#include <cmath>
#include <cstdint>
#include <exception>
#include <limits>
#include <map>
#include <memory>
#include <mutex>
#include <optional>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include <boost/functional/hash.hpp>
#include <hpx/collectives/all_gather.hpp>
#include <hpx/collectives/create_communicator.hpp>
#include <hpx/hpx.hpp>
#include <hpx/serialization/array.hpp>
#include <hpx/serialization/vector.hpp>

#include "amr_collectives.hpp"
#include "mcfld/radiation_frame.hpp"
#include "packet_owners.hpp"
#include "packet_owners_routes.hpp"
#include "packet_owners_thermal.hpp"

namespace mcfld::mail {

using Rays = std::vector<flight::Ray>;

// The AMR driver enters one collective flight at a time. A sender can
// already be in the next round while a slower peer drains this one, but
// cannot lap it twice. Only a nonempty peer batch creates an action.
struct Inbox {
    std::mutex lock;
    std::vector<Rays> parcels;

    std::vector<Rays> take() {
        std::lock_guard guard(lock);
        return std::exchange(parcels, {});
    }

    Rays collect() {
        auto incoming = take();
        if (incoming.empty()) return {};
        if (incoming.size() == 1) return std::move(incoming.front());
        std::size_t size = 0;
        for (auto const &part : incoming) size += part.size();
        Rays result;
        result.reserve(size);
        for (auto &part : incoming) {
            result.insert(result.end(), part.begin(), part.end());
            Rays{}.swap(part);
        }
        return result;
    }
};

static std::array<Inbox, 2> slots;

void deliver(bool parity, Rays rays) {
    if (rays.empty() || rays.size() > PacketPatch::batchLimit)
        throw std::logic_error("Invalid MCFLD flight batch");
    auto &box = slots[parity];
    std::lock_guard guard(box.lock);
    box.parcels.push_back(std::move(rays));
}

// One field record per source leaf and destination owner, even when
// several newly refined children share that owner. Lengths, velocities,
// deposited energy and momentum use the same CGS convention as flight::Ray.
struct Field {
    std::array<std::uint16_t, 4> key; // x, y, z, level (at most 128 << 6)
    packet_thermal::Row material;
    double energy;
    Vec3 momentum;

    void serialize(auto &ar, unsigned) {
        ar & key & material & energy & momentum;
    }

    Leaf source() const { return {{key[0], key[1], key[2]}, key[3]}; }
};

struct Migration {
    std::vector<Field> fields;
    Rays rays;

    std::size_t size() const { return fields.size() + rays.size(); }
    std::size_t bytes() const {
        return fields.size() * PacketPatch::fieldBytes + rays.size() * PacketPatch::rayBytes;
    }
    void serialize(auto &ar, unsigned) { ar & fields & rays; }
};

// One collective regrid between flights. Keep batches separate so that
// arrivals never copy or reallocate earlier packets under the lock.
static std::mutex migrationLock;
static std::vector<Migration> pending;

void receive(Migration batch) {
    if (!batch.size() || batch.size() > PacketPatch::batchLimit)
        throw std::logic_error("Invalid MCFLD migration batch");
    std::lock_guard guard(migrationLock);
    pending.push_back(std::move(batch));
}

static std::vector<Migration> take() {
    std::lock_guard guard(migrationLock);
    return std::exchange(pending, {});
}

// Read-only between the peak and completion votes. Each requester has a
// deduplicated face stencil, including all four members of a split face.
struct Sample {
    double density = 0., radiation = 0.;
};

struct Source {
    std::unordered_map<std::uint32_t, std::uint32_t> const &local;
    std::vector<Sample> const &samples;
};

static std::atomic<Source const *> active{nullptr};

std::vector<double> faceValues(std::vector<std::uint32_t> const &ids, bool density, bool radiation) {
    auto const *source = active.load(std::memory_order_acquire);
    if (!source || ids.empty() || ids.size() > PacketPatch::batchLimit || !(density || radiation))
        throw std::invalid_argument("Invalid MCFLD face request");
    std::vector<double> result;
    result.reserve(ids.size() * (density + radiation));
    for (auto id : ids) {
        auto const &v = source->samples[source->local.at(id)];
        if (density) result.push_back(v.density);
        if (radiation) result.push_back(v.radiation);
    }
    return result;
}

} // namespace mcfld::mail

HPX_PLAIN_ACTION(mcfld::mail::faceValues, mcfldMarkerFaceAction);
HPX_PLAIN_ACTION(mcfld::mail::deliver, mcfldDeliverPacketsAction);
HPX_PLAIN_ACTION(mcfld::mail::receive, mcfldMigrateCensusAction);

namespace mcfld {
namespace d = amr::distributed;

namespace {

void addLeaf(std::size_t &signature, Leaf const &leaf, unsigned owner) {
    for (int j : leaf.index) boost::hash_combine(signature, j);
    boost::hash_combine(signature, leaf.level);
    boost::hash_combine(signature, owner);
}

void addGeometry(std::size_t &signature, Config const &config, Grid const &grid) {
    // A face across a periodic seam and a physical wall can have identical
    // leaf keys. The sphere also shifts the physical box at fixed length.
    boost::hash_combine(signature, static_cast<unsigned>(grid.boundary));
    for (auto const &x : grid.lower) boost::hash_combine(signature, x.value());
    boost::hash_combine(signature, config.nx);
    boost::hash_combine(signature, config.length.value());
    boost::hash_combine(signature, config.lightSpeed.value());
    boost::hash_combine(signature, config.amrLevels);
    boost::hash_combine(signature, usesMaterialOpacity(config));
    // maxCells is an owner-local storage budget, checked on the candidate.
}

void agree(std::size_t signature, std::exception_ptr failure) {
    // All ranks must make the same decision. Reduce both extrema of
    // each half of the signature without rounding through a double.
    double const lo = failure ? -1. : double(std::uint32_t(signature));
    double const hi = double(std::uint64_t(signature) >> 32);
    auto const setup = d::maximum({lo, -lo, hi, -hi});
    if (setup[1] > 0 || setup[0] != -setup[1] || setup[2] != -setup[3]) {
        if (failure) std::rethrow_exception(failure);
        throw std::runtime_error("Invalid or inconsistent MCFLD regrid");
    }
}

} // namespace

std::shared_ptr<LeafMesh const> PacketPatch::topology(
    LeafMesh const &mesh, std::span<unsigned const> owners) {
    validateConfig(config_);
    if (!config_.amrLevels || config_.mode != RadiationMode::imc || config_.cuda ||
        config_.subcellInterface || !packet_thermal::validModel(config_) || config_.distribution ||
        !mesh.compatible(config_.nx, config_.boundary == Boundary::periodic, config_.amrLevels) ||
        mesh.leaves.size() != owners.size() || owners.size() > config_.maxCells) {
        throw std::invalid_argument("Expected a supported MCFLD IMC octree");
    }

    auto const rank = d::rank(), sites = d::sites();
    auto patch = std::make_shared<LeafMesh>();
    patch->n_ = mesh.n_;
    patch->periodic_ = mesh.periodic_;
    auto append = [&](std::uint32_t i) {
        auto const leaf = mesh.leaves[i];
        patch->deepest_ = std::max(patch->deepest_, leaf.level);
        patch->leaves.push_back(leaf);
    };
    for (std::uint32_t i = 0; i < owners.size(); ++i) {
        addLeaf(signature_, mesh.leaves[i], owners[i]);
        if (owners[i] >= sites)
            throw std::invalid_argument("Unknown MCFLD leaf owner");
        if (owners[i] == rank) {
            local_.emplace(i, global_.size());
            global_.push_back(i);
            append(i);
        }
    }

    // Native tracePackets stops at the first face whose destination is
    // outside the owned prefix. Ghost geometry suffices to position the ray.
    std::unordered_map<int, int> ghosts;
    auto translate = [&](int j) -> int {
        if (j < 0) return -1;
        if (owners[j] == rank) return int(local_.at(j));
        auto const [it, inserted] = ghosts.try_emplace(j, int(patch->leaves.size()));
        if (inserted) {
            remote_.push_back({std::uint32_t(j), owners[j]});
            append(j);
        }
        return it->second;
    };
    patch->faces_.resize(global_.size());
    for (std::size_t i = 0; i < global_.size(); ++i) {
        for (int axis = 0; axis < 3; ++axis) {
            for (int side : {-1, 1}) {
                auto const adjacent = mesh.adjacent(global_[i], axis, side);
                int &face = patch->faces_[i][2 * axis + (side > 0)];
                if (adjacent.size() == 1) {
                    face = translate(adjacent.front());
                } else {
                    face = -2 - int(patch->fans_.size());
                    auto &fan = patch->fans_.emplace_back();
                    std::transform(adjacent.begin(), adjacent.end(), fan.begin(), translate);
                }
            }
        }
    }
    return patch;
}

PacketPatch::PacketPatch(Config const &config, LeafMesh const &mesh, std::span<unsigned const> owners)
  : config_(config)
  , grid_(config_, topology(mesh, owners)) {
    if (coupled()) {
        if (packet_thermal::illuminated(config_)) normalizeSource(mesh);
        grid_.absorptionExtinction.resize(global_.size());
        grid_.scatteringExtinction.resize(global_.size());
    } else {
        for (auto &gas : grid_.gas) gas.density = make<Density>(1.);
    }
}

namespace {

void order(mail::Rays &rays) {
    std::ranges::sort(rays, {}, &flight::Ray::index);
    for (std::size_t i = 1; i < rays.size(); ++i)
        if (rays[i].index == rays[i - 1].index)
            throw std::invalid_argument("Duplicate MCFLD packet ID");
}

void validate(flight::Ray const &ray, Grid const &grid, std::size_t cell, Time dt) {
    if (!(ray.energy > 0. && std::isfinite(ray.energy) &&
            ray.remaining >= 0. && ray.remaining <= dt.value() &&
            std::abs(radiation_frame::dot(ray.direction, ray.direction) - 1.) < 1.e-10))
        throw std::invalid_argument("Invalid MCFLD packet state");
    auto const width = grid.spacing(cell);
    auto const index = grid.coordinates(cell);
    for (int d = 0; d < 3; ++d) {
        auto const x = make<Length>(ray.position[d]);
        if (!(x >= grid.lower[d] + double(index[d]) * width[d] &&
                x <= grid.lower[d] + double(index[d] + 1) * width[d]))
            throw std::invalid_argument("MCFLD packet is outside its leaf");
    }
}

void checkMedium(PacketPatch::Medium const &m, Velocity speed) {
    if (!(m.density > Density{} && isfinite(m.density) &&
            m.absorption >= Extinction{} && isfinite(m.absorption) &&
            m.scattering >= Extinction{} && isfinite(m.scattering) &&
            m.fleck >= 0. && m.fleck <= 1.))
        throw std::invalid_argument("Invalid MCFLD frozen opacity");
    radiation_frame::lorentzFactor(m.frame, speed);
}

void checkTally(PacketTally const &tally, std::size_t size) {
    if (tally.materialEnergy.size() != size || tally.materialMomentum.size() != size ||
        !isfinite(tally.escaped) || tally.escaped < Energy{} || tally.converted != Energy{})
        throw std::invalid_argument("Invalid MCFLD streaming tally");
    for (std::size_t i = 0; i < size; ++i) {
        if (!isfinite(tally.materialEnergy[i]))
            throw std::invalid_argument("Nonfinite MCFLD deposit");
        for (auto const &p : tally.materialMomentum[i])
            if (!isfinite(p)) throw std::invalid_argument("Nonfinite MCFLD recoil");
    }
}

void accumulate(PacketTally &total, PacketTally const &part) {
    if (part.crossings > std::numeric_limits<std::size_t>::max() - total.crossings)
        throw std::overflow_error("MCFLD crossing counter overflow");
    total.escaped += part.escaped;
    total.crossings += part.crossings;
    for (std::size_t i = 0; i < total.materialEnergy.size(); ++i) {
        total.materialEnergy[i] += part.materialEnergy[i];
        for (int d = 0; d < 3; ++d)
            total.materialMomentum[i][d] += part.materialMomentum[i][d];
    }
}

} // namespace

PacketPatch::Result PacketPatch::stream(
    std::span<Medium const> material, std::span<flight::Ray const> input, Time dt) {
    return trace(material, input, dt, nullptr);
}

PacketPatch::Result PacketPatch::resume(
    std::span<Medium const> material, Result const &current, Time dt) {
    auto result = trace(material, current.census, dt, &current.tally);
    result.injected = current.injected;
    return result;
}

PacketPatch::Result PacketPatch::trace(std::span<Medium const> material,
    std::span<flight::Ray const> input, Time dt, PacketTally const *carry, mail::Rays work) {
    std::vector<double> fleck;
    std::vector<VelocityVector> frame;
    std::vector<hpx::id_type> nodes;
    std::optional<Result> result;
    std::exception_ptr failure;
    try {
        for (auto &slot : mail::slots) slot.take();
        if (!(dt > Time{} && isfinite(dt)) || material.size() != global_.size())
            throw std::invalid_argument("Invalid MCFLD interval or material shape");
        result.emplace(global_.size());
        fleck.resize(grid_.size());
        frame.resize(grid_.size());
        for (std::size_t i = 0; i < material.size(); ++i) {
            auto const &m = material[i];
            checkMedium(m, config_.lightSpeed);
            grid_.kappaAbsorption[i] = m.absorption / grid_.gas[i].density;
            grid_.kappaScattering[i] = m.scattering / grid_.gas[i].density;
            if (coupled()) {
                grid_.absorptionExtinction[i].mean = m.absorption;
                grid_.scatteringExtinction[i].mean = m.scattering;
            }
            fleck[i] = m.fleck;
            frame[i] = m.frame;
        }
        if (!input.empty()) work.assign(input.begin(), input.end());
        if (carry) {
            checkTally(*carry, global_.size());
            accumulate(result->tally, *carry);
            for (auto &ray : work) {
                if (ray.remaining != 0.)
                    throw std::invalid_argument("Unfinished MCFLD census");
                ray.remaining = dt.value();
                ray.events = 0;
            }
        }
        if (d::sites() > 1) nodes = hpx::find_all_localities();
    } catch (...) {
        failure = std::current_exception();
    }
    // This opening fence also prevents an early send into an old inbox.
    auto const setup = d::maximum({double(bool(failure)), dt.value(), -dt.value(), 0});
    if (setup[0] || setup[1] != -setup[2]) {
        if (failure) std::rethrow_exception(failure);
        throw std::runtime_error("MCFLD peer rejected frozen material");
    }

    bool parity = false, initial = true;
    for (;;) {
        auto const previous = result->sent;
        std::map<unsigned, mail::Route<mail::Rays>> outgoing;
        try {
            if (!initial) {
                work = mail::slots[!parity].collect();
                result->received += work.size();
            }
            order(work);
            std::vector<Packet> packets;
            std::vector<Ticket> tickets;
            packets.reserve(work.size());
            tickets.reserve(work.size());
            for (auto const &ray : work) {
                auto const cell = local_.at(ray.cell);
                validate(ray, grid_, cell, dt);
                if (initial && ray.events)
                    throw std::invalid_argument("Expected a fresh MCFLD flight history");
                if (ray.remaining == 0.) {
                    result->census.push_back(ray);
                } else {
                    if (!initial) ++result->resumed;
                    packets.push_back(flight::unpack(ray, cell));
                    tickets.push_back({ray.index, ray.events});
                }
            }
            mail::Rays{}.swap(work);
            if (!packets.empty()) {
                auto const tally = tracePackets(grid_, config_, {}, packets, dt, fleck, frame,
                    global_.size(), &tickets);
                accumulate(result->tally, tally);
            }

            auto send = [&](unsigned peer, auto &route) {
                route.post([&](mail::Rays batch) {
                    result->largestBatch = std::max(result->largestBatch, batch.size());
                    ++result->batches;
                    return hpx::async<mcfldDeliverPacketsAction>(
                        nodes.at(peer), parity, std::move(batch));
                });
            };
            for (std::size_t i = 0; i < packets.size(); ++i) {
                auto const &p = packets[i];
                if (p.cell < global_.size()) {
                    if (p.remaining != Time{})
                        throw std::logic_error("Unfinished local MCFLD flight");
                    result->census.push_back(flight::pack(p, tickets[i], global_[p.cell]));
                } else {
                    // A face wins a tie with the census time. Such a packet
                    // belongs to the new owner even though it needs no work.
                    auto const route = remote_.at(p.cell - global_.size());
                    auto &dest = outgoing[route.owner];
                    dest.batch.push_back(flight::pack(p, tickets[i], route.cell));
                    if (dest.batch.size() == batchLimit) send(route.owner, dest);
                    ++result->sent;
                    if (p.remaining == Time{}) ++result->terminal;
                }
            }
            for (auto &[peer, dest] : outgoing) send(peer, dest);
            result->peakPeers = std::max(result->peakPeers, outgoing.size());
        } catch (...) {
            failure = std::current_exception();
        }
        mail::drain(outgoing, failure);
        // Vote on actual sends, including rounds without partial parcels.
        auto const vote = d::maximum({packet_thermal::severity(failure),
            double(result->sent != previous), 0, 0});
        if (vote[0]) {
            mail::slots[parity].take();
            packet_thermal::reject(vote[0], failure, "MCFLD flight rejected by another owner");
        }
        if (!vote[1]) break;
        ++result->handoffRounds;
        initial = false;
        parity = !parity;
    }
    try {
        order(result->census);
        checkTally(result->tally, global_.size());
    } catch (...) {
        failure = std::current_exception();
    }
    if (d::maximum({double(bool(failure)), 0, 0, 0})[0]) {
        if (failure) std::rethrow_exception(failure);
        throw std::runtime_error("MCFLD census rejected by another owner");
    }
    return std::move(*result);
}

namespace {

Leaf child(Leaf leaf, int octant) {
    for (int d = 0; d < 3; ++d)
        leaf.index[d] = 2 * leaf.index[d] + ((octant >> d) & 1);
    ++leaf.level;
    return leaf;
}

// The native adaptation pass can copy, collapse a complete sibling
// family, or replace a leaf with its eight children. Disallow skipped levels.
void overlaps(LeafMesh const &mesh, Leaf const &old, auto const &visit) {
    auto const dest = mesh.locate(old.index, old.level);
    int const change = mesh.leaves[dest].level - old.level;
    if (change == 0 || change == -1) {
        visit(dest, change);
        return;
    }
    if (change != 1) throw std::invalid_argument("Nonadjacent MCFLD regrid levels");
    for (int n = 0; n < 8; ++n) {
        auto const key = child(old, n);
        auto const i = mesh.locate(key.index, key.level);
        if (mesh.leaves[i] != key) throw std::invalid_argument("Incomplete MCFLD split");
        visit(i, 1);
    }
}

mail::Field field(Leaf const &leaf, PacketPatch::Medium const &m,
    PacketTally const &tally, std::size_t i, std::span<Conserved const> gas) {
    mail::Field f{};
    f.key[3] = std::uint16_t(leaf.level);
    f.material = gas.empty() ? packet_thermal::pack(m) : packet_thermal::pack(gas[i]);
    f.energy = tally.materialEnergy[i].value();
    for (int d = 0; d < 3; ++d) {
        f.key[d] = std::uint16_t(leaf.index[d]);
        f.momentum[d] = tally.materialMomentum[i][d].value();
    }
    return f;
}

// A single byte tracks complete destination coverage. Only restricted
// families need staging, to sum siblings in native octant order regardless
// of the cut, old leaf numbering or order of arrival.
struct Assembly {
    PacketPatch::Transfer &next;
    std::vector<unsigned char> coverage;
    std::map<std::size_t, std::array<mail::Field, 8>> families;

    Config const &config;
    std::span<Conserved> gas;
    Assembly(PacketPatch::Transfer &transfer, Config const &c, std::span<Conserved> g)
      : next(transfer), coverage(transfer.material.size()), config(c), gas(g) {}

    void accept(std::size_t i, int change, mail::Field const &f) {
        auto &mask = coverage[i];
        if (change < 0) {
            int const octant = (f.key[0] & 1) | ((f.key[1] & 1) << 1) | ((f.key[2] & 1) << 2);
            if (mask & (1 << octant)) throw std::invalid_argument("Duplicate MCFLD sibling");
            mask |= 1 << octant;
            families[i][octant] = f;
            return;
        }
        if (mask) throw std::invalid_argument("Duplicate MCFLD destination");
        mask = 255;
        auto &m = next.material[i];
        auto &t = next.state.tally;
        if (!gas.empty()) {
            gas[i] = packet_thermal::unpack(f.material);
            m = packet_thermal::medium(gas[i], config);
        } else {
            m = packet_thermal::prescribed(f.material);
        }
        double const fraction = change ? .125 : 1.;
        t.materialEnergy[i] = make<Energy>(fraction * f.energy);
        for (int d = 0; d < 3; ++d) {
            t.materialMomentum[i][d] = make<Momentum>(fraction * f.momentum[d]);
        }
    }

    void finish(Velocity speed) {
        for (auto mask : coverage)
            if (mask != 255) throw std::invalid_argument("Uncovered MCFLD destination");
        auto &t = next.state.tally;
        for (auto const &[i, family] : families) {
            auto &m = next.material[i];
            if (!gas.empty()) {
                gas[i] = packet_thermal::restrictGas(family);
                m = packet_thermal::medium(gas[i], config);
                for (auto const &f : family) {
                    t.materialEnergy[i] += make<Energy>(f.energy);
                    for (int a = 0; a < 3; ++a)
                        t.materialMomentum[i][a] += make<Momentum>(f.momentum[a]);
                }
                continue;
            }
            // Equal volumes. Restrict density and momentum, the two IMC rates
            // (sigma_a and f sigma_a), and sum extensive deposits intact.
            double effective = 0., meanFleck = 0.;
            m.density = Density{};
            MomentumDensityVector momentum{};
            for (auto const &f : family) {
                auto const sub = packet_thermal::prescribed(f.material);
                m.density += .125 * sub.density;
                double const weight = .125 * sub.absorption.value();
                m.absorption += make<Extinction>(weight);
                m.scattering += .125 * sub.scattering;
                effective = std::fma(weight, sub.fleck, effective);
                meanFleck += .125 * sub.fleck;
                t.materialEnergy[i] += make<Energy>(f.energy);
                for (int d = 0; d < 3; ++d) {
                    momentum[d] += (.125 * sub.density) * sub.frame[d];
                    t.materialMomentum[i][d] += make<Momentum>(f.momentum[d]);
                }
            }
            for (int d = 0; d < 3; ++d) m.frame[d] = momentum[d] / m.density;
            m.fleck = m.absorption > Extinction{} ? effective / m.absorption.value() : meanFleck;
            checkMedium(m, speed);
        }
        checkTally(t, coverage.size());
    }
};

} // namespace

PacketPatch::Transfer PacketPatch::regrid(LeafMesh const &mesh, std::span<unsigned const> owners,
    std::span<Medium const> material, Result const &current,
    std::span<Conserved const> evolved) const {
    std::optional<Transfer> next;
    std::optional<Assembly> assembly;
    std::exception_ptr failure;
    std::size_t signature = 0;
    auto const rank = d::rank();
    try {
        mail::take();
        if (material.size() != global_.size())
            throw std::invalid_argument("Invalid MCFLD remap field count");
        checkTally(current.tally, global_.size());
        next.emplace(std::make_unique<PacketPatch>(config_, mesh, owners));
        if (evolved.size() != (coupled() ? global_.size() : 0))
            throw std::invalid_argument("Invalid MCFLD conserved field count");
        assembly.emplace(*next, config_, std::span(next->patch->grid_.gas).first(
            coupled() ? next->material.size() : 0));
        next->state.injected = current.injected;
        next->state.tally.escaped = current.tally.escaped;
        next->state.tally.crossings = current.tally.crossings;
        signature = next->patch->signature_;
        boost::hash_combine(signature, signature_);
        addGeometry(signature, config_, grid_);
    } catch (...) {
        failure = std::current_exception();
    }
    agree(signature, failure);

    auto const &local = next->patch->local_;
    std::map<unsigned, mail::Route<mail::Migration>> outgoing;
    try {
        std::vector<hpx::id_type> nodes;
        auto send = [&](unsigned peer, auto &dest) {
            dest.post([&](mail::Migration batch) {
                if (nodes.empty()) nodes = hpx::find_all_localities();
                next->largestBatch = std::max(next->largestBatch, batch.size());
                next->bytes += batch.bytes();
                ++next->batches;
                return hpx::async<mcfldMigrateCensusAction>(nodes.at(peer), std::move(batch));
            });
        };
        for (std::size_t i = 0; i < global_.size(); ++i) {
            auto const &old = grid_.mesh->leaves[i];
            checkMedium(material[i], config_.lightSpeed);
            auto const f = field(old, material[i], current.tally, i, evolved);
            std::array<unsigned, 8> peers;
            auto end = peers.begin();
            overlaps(mesh, old, [&](std::size_t target, int change) {
                unsigned const peer = owners[target];
                if (peer == rank) {
                    assembly->accept(local.at(target), change, f);
                } else if (std::find(peers.begin(), end, peer) == end) {
                    *end++ = peer;
                    auto &dest = outgoing[peer];
                    dest.batch.fields.push_back(f);
                    if (dest.batch.size() == batchLimit) send(peer, dest);
                    ++next->fieldsSent;
                }
            });
        }

        for (auto ray : current.census) {
            auto const i = local_.at(ray.cell);
            validate(ray, grid_, i, Time{});
            // Match Radiation::regrid, including equality at a split plane.
            // Never resample or consume a random draw at adaptation.
            auto const &old = grid_.mesh->leaves[i];
            auto const center = grid_.center(i);
            int octant = 0;
            for (int a = 0; a < 3; ++a)
                octant |= int(ray.position[a] >= center[a].value()) << a;
            auto const key = child(old, octant);
            ray.cell = mesh.locate(key.index, key.level);
            unsigned const peer = owners[ray.cell];
            if (peer == rank) {
                next->state.census.push_back(ray);
            } else {
                auto &dest = outgoing[peer];
                dest.batch.rays.push_back(ray);
                if (dest.batch.size() == batchLimit) send(peer, dest);
                ++next->raysSent;
            }
        }
        for (auto &[peer, dest] : outgoing) send(peer, dest);
        next->peers = outgoing.size();
    } catch (...) {
        failure = std::current_exception();
    }
    mail::drain(outgoing, failure);
    // All deliveries are complete, including on a failed attempt.
    auto const rejected = d::maximum({double(bool(failure)), 0, 0, 0})[0];
    auto batches = mail::take();
    if (rejected) {
        if (failure) std::rethrow_exception(failure);
        throw std::runtime_error("MCFLD peer rejected remap source");
    }
    try {
        auto &census = next->state.census;
        for (auto &batch : batches) {
            next->fieldsReceived += batch.fields.size();
            next->raysReceived += batch.rays.size();
            for (auto const &f : batch.fields) {
                overlaps(mesh, f.source(), [&](std::size_t target, int change) {
                    if (owners[target] == rank) assembly->accept(local.at(target), change, f);
                });
            }
            // The final ID sort makes arrival order immaterial. Retain
            // the larger buffer and release each consumed batch promptly.
            if (batch.rays.capacity() > census.capacity()) census.swap(batch.rays);
            census.insert(census.end(), batch.rays.begin(), batch.rays.end());
            batch = {};
        }
        assembly->finish(config_.lightSpeed);
        order(census);
        for (auto const &ray : census)
            validate(ray, next->patch->grid_, local.at(ray.cell), Time{});
    } catch (...) {
        failure = std::current_exception();
    }
    if (d::maximum({double(bool(failure)), 0, 0, 0})[0]) {
        if (failure) std::rethrow_exception(failure);
        throw std::runtime_error("MCFLD peer rejected remap destination");
    }
    return std::move(*next);
}

namespace {

using Mark = PacketPatch::Mark;
using Tags = std::vector<unsigned char>;

void vote(std::exception_ptr failure, char const *message) {
    if (d::maximum({double(bool(failure)), 0, 0, 0})[0]) {
        if (failure) std::rethrow_exception(failure);
        throw std::runtime_error(message);
    }
}

// Owner indices are ordered by global cell. No geometry, indices, or
// physical fields are needed in this collective, just two bits per leaf.
std::vector<Tags> share(Tags tags) {
    std::vector<Tags> result;
    if (d::sites() == 1) {
        result.push_back(std::move(tags));
        return result;
    }
    namespace c = hpx::collectives;
    static std::size_t epoch = 0; // One ordered AMR driver per locality.
    auto const name = "/octoII/mcfld/marks/" + std::to_string(++epoch) + "/";
    auto const comm = c::create_communicator(name.c_str(),
        c::num_sites_arg{d::sites()}, c::this_site_arg{d::rank()});
    return c::all_gather(comm, std::move(tags),
        c::this_site_arg{d::rank()}, c::generation_arg{1}).get();
}

// Same complete-family test, leaf ordering, balancing and no-op rule as
// adaptMesh. The IMC pilot has no diffusion leaves to mix.
std::shared_ptr<LeafMesh const> rebuild(std::shared_ptr<LeafMesh const> const &mesh,
    std::span<unsigned const> owners, Config const &config, std::vector<Tags> const &all) {
    auto const &leaves = mesh->leaves;
    enum Decision : unsigned char { keep, refine, eligible, collapse, remove };
    std::vector<Decision> tag(owners.size());
    std::vector<std::size_t> offset(all.size());
    std::size_t count = owners.size();
    for (std::size_t i = 0; i < tag.size(); ++i) {
        auto const peer = owners[i];
        auto const n = offset.at(peer)++;
        auto const code = (all[peer].at(n / 4) >> (2 * (n % 4))) & 3;
        if (code > eligible) throw std::logic_error("Invalid MCFLD mark");
        tag[i] = Decision(code);
        if (tag[i] == refine) count += 7;
    }
    for (std::size_t i = 0; i < tag.size(); ++i) {
        if (tag[i] != eligible) continue;
        auto parent = leaves[i];
        auto &x = parent.index;
        if ((x[0] | x[1] | x[2]) & 1) continue;
        for (int &j : x) j /= 2;
        --parent.level;
        std::array<std::size_t, 8> family;
        bool complete = true;
        for (int n = 0; n < 8; ++n) {
            auto const key = child(parent, n);
            auto const id = mesh->locate(key.index, key.level);
            if (leaves[id] != key || tag[id] != eligible) {
                complete = false;
                break;
            }
            family[n] = id;
        }
        if (!complete) continue;
        for (auto id : family) tag[id] = remove;
        tag[i] = collapse;
        count -= 7;
    }
    if (count > config.maxCells) throw std::length_error("MCFLD adaptation exceeds leaf limit");
    if (std::none_of(tag.begin(), tag.end(), [](auto t) { return t == refine || t == collapse; }))
        return mesh;
    std::vector<Leaf> target;
    target.reserve(count);
    for (std::size_t i = 0; i < tag.size(); ++i) {
        auto leaf = leaves[i];
        if (tag[i] == refine) {
            for (int n = 0; n < 8; ++n) target.push_back(child(leaf, n));
        } else if (tag[i] != remove) {
            if (tag[i] == collapse) {
                for (int &j : leaf.index) j /= 2;
                --leaf.level;
            }
            target.push_back(leaf);
        }
    }
    auto candidate = LeafMesh::build(config.nx, config.boundary == Boundary::periodic,
        std::move(target), config.maxCells);
    if (candidate->leaves.size() == leaves.size() &&
        std::all_of(leaves.begin(), leaves.end(), [&](Leaf const &leaf) {
            return candidate->leaves[candidate->locate(leaf.index, leaf.level)] == leaf;
        }))
        return mesh;
    return candidate;
}

} // namespace

PacketPatch::Adaptation PacketPatch::adapt(std::shared_ptr<LeafMesh const> const &mesh,
    std::span<unsigned const> owners, std::span<Medium const> material,
    Result const &current, bool initial) const {
    Adaptation result;
    std::vector<mail::Sample> samples;
    std::exception_ptr failure;
    std::size_t signature = 0;
    double rho = 0., energy = 0., minimum = std::numeric_limits<double>::max();
    try {
        if (!mesh || owners.size() != mesh->leaves.size() || material.size() != global_.size() ||
            !mesh->compatible(config_.nx, config_.boundary == Boundary::periodic, config_.amrLevels))
            throw std::invalid_argument("Invalid MCFLD marker input");
        for (std::size_t i = 0; i < owners.size(); ++i)
            addLeaf(signature, mesh->leaves[i], owners[i]);
        if (signature != signature_) throw std::invalid_argument("Stale MCFLD marker directory");
        boost::hash_combine(signature, config_.amrThreshold);
        addGeometry(signature, config_, grid_);
        boost::hash_combine(signature, initial);
        checkTally(current.tally, global_.size());
        samples.resize(grid_.size());
        for (std::size_t i = 0; i < material.size(); ++i) {
            checkMedium(material[i], config_.lightSpeed);
            double const value = material[i].density.value();
            samples[i].density = value;
            rho = std::max(rho, value);
            minimum = std::min(minimum, value);
        }
        // Match updateCensus: divide by volume before applying both
        // Doppler factors. Accepted results are already in packet ID order.
        std::optional<std::uint32_t> last;
        auto deposit = [&](flight::Ray const &ray) {
            if (last == ray.index) throw std::invalid_argument("Duplicate MCFLD census ID");
            last = ray.index;
            auto const i = local_.at(ray.cell);
            validate(ray, grid_, i, Time{});
            double const factor = radiation_frame::doppler(
                ray.direction, material[i].frame, config_.lightSpeed);
            double const density = ray.energy / grid_.cellVolume(i).value();
            auto &value = samples[i].radiation;
            value += (factor * factor) * density;
            if (!std::isfinite(value)) throw std::overflow_error("MCFLD marker census overflow");
            energy = std::max(energy, value);
        };
        if (std::ranges::is_sorted(current.census, {}, &flight::Ray::index)) {
            for (auto const &ray : current.census) deposit(ray);
        } else {
            std::vector<flight::Ray const *> sorted;
            sorted.reserve(current.census.size());
            for (auto const &ray : current.census) sorted.push_back(&ray);
            std::ranges::sort(sorted, {}, &flight::Ray::index);
            for (auto const *ray : sorted) deposit(*ray);
        }
    } catch (...) {
        failure = std::current_exception();
    }
    agree(signature, failure);

    mail::Source const source{local_, samples};
    mail::active.store(&source, std::memory_order_release);
    auto const peaks = d::maximum({rho, energy, -minimum, 0});
    bool const varying = peaks[0] != -peaks[2], lit = peaks[1] > 0.;
    Tags tags;
    bool changed = false;
    try {
        if ((varying || lit) && !remote_.empty()) {
            auto const nodes = hpx::find_all_localities();
            mail::pullFaces(remote_, batchLimit,
                [&](unsigned peer, auto ids) {
                    return hpx::async<mcfldMarkerFaceAction>(
                        nodes.at(peer), std::move(ids), varying, lit);
                },
                [&](auto indices, auto const &values) {
                    if (values.size() != indices.size() * (varying + lit))
                        throw std::logic_error("Truncated MCFLD marker reply");
                    ++result.faceBuffers;
                    result.faceSamples += indices.size();
                    result.faceBytes += indices.size_bytes() + values.size() * sizeof(double);
                    auto cursor = values.begin();
                    for (auto g : indices) {
                        auto &s = samples[global_.size() + g];
                        if (varying) s.density = *cursor++;
                        if (lit) s.radiation = *cursor++;
                    }
                });
        }
        result.local.resize(global_.size());
        tags.resize((global_.size() + 3) / 4);
        for (std::size_t i = 0; i < global_.size(); ++i) {
            double jump = 0.;
            for (int a = 0; a < 3; ++a) {
                for (int side : {-1, 1}) {
                    for (auto j : grid_.adjacent(i, a, side)) {
                        if (j < 0) continue;
                        if (varying) jump = std::max(jump,
                            std::abs(samples[i].density - samples[j].density) / peaks[0]);
                        if (lit) jump = std::max(jump,
                            std::abs(samples[i].radiation - samples[j].radiation) / peaks[1]);
                    }
                }
            }
            auto &mark = result.local[i];
            if (jump > config_.amrThreshold && grid_.level(i) < config_.amrLevels)
                mark = Mark::refine;
            else if (!initial && grid_.level(i) && jump < .25 * config_.amrThreshold)
                mark = Mark::eligible;
            changed |= mark != Mark::keep;
            tags[i / 4] |= static_cast<unsigned char>(mark) << (2 * (i % 4));
        }
    } catch (...) {
        failure = std::current_exception();
    }
    // No sender drops its source until every peer has drained its last
    // request, including when another peer failed validation.
    auto const marking = d::maximum({double(bool(failure)), double(changed), 0, 0});
    mail::active.store(nullptr, std::memory_order_release);
    if (marking[0]) {
        if (failure) std::rethrow_exception(failure);
        throw std::runtime_error("MCFLD peer rejected marker data");
    }
    if (!marking[1]) {
        result.mesh = mesh;
        return result;
    }
    std::vector<mail::Sample>().swap(samples);
    try {
        result.tagBuffers = tags.empty() ? 0 : d::sites() - 1;
        result.tagBytes = tags.size() * result.tagBuffers;
        result.mesh = rebuild(mesh, owners, config_, share(std::move(tags)));
    } catch (...) {
        failure = std::current_exception();
    }
    vote(failure, "MCFLD peer rejected adapted mesh");
    return result;
}

void PacketPatch::checkAccepted(LeafMesh const &mesh, std::span<unsigned const> owners,
    std::span<Medium const> material, Result const &current) const {
    if (!mesh.compatible(config_.nx, config_.boundary == Boundary::periodic, config_.amrLevels) ||
        owners.size() != mesh.leaves.size() || material.size() != global_.size())
        throw std::invalid_argument("Invalid MCFLD checkpoint shape");
    std::size_t signature = 0;
    for (std::size_t i = 0; i < owners.size(); ++i)
        addLeaf(signature, mesh.leaves[i], owners[i]);
    if (signature != signature_) throw std::invalid_argument("Stale MCFLD checkpoint layout");
    auto const &t = current.tally;
    packet_thermal::checkInjection(config_, current.injected);
    checkTally(t, global_.size());
    if (t.incoming.size() != global_.size() || t.incomingMoment.size() != global_.size() ||
        t.interfaceUnderflowTerminations || t.interfaceAnalogTailEncounters ||
        t.interfaceAnalogTailConversions)
        throw std::invalid_argument("Expected an IMC-only checkpoint");
    for (std::size_t i = 0; i < material.size(); ++i) {
        checkMedium(material[i], config_.lightSpeed);
        if (t.incoming[i] != Energy{} || t.incomingMoment[i] != Energy{})
            throw std::invalid_argument("Unexpected MCFLD diffusion transfer");
    }
    std::optional<std::uint32_t> last;
    for (auto const &r : current.census) {
        validate(r, grid_, local_.at(r.cell), Time{});
        if ((last && *last >= r.index) || r.events > 1000000)
            throw std::invalid_argument("Invalid accepted MCFLD history");
        last = r.index;
    }
}

} // namespace mcfld
