#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <exception>
#include <map>
#include <memory>
#include <mutex>
#include <optional>
#include <stdexcept>
#include <utility>
#include <vector>

#include <boost/functional/hash.hpp>
#include <hpx/hpx.hpp>
#include <hpx/serialization/array.hpp>
#include <hpx/serialization/vector.hpp>

#include "amr_collectives.hpp"
#include "mcfld/radiation_frame.hpp"
#include "packet_owners.hpp"

namespace mcfld::mail {

using Rays = std::vector<flight::Ray>;

// The AMR driver enters one collective flight at a time. A sender can
// already be in the next round while a slower peer drains this one, but
// cannot lap it twice. Only a nonempty peer batch creates an action.
struct Inbox {
    std::mutex lock;
    Rays data;

    Rays take() {
        std::lock_guard guard(lock);
        return std::exchange(data, {});
    }
};

static std::array<Inbox, 2> slots;

void deliver(bool parity, Rays rays) {
    auto &box = slots[parity];
    std::lock_guard guard(box.lock);
    if (box.data.empty()) {
        box.data.swap(rays);
    } else {
        box.data.insert(box.data.end(), rays.begin(), rays.end());
    }
}

// One field record per source leaf and destination owner, even when
// several newly refined children share that owner. Lengths, velocities,
// deposited energy and momentum use the same CGS convention as flight::Ray.
struct Field {
    std::array<std::uint16_t, 4> key; // x, y, z, level (at most 128 << 6)
    double absorption, scattering, fleck, energy;
    Vec3 frame, momentum;

    void serialize(auto &ar, unsigned) {
        ar & key & absorption & scattering & fleck & energy & frame & momentum;
    }

    Leaf source() const { return {{key[0], key[1], key[2]}, key[3]}; }
};

struct Migration {
    std::vector<Field> fields;
    Rays rays;

    void serialize(auto &ar, unsigned) { ar & fields & rays; }
};

// One collective regrid between flights. Keep batches separate so that
// arrivals never copy or reallocate earlier packets under the lock.
static std::mutex migrationLock;
static std::vector<Migration> pending;

void receive(Migration batch) {
    std::lock_guard guard(migrationLock);
    pending.push_back(std::move(batch));
}

static std::vector<Migration> take() {
    std::lock_guard guard(migrationLock);
    return std::exchange(pending, {});
}

} // namespace mcfld::mail

HPX_PLAIN_ACTION(mcfld::mail::deliver, mcfldDeliverPacketsAction);
HPX_PLAIN_ACTION(mcfld::mail::receive, mcfldMigrateCensusAction);

namespace mcfld {
namespace d = amr::distributed;

std::shared_ptr<LeafMesh const> PacketPatch::topology(
    LeafMesh const &mesh, std::span<unsigned const> owners) {
    validateConfig(config_);
    if (!config_.amrLevels || config_.mode != RadiationMode::imc || config_.cuda ||
        usesMaterialOpacity(config_) || config_.distribution ||
        !mesh.compatible(config_.nx, config_.boundary == Boundary::periodic, config_.amrLevels) ||
        mesh.leaves.size() != owners.size() || owners.size() > config_.maxCells) {
        throw std::invalid_argument("Expected a prescribed-opacity MCFLD IMC octree");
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
    for (auto &gas : grid_.gas) gas.density = make<Density>(1.);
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
    if (!(m.absorption >= Extinction{} && isfinite(m.absorption) &&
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
    return trace(material, current.census, dt, &current.tally);
}

PacketPatch::Result PacketPatch::trace(std::span<Medium const> material,
    std::span<flight::Ray const> input, Time dt, PacketTally const *carry) {
    std::vector<double> fleck;
    std::vector<VelocityVector> frame;
    std::vector<hpx::id_type> nodes;
    mail::Rays work;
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
            fleck[i] = m.fleck;
            frame[i] = m.frame;
        }
        work.assign(input.begin(), input.end());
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
        std::vector<hpx::future<void>> sends;
        try {
            if (!initial) {
                work = mail::slots[!parity].take();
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

            std::map<unsigned, mail::Rays> outgoing;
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
                    outgoing[route.owner].push_back(flight::pack(p, tickets[i], route.cell));
                    ++result->sent;
                    if (p.remaining == Time{}) ++result->terminal;
                }
            }
            sends.reserve(outgoing.size());
            for (auto &[peer, batch] : outgoing) {
                sends.push_back(hpx::async<mcfldDeliverPacketsAction>(
                    nodes.at(peer), parity, std::move(batch)));
                ++result->batches;
            }
        } catch (...) {
            failure = std::current_exception();
        }
        // Drain every launched action before voting, including on a failed
        // owner. No receiver waits for a message that may never be sent.
        for (auto &sent : sends) {
            try {
                sent.get();
            } catch (...) {
                if (!failure) failure = std::current_exception();
            }
        }
        auto const vote = d::maximum({double(bool(failure)), double(!sends.empty()), 0, 0});
        if (vote[0]) {
            mail::slots[parity].take();
            if (failure) std::rethrow_exception(failure);
            throw std::runtime_error("MCFLD flight rejected by another owner");
        }
        if (!vote[1]) break;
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
    PacketTally const &tally, std::size_t i) {
    mail::Field f{};
    f.key[3] = std::uint16_t(leaf.level);
    f.absorption = m.absorption.value();
    f.scattering = m.scattering.value();
    f.fleck = m.fleck;
    f.energy = tally.materialEnergy[i].value();
    for (int d = 0; d < 3; ++d) {
        f.key[d] = std::uint16_t(leaf.index[d]);
        f.frame[d] = m.frame[d].value();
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

    explicit Assembly(PacketPatch::Transfer &transfer)
      : next(transfer), coverage(transfer.material.size()) {}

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
        m.absorption = make<Extinction>(f.absorption);
        m.scattering = make<Extinction>(f.scattering);
        m.fleck = f.fleck;
        double const fraction = change ? .125 : 1.;
        t.materialEnergy[i] = make<Energy>(fraction * f.energy);
        for (int d = 0; d < 3; ++d) {
            m.frame[d] = make<Velocity>(f.frame[d]);
            t.materialMomentum[i][d] = make<Momentum>(fraction * f.momentum[d]);
        }
    }

    void finish(Velocity speed) {
        for (auto mask : coverage)
            if (mask != 255) throw std::invalid_argument("Uncovered MCFLD destination");
        auto &t = next.state.tally;
        for (auto const &[i, family] : families) {
            auto &m = next.material[i];
            // Equal volumes and unit density. Restrict the two IMC rates
            // (sigma_a and f sigma_a), and sum extensive deposits intact.
            double effective = 0., meanFleck = 0.;
            for (auto const &f : family) {
                double const weight = .125 * f.absorption;
                m.absorption += make<Extinction>(weight);
                m.scattering += make<Extinction>(.125 * f.scattering);
                effective = std::fma(weight, f.fleck, effective);
                meanFleck += .125 * f.fleck;
                t.materialEnergy[i] += make<Energy>(f.energy);
                for (int d = 0; d < 3; ++d) {
                    m.frame[d] += make<Velocity>(.125 * f.frame[d]);
                    t.materialMomentum[i][d] += make<Momentum>(f.momentum[d]);
                }
            }
            m.fleck = m.absorption > Extinction{} ? effective / m.absorption.value() : meanFleck;
            checkMedium(m, speed);
        }
        checkTally(t, coverage.size());
    }
};

} // namespace

PacketPatch::Transfer PacketPatch::regrid(LeafMesh const &mesh, std::span<unsigned const> owners,
    std::span<Medium const> material, Result const &current) const {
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
        assembly.emplace(*next);
        next->state.tally.escaped = current.tally.escaped;
        next->state.tally.crossings = current.tally.crossings;
        // Check for stale replicated directories before accepting any mail.
        for (std::size_t i = 0; i < owners.size(); ++i) {
            auto const &leaf = mesh.leaves[i];
            for (int j : leaf.index) boost::hash_combine(signature, j);
            boost::hash_combine(signature, leaf.level);
            boost::hash_combine(signature, owners[i]);
        }
    } catch (...) {
        failure = std::current_exception();
    }
    // All ranks must make the same decision. Reduce both extrema of
    // each half of the signature without rounding through a double.
    double const lo = failure ? -1. : double(std::uint32_t(signature));
    double const hi = double(std::uint64_t(signature) >> 32);
    auto const setup = d::maximum({lo, -lo, hi, -hi});
    if (setup[1] > 0 || setup[0] != -setup[1] || setup[2] != -setup[3]) {
        if (failure) std::rethrow_exception(failure);
        throw std::runtime_error("Invalid or inconsistent MCFLD regrid");
    }

    auto const &local = next->patch->local_;
    std::vector<hpx::future<void>> sends;
    try {
        std::map<unsigned, mail::Migration> outgoing;
        for (std::size_t i = 0; i < global_.size(); ++i) {
            auto const &old = grid_.mesh->leaves[i];
            checkMedium(material[i], config_.lightSpeed);
            auto const f = field(old, material[i], current.tally, i);
            std::array<unsigned, 8> peers;
            auto end = peers.begin();
            overlaps(mesh, old, [&](std::size_t target, int change) {
                unsigned const peer = owners[target];
                if (peer == rank) {
                    assembly->accept(local.at(target), change, f);
                } else if (std::find(peers.begin(), end, peer) == end) {
                    *end++ = peer;
                    outgoing[peer].fields.push_back(f);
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
                outgoing[peer].rays.push_back(ray);
                ++next->raysSent;
            }
        }
        if (!outgoing.empty()) {
            auto const nodes = hpx::find_all_localities();
            sends.reserve(outgoing.size());
            for (auto &[peer, batch] : outgoing) {
                sends.push_back(hpx::async<mcfldMigrateCensusAction>(nodes.at(peer), std::move(batch)));
                ++next->batches;
            }
        }
    } catch (...) {
        failure = std::current_exception();
    }
    for (auto &sent : sends) {
        try {
            sent.get();
        } catch (...) {
            if (!failure) failure = std::current_exception();
        }
    }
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

} // namespace mcfld
