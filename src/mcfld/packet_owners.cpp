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

} // namespace mcfld::mail

HPX_PLAIN_ACTION(mcfld::mail::deliver, mcfldDeliverPacketsAction);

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
            if (!(m.absorption >= Extinction{} && isfinite(m.absorption) &&
                    m.scattering >= Extinction{} && isfinite(m.scattering) &&
                    m.fleck >= 0. && m.fleck <= 1.))
                throw std::invalid_argument("Invalid MCFLD frozen opacity");
            grid_.kappaAbsorption[i] = m.absorption / grid_.gas[i].density;
            grid_.kappaScattering[i] = m.scattering / grid_.gas[i].density;
            fleck[i] = m.fleck;
            radiation_frame::lorentzFactor(m.frame, config_.lightSpeed);
            frame[i] = m.frame;
        }
        work.assign(input.begin(), input.end());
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
    } catch (...) {
        failure = std::current_exception();
    }
    if (d::maximum({double(bool(failure)), 0, 0, 0})[0]) {
        if (failure) std::rethrow_exception(failure);
        throw std::runtime_error("MCFLD census rejected by another owner");
    }
    return std::move(*result);
}

} // namespace mcfld
