// Synchronized gray lifecycle. Use the same finest-leaf step and terminal
// clipping as fld_amr_run, retaining the composite solver between batches.
#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <memory>
#include <stdexcept>
#include <utility>

#include <hpx/collectives/all_reduce.hpp>
#include <hpx/collectives/create_communicator.hpp>
#include <hpx/modules/runtime_local.hpp>
#include <hpx/serialization/array.hpp>

#include "amr_ratio.hpp"
#include "constants.hpp"
#include "fld_owners.hpp"
#include "options.hpp"

namespace fld {
namespace lifecycle {

namespace c = hpx::collectives;
namespace d = amr::distributed;
using Token = d::MeshToken;

// One fixed-width agreement reduction at entry, never per cell or solve.
// Preserve the full step counters. A zero key denotes an invalid request.
using Request = std::array<std::uint64_t, 26>;

struct Agree {
    Request operator()(Request const &a, Request const &b) const {
        return a == b ? a : Request{};
    }

    void serialize(auto &, unsigned) {}
};

bool agree(Request request) {
    if (d::sites() == 1) return request[0] != 0;
    struct Sequence {
        c::communicator comm = c::create_communicator("/octoII/fld/lifecycle/",
            c::num_sites_arg{d::sites()}, c::this_site_arg{d::rank()});
        std::size_t generation = 0;
    };
    static Sequence *active = nullptr;
    if (!active) {
        auto seq = std::make_unique<Sequence>();
        auto *ptr = seq.get();
        hpx::register_pre_shutdown_function([owner = std::move(seq)]() mutable {
            active = nullptr;
            owner.reset();
        });
        active = ptr;
    }
    return c::all_reduce(active->comm, std::move(request), Agree{},
        c::this_site_arg{d::rank()}, c::generation_arg{++active->generation}).get()[0] != 0;
}

Request describe(Token key, GrayGoal goal) {
    auto const &a = getOptions().amr;
    auto const &slot = grayOwners();
    if (!key || slot.key() != key || !std::isfinite(goal.finalTime) ||
        a.subcycle || a.regridInterval < 0 || a.batchCycles < 0 ||
        a.levels < 0 || a.levels > 14 || a.blockSize < 2 || a.blockSize % 2 ||
        !(a.threshold > 0 && std::isfinite(a.threshold)) ||
        (a.layout != "octree" && a.layout != "patch")) return {};
    auto const &state = slot.get(key);
    auto const [width, length, m, opts] = state.setup();
    if (state.time() > goal.finalTime || state.steps() > goal.stopStep ||
        opts.boundary != Boundary::periodic || opts.cuda ||
        width < 4 || !std::has_single_bit(unsigned(width)) || width % a.blockSize ||
        !amr::fitsHierarchy<3>(width, a.levels)) return {};

    auto const bits = [](double x) { return std::bit_cast<std::uint64_t>(x); };
    auto const pair = [](int a, int b) { return (std::uint64_t(a) << 32) | unsigned(b); };
    auto const constants = getCodeConstants();
    return {key, state.steps(), bits(state.time()), unsigned(state.untilRegrid()),
        goal.stopStep, bits(goal.finalTime), goal.deferRegrid,
        pair(a.levels, a.ratio), pair(a.blockSize, width), pair(a.regridInterval, a.batchCycles),
        pair(a.layout == "octree", 2 * a.distributed + a.regridByFineStep), bits(a.threshold), bits(length),
        bits(m.absorption), bits(m.scattering), bits(m.density), bits(m.molecularWeight),
        bits(m.gamma), bits(m.lightRatio), bits(opts.tolerance), unsigned(opts.maxCycles),
        bits(opts.maxDiffusionLength), bits(constants.c), bits(constants.aR), bits(constants.kB), bits(constants.amu)};
}

}    // namespace lifecycle

amr::distributed::MeshToken nextGrayToken() {
    namespace d = amr::distributed;
    using Token = d::MeshToken;
    Token next = 0;
    if (!d::rank()) {
        try {
            next = d::nextMeshToken();
        } catch (std::overflow_error const &) {
            // Every participant must leave before the first regrid collective.
        }
    }
    auto const id = d::maximum({double(next), 0., 0., 0.})[0];
    if (!id) throw std::overflow_error("Gray FLD token exhausted");
    return Token(id);
}

namespace lifecycle {

double step(GrayOwner const &owner) {
    int level = 0;
    for (auto const &patch : owner.layout()) level = std::max(level, patch.level);
    auto const s = owner.setup();
    double const dx = s.length / (s.width * amr::refinementPower(level));
    return double(.5L * dx * s.medium.lightRatio / getCodeConstants().c);
}

void accumulate(GrayBatch &total, GrayBatch const &batch) {
    total.updates += batch.updates;
    total.materialSolves += batch.materialSolves;
    total.haloBytes += batch.haloBytes;
    total.haloPackets += batch.haloPackets;
    total.diffusion.cycles += batch.diffusion.cycles;
    total.diffusion.relativeResidual = std::max(
        total.diffusion.relativeResidual, batch.diffusion.relativeResidual);
}

void accumulate(GrayAdapt &total, GrayAdapt const &batch) {
    auto const add = [](GrayPulls &sum, GrayPulls const &part) {
        sum.bytes += part.bytes;
        sum.packets += part.packets;
        sum.donors += part.donors;
    };
    add(total.faces, batch.faces);
    add(total.migration, batch.migration);
    total.tileBytes += batch.tileBytes;
    total.tileDeliveries += batch.tileDeliveries;
    total.peakRows = std::max(total.peakRows, batch.peakRows);
    total.changed |= batch.changed;
}

}    // namespace lifecycle

GrayProgress evolveGray(amr::distributed::MeshToken key, GrayGoal goal, GrayReview const &review) {
    if (!lifecycle::agree(lifecycle::describe(key, goal)))
        throw std::invalid_argument("Invalid or inconsistent gray FLD lifecycle");
    GrayProgress result{};
    auto &slot = grayOwners();
    double maxDt = 0;
    auto const cap = getOptions().amr.batchCycles;
    for (;;) {
        auto &owner = slot.get(key);
        auto const remaining = owner.untilRegrid();
        bool const stop = owner.time() == goal.finalTime || owner.steps() == goal.stopStep;
        if (!remaining && !(stop && goal.deferRegrid)) {
            auto const next = nextGrayToken();
            auto const transfer = adaptGray(key, next, true, review);
            lifecycle::accumulate(result.transfers, transfer);
            ++result.regrids;
            if (transfer.changed) {
                key = next;
                maxDt = 0;
                ++result.changes;
            }
            continue;
        }
        if (stop) {
            result.key = key;
            result.steps = owner.steps();
            result.time = owner.time();
            result.remaining = remaining;
            return result;
        }

        if (!maxDt) maxDt = lifecycle::step(owner);
        auto const limit = std::min<std::size_t>(cap ? std::min(cap, remaining) : remaining,
            std::min(goal.stopStep, std::numeric_limits<std::size_t>::max() - 1) - owner.steps());
        if (!limit || !(maxDt > 0)) throw std::overflow_error("Gray FLD step exhausted");
        auto const batch = owner.interval(maxDt, int(limit), goal.finalTime, result.lastDt);
        lifecycle::accumulate(result.work, batch);
        ++result.batches;
        result.clipped = result.lastDt < maxDt;
    }
}

}    // namespace fld
