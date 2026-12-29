// Synchronized multigroup FLD redistribution. The committed mesh serves all
// reads until the last destination has built and accepted its candidate.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <exception>
#include <limits>
#include <memory>
#include <optional>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include <hpx/collectives/all_gather.hpp>
#include <hpx/collectives/create_communicator.hpp>
#include <hpx/hpx.hpp>
#include <hpx/serialization/array.hpp>
#include <hpx/serialization/vector.hpp>

#include "amr_exchange.hpp"
#include "amr_partition.hpp"
#include "amr_workers.hpp"
#include "fld_group_owner.hpp"
#include "fld_owner_geometry.hpp"
#include "options.hpp"

namespace fld {
namespace dist = amr::distributed;

dist::OwnerSlot<GroupOwner> &groupOwners() {
    static dist::OwnerSlot<GroupOwner> slot;
    return slot;
}

namespace group_migration {
using Index = std::uint32_t;    // Same per-owner bound as Composite.
using Run = std::array<Index, 2>;
using Token = dist::MeshToken;
using Point = amr::PointD<3>;
using Tile = std::array<std::uint16_t, 4>;
using Packet = std::vector<double>;
// A wide spectrum reduces the number of rows per request. A single
// cell remains indivisible. Compact run offsets index rows, not scalars.
std::size_t capacity(std::size_t stride) {
    return std::clamp<std::size_t>(16384 / stride, 1, 4096);
}

Packet pull(Token key, bool heat, std::vector<Run> const &runs) {
    auto const &state = groupOwners().get(key);
    auto const values = state.values();
    auto const stride = state.fields(), limit = capacity(stride);
    std::size_t size = 0;
    for (auto const &[first, count] : runs) {
        if (!count || count > limit - size || std::size_t(first) + count > state.cells())
            throw std::out_of_range("Invalid multigroup FLD donor run");
        size += count;
    }
    Packet data;
    data.reserve(size * (stride - !heat));
    for (auto const &[first, count] : runs) {
        auto const rows = values.subspan(stride * first, stride * count);
        if (heat) data.insert(data.end(), rows.begin(), rows.end());
        else for (std::size_t i = 0; i < rows.size(); i += stride)
            data.insert(data.end(), rows.data() + i, rows.data() + i + stride - 1);
    }
    return data;
}

}    // namespace group_migration
}    // namespace fld

HPX_PLAIN_ACTION(fld::group_migration::pull, pullGroupFld_action);

namespace fld::group_migration {

// One bounded list of donor references. Sort only the remote references,
// never the contributions to a coarse cell. Repeated injection donors and
// repeated coarse faces need one sample per destination batch.
using Row = detail::DonorRow;

struct Reader {
    Token key;
    GroupOwner const &state;
    GroupAdapt &stats;
    std::size_t const stride = state.fields(), limit = capacity(stride);
    std::size_t const me = dist::rank();
    std::vector<std::size_t> const owners;
    std::vector<Index> offsets;
    std::vector<Row> pending;

    Reader(Token key, GroupOwner const &state, GroupAdapt &stats)
      : key(key), state(state), stats(stats),
        owners(dist::partition<3>(state.layout(), getOptions().amr.levels, dist::sites(), false)) {
        std::vector<Index> offset(dist::sites());
        offsets.reserve(owners.size());
        for (std::size_t p = 0; p < owners.size(); ++p) {
            auto &cell = offset[owners[p]];
            offsets.push_back(cell);
            cell += state.layout()[p].box.volume();
        }
    }

    Index index(amr::Cell c) const { return offsets[c.patch] + c.index; }

    template <bool Heat>
    void flush(auto const &consume) {
        if (pending.empty()) return;
        auto &info = Heat ? stats.migration : stats.faces;
        stats.peakRows = std::max(stats.peakRows, pending.size());
        std::vector<Row *> requests;
        for (auto &row : pending)
            if (row.peer != me) requests.push_back(&row);
        auto const order = [](Row const *r) { return std::pair(r->peer, r->source); };
        std::ranges::sort(requests, {}, order);
        std::size_t const fields = stride - !Heat;
        Packet remote;
        remote.reserve(fields * requests.size());
        std::size_t unique = 0;
        for (std::size_t i = 0; i < requests.size();) {
            auto const peer = requests[i]->peer;
            std::vector<Run> runs;
            std::size_t n = 0;
            do {
                auto const first = requests[i]->source;
                if (runs.empty() || runs.back()[0] + runs.back()[1] != first)
                    runs.push_back({first, 0});
                ++runs.back()[1];
                auto const offset = unique++;
                ++n;
                do {
                    requests[i++]->source = static_cast<Index>(offset);
                } while (i < requests.size() && requests[i]->peer == peer && requests[i]->source == first);
            } while (i < requests.size() && requests[i]->peer == peer);
            info.bytes += runs.size() * sizeof(Run) + n * fields * sizeof(double);
            info.donors += n;
            info.packets += 2;
            auto reply = hpx::async<pullGroupFld_action>(
                dist::workerTargets().at(peer), key, Heat, std::move(runs)).get();
            if (reply.size() != n * fields)
                throw std::runtime_error("Truncated multigroup FLD donor batch");
            stats.peakCapacity = std::max(stats.peakCapacity, remote.capacity() + reply.capacity());
            remote.insert(remote.end(), reply.begin(), reply.end());
        }
        stats.peakDoubles = std::max(stats.peakDoubles, remote.size());
        auto const local = state.values();
        for (auto const &row : pending)
            consume(row, row.peer == me ? local.data() + stride * row.source :
                remote.data() + fields * row.source);
        pending.clear();
    }

    template <bool Heat>
    void append(amr::Cell donor, Index dst, std::uint8_t depth, bool last, auto const &consume) {
        Row const row{Index(owners[donor.patch]), index(donor), dst, last, depth};
        if (row.peer == me && pending.empty()) {
            consume(row, state.values().data() + stride * row.source);
            return;
        }
        pending.push_back(row);
        if (pending.size() == limit) flush<Heat>(consume);
    }
};

// Match fld::adapt's jump and half-threshold hysteresis. A tag is
// transmitted once per occupied block, not once per marked cell.
std::vector<Tile> tag(Reader &read, amr::ExchangePlanD<3> const &plan) {
    auto const &config = getOptions().amr;
    auto const &mesh = read.state.layout();
    auto const values = read.state.values();
    std::vector<unsigned char> marks(read.state.cells());
    // Each radiation band marks independently, even when their sum is
    // constant. The shared material field never triggers refinement.
    auto const mark = [&](Index i, double const *neighbor, unsigned char *other) {
        if (marks[i] == 2 && (!other || *other == 2)) return;
        auto const *cell = values.data() + read.stride * i;
        unsigned char flag = 0;
        for (std::size_t g = 0; g + 1 < read.stride; ++g) {
            double const x = cell[g], y = neighbor[g];
            if (x == y) continue;
            double const jump = std::abs(x - y) / std::max(x, y);
            if (jump >= config.threshold) {
                flag = 2;
                break;
            }
            if (jump >= .5 * config.threshold) flag = 1;
        }
        marks[i] = std::max(marks[i], flag);
        if (other) *other = std::max(*other, flag);
    };
    auto const both = [&](Index i, Index j) { mark(i, values.data() + read.stride * j, &marks[j]); };
    for (std::size_t p = 0; p < mesh.size(); ++p) {
        if (read.owners[p] != read.me) continue;
        auto const &box = mesh[p].box;
        for (int axis = 0; axis < 3; ++axis)
            forEach(box.shrink(axis, {0, 1}), [&](Point x) {
                Index const i = read.offsets[p] + box.flatten(x);
                both(i, i + box.strides()[axis]);
            });
    }
    auto const consume = [&](Row const &r, double const *v) { mark(r.destination, v, nullptr); };
    for (auto const &face : plan.interfaces) {
        auto const a = face.left, b = face.right;
        bool const left = read.owners[a.patch] == read.me, right = read.owners[b.patch] == read.me;
        if (left && right) both(read.index(a), read.index(b));
        else if (left != right)
            read.append<false>(left ? b : a, read.index(left ? a : b), 0, true, consume);
    }
    read.flush<false>(consume);

    std::vector<Tile> local;
    auto const add = [&](int level, Point x) {
        Tile tile{std::uint16_t(level)};
        for (int d = 0; d < 3; ++d)
            tile[d + 1] = std::uint16_t(x[d] / config.blockSize);
        if (local.empty() || local.back() != tile) local.push_back(tile);
    };
    for (std::size_t p = 0; p < mesh.size(); ++p) {
        if (read.owners[p] != read.me) continue;
        auto const &[level, box] = mesh[p];
        forEach(box, [&](Point x) {
            auto const flag = marks[read.offsets[p] + box.flatten(x)];
            if (flag && level > 0) add(level - 1, amr::parent(x));
            if (flag == 2 && level < config.levels) add(level, x);
        });
    }
    std::ranges::sort(local);
    local.erase(std::unique(local.begin(), local.end()), local.end());
    return local;
}

Layout taggedLayout(int width, std::string const &name, std::vector<std::vector<Point>> tags,
    std::vector<Tile> local, GroupAdapt &stats) {
    auto const &a = getOptions().amr;
    auto const unpack = [&](std::vector<Tile> const &tiles) {
        for (auto const &[level, i, j, k] : tiles)
            tags.at(level).push_back({i * a.blockSize, j * a.blockSize, k * a.blockSize});
    };
    if (dist::sites() == 1) unpack(local);
    else {
        namespace c = hpx::collectives;
        stats.tileDeliveries = local.empty() ? 0 : dist::sites() - 1;
        stats.tileBytes = sizeof(Tile) * local.size() * stats.tileDeliveries;
        auto const comm = c::create_communicator(name.c_str(),
            c::num_sites_arg{dist::sites()}, c::this_site_arg{dist::rank()});
        for (auto const &tiles : c::all_gather(comm, std::move(local),
                 c::this_site_arg{dist::rank()}, c::generation_arg{1}).get())
            unpack(tiles);
    }
    auto const mode = a.layout == "octree" ? amr::LayoutMode::octree : amr::LayoutMode::patch;
    // Composite still validates one-level balance across opposite ends,
    // even at reflecting walls. Keep its conservative geometric padding.
    // No radiation or marking data crosses a physical wall.
    auto layout = amr::makeLayout<3>(width, std::move(tags), mode, a.blockSize);
    // Reproduce the serial driver's slab split for a uniform patch mesh.
    if (a.distributed && layout.size() == 1) {
        int const level = layout.front().level;
        int const n = width * amr::refinementPower(level);
        int const count = int(std::min<std::size_t>(n, dist::sites()));
        layout.clear();
        for (int i = 0; i < count; ++i) {
            Point const lo{i * n / count, 0, 0}, hi{(i + 1) * n / count, n, n};
            layout.push_back({level, amr::Region<3>(lo, hi)});
        }
    }
    return layout;
}

Packet transfer(Reader &read, amr::ExchangePlanD<3> const &plan, Layout const &layout) {
    auto const owners = dist::partition<3>(layout, getOptions().amr.levels, dist::sites(), false);
    std::size_t count = 0;
    for (std::size_t p = 0; p < owners.size(); ++p) {
        amr::layout_detail::checkPatchSize(layout[p].box);
        if (owners[p] == read.me) count += layout[p].box.volume();
    }
    if (count >= std::numeric_limits<Index>::max() || count > Packet{}.max_size() / read.stride)
        throw std::length_error("Too many new multigroup FLD rows");
    Packet result(read.stride * count);
    auto const &old = read.state.layout();
    std::vector<long double> sum(read.stride);
    int const children = amr::refinementPower(3);
    auto const weights = detail::restrictionWeights(children, getOptions().amr.levels);
    auto const consume = [&](Row const &row, double const *u) {
        auto *dst = result.data() + read.stride * row.destination;
        if (!row.depth) {
            std::copy_n(u, read.stride, dst);
            return;
        }
        // fld::adapt adds each descendant in childPoint order with
        // cumulative volume weight. A flush need not end a subtree.
        for (std::size_t f = 0; f < read.stride; ++f) sum[f] += weights[row.depth] * u[f];
        if (row.last) {
            for (std::size_t f = 0; f < read.stride; ++f) dst[f] = double(sum[f]);
            std::ranges::fill(sum, 0.L);
        }
    };
    auto const visit = [&](auto const &self, Index dst, int level, Point x,
                           std::uint8_t depth, bool last) -> void {
        auto const cell = plan.locate(old, level, x);
        if (old[cell.patch].level <= level) {
            read.append<true>(cell, dst, depth, last, consume);
            return;
        }
        for (int i = 0; i < children; ++i)
            self(self, dst, level + 1, amr::childPoint(x, i), depth + 1, last && i + 1 == children);
    };
    Index start = 0;
    for (std::size_t p = 0; p < owners.size(); ++p) {
        if (owners[p] != read.me) continue;
        auto const &[level, box] = layout[p];
        forEach(box, [&](Point x) {
            visit(visit, start + box.flatten(x), level, x, 0, true);
        });
        start += box.volume();
    }
    read.flush<true>(consume);
    return result;
}

}    // namespace fld::group_migration

namespace fld {

GroupAdapt adaptGroups(GroupToken key, GroupToken next, GroupReview const &review,
    GroupTagReview const &ready, GroupInitial const &initial) {
    using namespace group_migration;
    auto &slot = groupOwners();
    // Never enter a remote read until every owner has the same active
    // token, an unused retry token and the same sampling phase.
    std::optional<dist::OwnerSlot<GroupOwner>::Change> change;
    try {
        auto const &owner = slot.get(key);
        if (initial ? !owner.steps() && owner.currentGrid() && getOptions().amr.levels : owner.due())
            change.emplace(slot.prepare(key, next));
    } catch (std::logic_error const &) {
        // An absent or stale key on even one site vetoes the operation.
    }
    // Mesh tokens are 32-bit, so a half unit is exact in this vote.
    double const source = change ? double(key) + (initial ? .5 : 0.) : 0.;
    auto const ids = dist::maximum({source, -source, double(next), -double(next)});
    if (!ids[0] || ids[0] != -ids[1] || ids[2] <= ids[0] || ids[2] != -ids[3])
        throw std::invalid_argument("Invalid multigroup FLD regrid phase or mesh tokens");

    auto &state = slot.get(key);
    int const width = state.width();
    GroupAdapt stats;
    std::optional<amr::ExchangePlanD<3>> plan;
    std::optional<Reader> reader;
    std::vector<Tile> tiles;
    std::vector<std::vector<Point>> tags;
    std::string name;
    std::exception_ptr failure;
    try {
        auto const &mesh = state.layout();
        // The reflected exterior has the same energy as its interior
        // cell. There is no jump to mark and no donor to request.
        amr::Topology<3> topology;
        topology.physical.fill(state.setup().options.boundary == Boundary::reflecting);
        plan.emplace(mesh, width, amr::validateLayout(mesh, width, getOptions().amr.levels, topology), false);
        reader.emplace(key, state, stats);
        tiles = tag(*reader, *plan);
        std::vector<amr::Interface>().swap(plan->interfaces);
        // Complete all fallible application setup before the tag vote.
        // HPX communicator/transport failures are outside this protocol.
        tags.resize(getOptions().amr.levels);
        if (dist::sites() > 1) name = "/octoII/fld/group_tiles/" + std::to_string(next) + "/";
        if (ready && !ready(tiles.size())) throw std::runtime_error("FLD tag staging rejected");
    } catch (...) {
        failure = std::current_exception();
    }
    if (dist::maximum({failure ? 1. : 0., 0., 0., 0.})[0]) {
        if (failure) std::rethrow_exception(failure);
        throw std::runtime_error("Multigroup FLD tagging rejected by a peer");
    }

    Layout layout;
    try {
        layout = taggedLayout(width, name, std::move(tags), std::move(tiles), stats);
        stats.changed = !std::ranges::equal(layout, state.layout(), [](auto const &x, auto const &y) {
            return x.level == y.level && x.box == y.box;
        });
    } catch (...) {
        failure = std::current_exception();
    }
    auto const shape = dist::maximum({failure ? 1. : 0., double(stats.changed), -double(stats.changed), 0.});
    if (shape[0] || shape[1] != -shape[2]) {
        if (failure) std::rethrow_exception(failure);
        throw std::runtime_error("Multigroup FLD layout rejected by a peer");
    }
    if (!stats.changed) {
        state.finishRegrid();
        return stats;
    }

    bool accept = true;
    try {
        Packet values;
        if (!initial) values = transfer(*reader, *plan, layout);
        reader.reset();
        plan.reset();
        change->candidate = state.remap(std::move(layout), std::move(values), initial);
        if (review) accept = review(*change->candidate, stats);
    } catch (...) {
        failure = std::current_exception();
    }
    if (!dist::commitOwners(accept && !failure, *change)) {
        if (failure) std::rethrow_exception(failure);
        throw std::runtime_error("Multigroup FLD regrid rejected");
    }
    return stats;
}

}    // namespace fld
