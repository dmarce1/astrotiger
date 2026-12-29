// Synchronized gray FLD redistribution. The committed mesh serves all
// reads until the last destination has built and accepted its candidate.
#include <algorithm>
#include <array>
#include <bit>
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
#include "fld_owner_geometry.hpp"
#include "fld_owners.hpp"
#include "options.hpp"

namespace fld {
namespace dist = amr::distributed;

dist::OwnerSlot<GrayOwner> &grayOwners() {
    static dist::OwnerSlot<GrayOwner> slot;
    return slot;
}

namespace migration {
using Index = std::uint32_t;    // Same per-owner bound as Composite.
using Run = std::array<Index, 2>;
using Token = dist::MeshToken;
using Point = amr::PointD<3>;
using Tile = std::array<std::uint16_t, 4>;
using Packet = std::vector<double>;
constexpr std::size_t limit = 4096;

Packet pull(Token key, bool heat, std::vector<Run> const &runs) {
    auto const values = grayOwners().get(key).values();
    std::size_t size = 0;
    for (auto const &[first, count] : runs) {
        if (!count || count > limit - size || std::size_t(first) + count > values.size() / 2)
            throw std::out_of_range("Invalid FLD donor run");
        size += count;
    }
    Packet data;
    data.reserve(size * (1 + heat));
    for (auto const &[first, count] : runs) {
        auto const rows = values.subspan(2uL * first, 2uL * count);
        if (heat) data.insert(data.end(), rows.begin(), rows.end());
        else for (std::size_t i = 0; i < rows.size(); i += 2) data.push_back(rows[i]);
    }
    return data;
}

}    // namespace migration
}    // namespace fld

HPX_PLAIN_ACTION(fld::migration::pull, pullGrayFld_action);

namespace fld::migration {

// One bounded list of donor references. Sort only the remote references,
// never the contributions to a coarse cell. Repeated injection donors and
// repeated coarse faces need one sample per destination batch.
using Row = detail::DonorRow;

struct Reader {
    Token key;
    GrayOwner const &state;
    GrayAdapt &stats;
    std::size_t const me = dist::rank();
    std::vector<std::size_t> const owners;
    std::vector<Index> offsets;
    std::vector<Row> pending;

    Reader(Token key, GrayOwner const &state, GrayAdapt &stats)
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
        constexpr std::size_t fields = 1 + Heat;
        Packet remote;
        remote.reserve(fields * requests.size());
        for (std::size_t i = 0; i < requests.size();) {
            auto const peer = requests[i]->peer;
            std::vector<Run> runs;
            std::size_t n = 0;
            do {
                auto const first = requests[i]->source;
                if (runs.empty() || runs.back()[0] + runs.back()[1] != first)
                    runs.push_back({first, 0});
                ++runs.back()[1];
                auto const offset = remote.size() + fields * n++;
                do {
                    requests[i++]->source = static_cast<Index>(offset);
                } while (i < requests.size() && requests[i]->peer == peer && requests[i]->source == first);
            } while (i < requests.size() && requests[i]->peer == peer);
            info.bytes += runs.size() * sizeof(Run) + n * fields * sizeof(double);
            info.donors += n;
            info.packets += 2;
            auto reply = hpx::async<pullGrayFld_action>(
                dist::workerTargets().at(peer), key, Heat, std::move(runs)).get();
            if (reply.size() != n * fields)
                throw std::runtime_error("Truncated FLD donor batch");
            remote.insert(remote.end(), reply.begin(), reply.end());
        }
        auto const local = state.values();
        for (auto const &row : pending)
            consume(row, row.peer == me ? local.data() + 2uL * row.source : remote.data() + row.source);
        pending.clear();
    }

    template <bool Heat>
    void append(amr::Cell donor, Index dst, std::uint8_t depth, bool last, auto const &consume) {
        Row const row{Index(owners[donor.patch]), index(donor), dst, last, depth};
        if (row.peer == me && pending.empty()) {
            consume(row, state.values().data() + 2uL * row.source);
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
    auto const mark = [&](Index i, double y, unsigned char *other) {
        double const x = values[2uL * i];
        if (x == y) return;
        double const jump = std::abs(x - y) / std::max(x, y);
        unsigned char const flag = jump >= config.threshold ? 2 : (jump >= .5 * config.threshold);
        marks[i] = std::max(marks[i], flag);
        if (other) *other = std::max(*other, flag);
    };
    auto const both = [&](Index i, Index j) { mark(i, values[2uL * j], &marks[j]); };
    for (std::size_t p = 0; p < mesh.size(); ++p) {
        if (read.owners[p] != read.me) continue;
        auto const &box = mesh[p].box;
        for (int axis = 0; axis < 3; ++axis)
            forEach(box.shrink(axis, {0, 1}), [&](Point x) {
                Index const i = read.offsets[p] + box.flatten(x);
                both(i, i + box.strides()[axis]);
            });
    }
    auto const consume = [&](Row const &r, double const *v) { mark(r.destination, v[0], nullptr); };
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

Layout taggedLayout(int width, Token next, std::vector<Tile> local, GrayAdapt &stats) {
    auto const &a = getOptions().amr;
    std::vector<std::vector<Point>> tags(a.levels);
    auto const unpack = [&](std::vector<Tile> const &tiles) {
        for (auto const &[level, i, j, k] : tiles)
            tags.at(level).push_back({i * a.blockSize, j * a.blockSize, k * a.blockSize});
    };
    if (dist::sites() == 1) unpack(local);
    else {
        namespace c = hpx::collectives;
        stats.tileDeliveries = local.empty() ? 0 : dist::sites() - 1;
        stats.tileBytes = sizeof(Tile) * local.size() * stats.tileDeliveries;
        auto const name = "/octoII/fld/tiles/" + std::to_string(next) + "/";
        auto const comm = c::create_communicator(name.c_str(),
            c::num_sites_arg{dist::sites()}, c::this_site_arg{dist::rank()});
        for (auto const &tiles : c::all_gather(comm, std::move(local),
                 c::this_site_arg{dist::rank()}, c::generation_arg{1}).get())
            unpack(tiles);
    }
    auto const mode = a.layout == "octree" ? amr::LayoutMode::octree : amr::LayoutMode::patch;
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
    if (count >= std::numeric_limits<Index>::max())
        throw std::length_error("Too many new gray FLD rows");
    Packet result(2 * count);
    auto const &old = read.state.layout();
    std::array<long double, 2> sum{};
    int const children = amr::refinementPower(3);
    auto const weights = detail::restrictionWeights(children, getOptions().amr.levels);
    auto const consume = [&](Row const &row, double const *u) {
        auto *dst = result.data() + 2uL * row.destination;
        if (!row.depth) {
            std::copy_n(u, 2, dst);
            return;
        }
        // fld::adapt adds each descendant in childPoint order with
        // cumulative volume weight. A flush need not end a subtree.
        for (int f = 0; f < 2; ++f) sum[f] += weights[row.depth] * u[f];
        if (row.last) {
            for (int f = 0; f < 2; ++f) dst[f] = double(sum[f]);
            sum = {};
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

}    // namespace fld::migration

namespace fld {

GrayAdapt adaptGray(dist::MeshToken key, dist::MeshToken next, bool accept,
    GrayReview const &review, GrayOwner::Initial const &initial) {
    using namespace migration;
    auto &slot = grayOwners();
    // A previously abandoned attempt can have consumed next on just
    // one site. Fold that site's rejection into the existing token vote.
    std::optional<dist::OwnerSlot<GrayOwner>::Change> change;
    try {
        change.emplace(slot.prepare(key, next));
    } catch (std::logic_error const &) {
        // No prepared change contributes a zero, vetoing all participants.
    }
    double const source = change ? key : 0;
    auto const ids = dist::maximum({source, -source, double(next), -double(next)});
    if (!ids[0] || ids[0] != -ids[1] || ids[2] <= ids[0] || ids[2] != -ids[3])
        throw std::invalid_argument("Inconsistent gray FLD mesh tokens");
    auto &state = slot.get(key);
    auto const &a = getOptions().amr;
    int const width = state.width();
    GrayAdapt stats;
    std::optional<amr::ExchangePlanD<3>> plan;
    std::optional<Reader> reader;
    std::vector<Tile> tiles;
    std::exception_ptr failure;
    try {
        if (initial && state.steps())
            throw std::invalid_argument("Gray FLD analytic sampling requires the initial epoch");
        if (!state.periodic())
            throw std::invalid_argument("Gray FLD adaptation requires periodic boundaries");
        if (width < 4 || !std::has_single_bit(unsigned(width)) || a.levels < 0 || a.levels > detail::maxDepth ||
            !amr::fitsHierarchy<3>(width, a.levels) || a.blockSize < 2 || a.blockSize % 2 ||
            width % a.blockSize || (a.layout != "octree" && a.layout != "patch") ||
            !(a.threshold > 0 && std::isfinite(a.threshold)))
            throw std::invalid_argument("Invalid gray FLD refinement settings");
        if (a.levels) {
            auto const &mesh = state.layout();
            plan.emplace(mesh, width, amr::validateLayout(mesh, width, a.levels), false);
            reader.emplace(key, state, stats);
            tiles = tag(*reader, *plan);
            std::vector<amr::Interface>().swap(plan->interfaces);
        }
    } catch (...) {
        failure = std::current_exception();
    }
    double const mode = double(a.levels) * 2 + bool(initial);
    auto const flags = dist::maximum({failure ? 1. : 0., mode, -mode, 0.});
    if (flags[0] || flags[1] != -flags[2]) {
        if (failure) std::rethrow_exception(failure);
        throw std::runtime_error("Gray FLD tagging rejected by a peer");
    }
    if (!a.levels) return stats;

    Layout layout;
    try {
        layout = taggedLayout(width, next, std::move(tiles), stats);
        stats.changed = !std::ranges::equal(layout, state.layout(), [](auto const &x, auto const &y) {
            return x.level == y.level && x.box == y.box;
        });
    } catch (...) {
        failure = std::current_exception();
    }
    auto const shape = dist::maximum({failure ? 1. : 0., double(stats.changed), -double(stats.changed), 0.});
    if (shape[0] || shape[1] != -shape[2]) {
        if (failure) std::rethrow_exception(failure);
        throw std::runtime_error("Gray FLD layout rejected by a peer");
    }
    if (!stats.changed) {
        state.finishRegrid();
        return stats;
    }

    try {
        // Initial refinement samples the analytic pulse on the new leaves.
        // No inter-owner donor values are needed until the first solve.
        Packet values;
        if (!initial) values = transfer(*reader, *plan, layout);
        reader.reset();
        plan.reset();
        if (initial) {
            auto const s = state.setup();
            change->candidate = std::make_unique<GrayOwner>(
                layout, s.width, s.length, s.medium, initial, s.options);
        } else change->candidate = state.remap(std::move(layout), std::move(values));
        if (review && !review(*change->candidate, stats)) accept = false;
    } catch (...) {
        failure = std::current_exception();
    }
    if (!dist::commitOwners(accept && !failure, *change)) {
        if (failure) std::rethrow_exception(failure);
        throw std::runtime_error("Gray FLD regrid rejected");
    }
    return stats;
}

}    // namespace fld
