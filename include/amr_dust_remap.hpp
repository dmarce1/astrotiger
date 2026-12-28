// Density-tagged periodic dust octrees. Only metadata is replicated.
// A remap reads accepted owners and writes a completely separate candidate.
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <optional>
#include <span>
#include <stdexcept>
#include <utility>
#include <vector>

#include <hpx/serialization/array.hpp>

#include "amr_coupling.hpp"
#include "amr_dust_links.hpp"
#include "amr_dust_mesh.hpp"

namespace dust {

struct RegridReport {
    bool changed = false;
    Traffic marks, transfer;
    std::size_t refined = 0, coarsened = 0, migrated = 0, splitParents = 0;
};

namespace remap_detail {

using Point = amr::PointD<3>;
using Box = amr::Region<3>;
using Tile = amr::distributed::CouplingTile;
using Stamp = amr::distributed::MeshStamp;
using Plan = amr::distributed::CouplingPlan;
using Layout = std::vector<amr::PatchBox<3>>;
using Mark = std::array<std::uint16_t, 4>;

// Refine one level at an occupied block. At maximum depth retain
// its parent split. makeLayout closes all required balanced ancestors.
inline std::vector<Mark> mark(LeafMesh const &mesh, int block, double threshold) {
    std::vector<Mark> marks;
    for (std::size_t p = 0; p < mesh.size(); ++p) {
        if (!mesh.owns(p)) continue;
        auto const &[level, box] = mesh.region(p);
        bool dense = false;
        for (auto const &u : mesh.state(p)) {
            validate(u);
            dense |= u.rho >= threshold;
        }
        int const tag = std::min(level, mesh.maxLevel() - 1);
        Mark m{std::uint16_t(tag)};
        for (int d = 0; d < 3; ++d) {
            if (box.span(d) != block || box.lowerBound(d) % block)
                throw std::invalid_argument("Dust adaptation requires aligned cubic blocks");
            int const i = box.lowerBound(d) / block;
            m[d + 1] = std::uint16_t(level == tag ? i : i / amr::refinementRatio());
        }
        if (dense && tag >= 0) marks.push_back(m);
    }
    std::sort(marks.begin(), marks.end());
    marks.erase(std::unique(marks.begin(), marks.end()), marks.end());
    return marks;
}

inline Layout layout(Links const &links, LeafMesh const &mesh, int block,
    std::vector<Mark> marks, RegridReport &report) {
    std::vector<std::vector<Point>> tags(mesh.maxLevel());
    auto const unpack = [&](auto const &list) {
        for (auto const &[level, x, y, z] : list)
            tags.at(level).push_back({block * x, block * y, block * z});
    };
    if (links.sites == 1) unpack(marks);
    else {
        report.marks.packets = marks.empty() ? 0 : links.sites - 1;
        report.marks.bytes = report.marks.packets * marks.size() * sizeof(Mark);
        for (auto const &list : links.gatherTiles(std::move(marks))) unpack(list);
    }
    return amr::makeLayout<3>(mesh.baseWidth(), std::move(tags), amr::LayoutMode::octree, block);
}

// Accumulate conserved fields in geometric order with integer volumes.
// Only one parent is live, even when its children straddle many owners.
struct Average {
    std::array<long double, 4> total{};
    std::uint64_t volume = 0;

    void add(State const &u, std::uint64_t cells) {
        volume += cells;
        total[0] += static_cast<long double>(u.rho) * cells;
        for (int d = 0; d < 3; ++d) total[d + 1] += static_cast<long double>(u.momentum[d]) * cells;
    }

    State finish() const {
        if (!volume) throw std::logic_error("Empty dust remap");
        State u{double(total[0] / volume)};
        for (int d = 0; d < 3; ++d) u.momentum[d] = double(total[d + 1] / volume);
        return u;
    }
};

inline State restrictBox(LeafMesh const &old, int p, Box const &box) {
    auto const &patch = old.region(p).box;
    auto const field = old.state(p);
    Average sum;
    forEach(box, [&](Point const &x) { sum.add(field[patch.flatten(x)], 1); });
    return sum.finish();
}

inline std::uint64_t cube(std::uint64_t n) { return n * n * n; }

// One row per old patch intersecting a new coarse cell. Even if the
// overlap plan splits the intersection into many child tiles, only the
// first tile (containing its lower corner) represents this entire box.
inline Box overlap(LeafMesh const &old, Tile const &t) {
    if (!t.depth) return t.leaves();
    Point lo{}, hi{};
    int const stride = amr::refinementPower(t.depth);
    int const scale = amr::refinementPower(t.depth + t.levels);
    for (int d = 0; d < 3; ++d) {
        lo[d] = t.node[d] / stride * scale;
        hi[d] = lo[d] + scale;
    }
    return intersection(old.region(t.finePatch).box, Box(lo, hi));
}

inline State unpack(Links::Peer &peer) {
    auto const row = peer.take(4);
    return {row[0], {row[1], row[2], row[3]}};
}

inline void pack(Links::Peer &peer, State const &u) {
    auto row = peer.append(4);
    row[0] = u.rho;
    for (int d = 0; d < 3; ++d) row[d + 1] = u.momentum[d];
}

inline bool same(amr::Cell a, amr::Cell b) {
    return a.patch == b.patch && a.index == b.index;
}

// Reuse the sparse two-mesh intersections. Here the first endpoint
// denotes the accepted dust mesh and the second its private candidate.
// A tie is a copy from the old fine endpoint to the new coarse one.
inline void transfer(Links const &links, LeafMesh const &old, LeafMesh &next, RegridReport &report) {
    constexpr Stamp from{1, 0}, to{2, 0};
    std::optional<Plan> plan;
    std::vector<Links::Peer> peers;
    auto const visit = [&](auto const &apply) {
        plan->visit(old, from, next, to, [&](Tile const &t, auto coarse, auto fine) {
            if (t.gasCoarse) return apply(t, coarse, fine, t.leaves());
            auto const part = overlap(old, t);
            if (t.depth) {
                auto const tile = t.leaves();
                for (int d = 0; d < 3; ++d)
                    if (tile.lowerBound(d) != part.lowerBound(d)) return;
            }
            apply(t, fine, coarse, part);
        });
    };
    auto const read = [&](Tile const &t, Box const &box) {
        if (t.gasCoarse) return old.state(t.coarse.patch)[t.coarse.index];
        if (t.depth || t.levels) return restrictBox(old, t.finePatch, box);
        return old.state(t.finePatch)[old.region(t.finePatch).box.flatten(t.node)];
    };
    Links::checked([&] {
        plan.emplace(old, from, next, to);
        peers.resize(links.sites);
        // The coarse owner sees all pieces of each donor consecutively.
        // Replicate on receipt, sending each old parent only once per peer.
        std::vector<amr::Cell> sent(links.sites, {-1, -1});
        amr::Cell previous{-1, -1};
        visit([&](Tile const &t, auto src, auto dst, Box const &box) {
            if (t.gasCoarse && src == links.me && !same(previous, t.coarse)) {
                previous = t.coarse;
                ++report.refined;
            }
            if (src == dst) return;
            auto const peer = src == links.me ? dst : src;
            if (t.gasCoarse) {
                if (same(sent[peer], t.coarse)) return;
                sent[peer] = t.coarse;
            }
            if (src == links.me) pack(peers[dst], read(t, box));
            else peers[src].expected += 4;
        });
    });

    Links::checked([&] {
        links.exchange(peers, 3, report.transfer);
        Average sum;
        amr::Cell parent{-1, -1}, cached{-1, -1};
        State value{};
        std::size_t first = 0;
        bool split = false;
        auto const scale = [&](int level) {
            return cube(amr::refinementPower(next.maxLevel() - level));
        };
        auto const finish = [&] {
            if (!sum.volume) return;
            if (sum.volume != scale(next.region(parent.patch).level))
                throw std::logic_error("Incomplete dust parent restriction");
            next.state(parent.patch)[parent.index] = sum.finish();
            ++report.coarsened;
            report.splitParents += split;
            sum = {};
        };
        visit([&](Tile const &t, auto src, auto dst, Box const &box) {
            if (dst != links.me) return;
            auto const load = [&] {
                return src == dst ? read(t, box) : unpack(peers[src]);
            };
            if (t.gasCoarse) {
                if (!same(cached, t.coarse)) {
                    cached = t.coarse;
                    value = load();
                }
                auto const &patch = next.region(t.finePatch).box;
                auto field = next.state(t.finePatch);
                forEach(box, [&](Point const &x) { field[patch.flatten(x)] = value; });
            } else if (!t.depth && !t.levels) {
                next.state(t.coarse.patch)[t.coarse.index] = load();
                report.migrated += src != dst;
            } else {
                if (!same(parent, t.coarse)) {
                    finish();
                    parent = t.coarse;
                    first = src;
                    split = false;
                }
                split |= src != first;
                sum.add(load(), box.volume() * scale(old.region(t.finePatch).level));
            }
        });
        finish();
        for (auto const &peer : peers)
            if (peer.cursor != peer.expected) throw std::logic_error("Unused dust remap rows");
        for (std::size_t p = 0; p < next.size(); ++p)
            for (auto const &u : next.state(p)) validate(u);
    });
}

}    // namespace remap_detail

}    // namespace dust
