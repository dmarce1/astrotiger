// Local views of the synchronized disk's replicated metadata. No field storage.
#pragma once

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <span>
#include <stdexcept>
#include <vector>

#include "coord/amr.hpp"
#include "coord/modal.hpp"

namespace coord::forest::disk {

// The caller keeps these immutable views alive until the generation is retired.
// Slot numbers are per site. A global index is meaningful only in this layout.
struct Layout {
    Connectivity<2> const &mesh;
    std::span<Root<2> const> roots;
    std::span<Leaf<2> const> leaves;
    std::span<std::size_t const> owners;
    Index sites;
    std::vector<Index> slots;

    Layout(Connectivity<2> const &connections, std::span<Root<2> const> charts,
        std::span<Leaf<2> const> cells, std::span<std::size_t const> placement, Index count)
      : mesh(connections), roots(charts), leaves(cells), owners(placement), sites(count) {
        if (!sites || roots.size() != mesh.roots() || leaves.size() != owners.size() ||
            leaves.size() > std::numeric_limits<Index>::max())
            throw std::invalid_argument("Invalid disk layout extent");
        for (Index r = 0; r < roots.size(); ++r)
            if (roots[r].id() != r) throw std::invalid_argument("Misordered disk chart");
        std::vector<Index> next(sites);
        slots.reserve(owners.size());
        for (auto p : owners) {
            if (p >= sites) throw std::invalid_argument("Invalid disk owner");
            slots.push_back(next[p]++);
        }
    }

    // Check even roots and leaves with no cross-site face.
    void matchDomain(Layout const &other) const {
        if (sites != other.sites || !std::ranges::equal(roots, other.roots))
            throw std::invalid_argument("Disk domain mismatch");
        for (Index r = 0; r < roots.size(); ++r) {
            for (int f = 0; f < 4; ++f) {
                auto const &a = mesh.link({r, f});
                auto const &b = other.mesh.link({r, f});
                if (a.kind != b.kind || a.peer != b.peer || a.orientation != b.orientation ||
                    a.shift != b.shift)
                    throw std::invalid_argument("Disk link mismatch");
            }
        }
    }

    void match(Layout const &other) const {
        matchDomain(other);
        if (!std::ranges::equal(owners, other.owners))
            throw std::invalid_argument("Disk placement mismatch");
        for (Index i = 0; i < leaves.size(); ++i) {
            auto const &a = leaves[i], &b = other.leaves[i];
            if (a.root != b.root || a.level != b.level || a.lower != b.lower)
                throw std::invalid_argument("Disk leaf mismatch");
        }
    }
};

struct Extent {
    std::size_t records = 0;
    std::size_t nodes = 0;    // Migration counts one coefficient row per node.

    std::size_t append(std::size_t count) {
        constexpr auto limit = std::numeric_limits<std::size_t>::max();
        if (!count || count > limit - nodes || records == limit)
            throw std::overflow_error("Invalid disk row extent");
        auto const offset = nodes;
        nodes += count;
        ++records;
        return offset;
    }

    bool operator==(Extent const &) const = default;
};

struct Peer {
    Extent outgoing, incoming;    // Trace or migration. Flux uses the reverse.
};

enum class Role : std::uint8_t { local, solve, supply };

struct Face {
    Mortar<2> tile;
    Index ownerSlot, peerSlot;
    Index site;    // Opposite site, or self for local tiles.
    Role role;
    std::uint8_t q;
    std::size_t offset;    // Nodes from the start of this directed packet.

    // Both endpoints derive the same record, including the ordered GL rule.
    // The GL table for a given q is unique in disk v1.
    bool matches(Face const &b) const {
        auto const &m = tile, &n = b.tile;
        return m.owner == n.owner && m.peer == n.peer && m.ownerFace == n.ownerFace &&
            m.peerFace == n.peerFace && m.tile == n.tile && m.orientation == n.orientation &&
            m.rootSeam == n.rootSeam && ownerSlot == b.ownerSlot && peerSlot == b.peerSlot &&
            q == b.q && offset == b.offset;
    }
};

struct Exterior {
    Index leaf, slot;
    RootFace face;
};

struct FacePlan {
    Index me;
    std::vector<Peer> peers;
    std::vector<Face> incident;
    std::vector<Exterior> exterior;

    FacePlan(Layout const &layout, Index rank) : me(rank), peers(layout.sites) {
        if (me >= layout.sites) throw std::invalid_argument("Invalid disk site");
        auto const ruleSize = [&](Index i) {
            auto const &leaf = layout.leaves[i];
            return modal::detail::rule<2>(layout.roots[leaf.root].kind(), leaf.level).nodes.size();
        };
        plan(layout.mesh, layout.leaves, [&](Mortar<2> const &m) {
            Index const a = layout.owners[m.owner], b = layout.owners[m.peer];
            if (a != me && b != me) return;
            Index const site = a == me ? b : a;
            auto const q = std::max(ruleSize(m.owner), ruleSize(m.peer));
            auto const role = site == me ? Role::local : a == me ? Role::solve : Role::supply;
            auto &peer = peers[site];
            std::size_t const offset = role == Role::local ? 0 :
                (role == Role::solve ? peer.incoming : peer.outgoing).append(q);
            incident.push_back({m, layout.slots[m.owner], layout.slots[m.peer], site, role,
                static_cast<std::uint8_t>(q), offset});
        }, [&](Index i, RootFace f) {
            if (layout.owners[i] == me) exterior.push_back({i, layout.slots[i], f});
        });
    }
};

struct Family {
    Index i, take, j, put;
    bool operator==(Family const &) const = default;
};

struct Move {
    Family family;
    Index member;    // Child bit pattern, zero for unchanged leaves.
    Index source, destination, sourceSlot, destinationSlot;
    std::size_t offset;

    bool operator==(Move const &) const = default;
};

// Construct after validating both generations with FacePlan. The family
// operator remains with 06. Only members crossing a locality appear here.
struct Migration {
    Index me;
    std::vector<Peer> peers;
    std::vector<Move> moves;

    Migration(Layout const &before, Layout const &after, Index rank)
      : me(rank), peers(before.sites) {
        if (me >= before.sites) throw std::invalid_argument("Invalid migration site");
        before.matchDomain(after);
        adaptivity::forEachFamily<2>(before.leaves, after.leaves,
            [&](Index i, Index take, Index j, Index put) {
                for (Index bit = 0; bit < std::max(take, put); ++bit) {
                    Index const oldLeaf = i + (take == 1 ? 0 : bit);
                    Index const newLeaf = j + (put == 1 ? 0 : bit);
                    Index const a = before.owners[oldLeaf], b = after.owners[newLeaf];
                    if (a == b || (a != me && b != me)) continue;
                    auto &batch = a == me ? peers[b].outgoing : peers[a].incoming;
                    moves.push_back({{i, take, j, put}, bit, a, b, before.slots[oldLeaf],
                        after.slots[newLeaf], batch.append(1)});
                }
            });
    }
};

// Compare two independently prepared endpoints once, before activating them.
// The transport can stream the same directed descriptors during setup.
inline void match(FacePlan const &a, FacePlan const &b) {
    if (a.me == b.me || a.peers.size() != b.peers.size() ||
        a.peers.at(b.me).outgoing != b.peers.at(a.me).incoming ||
        a.peers[b.me].incoming != b.peers[a.me].outgoing)
        throw std::invalid_argument("Disk peer extent mismatch");
    auto it = b.incident.begin();
    for (auto const &face : a.incident) {
        if (face.site != b.me) continue;
        while (it != b.incident.end() && it->site != a.me) ++it;
        if (it == b.incident.end() || !face.matches(*it) ||
            !((face.role == Role::supply && it->role == Role::solve) ||
                (face.role == Role::solve && it->role == Role::supply)))
            throw std::invalid_argument("Disk mortar mismatch");
        ++it;
    }
    for (; it != b.incident.end(); ++it)
        if (it->site == a.me) throw std::invalid_argument("Unexpected disk mortar");
}

inline void match(Migration const &a, Migration const &b) {
    if (a.me == b.me || a.peers.size() != b.peers.size() ||
        a.peers.at(b.me).outgoing != b.peers.at(a.me).incoming ||
        a.peers[b.me].incoming != b.peers[a.me].outgoing)
        throw std::invalid_argument("Disk migration extent mismatch");
    auto const between = [&](Move const &m) {
        return (m.source == a.me && m.destination == b.me) ||
            (m.source == b.me && m.destination == a.me);
    };
    auto it = b.moves.begin();
    for (auto const &m : a.moves) {
        if (!between(m)) continue;
        it = std::find_if(it, b.moves.end(), between);
        if (it == b.moves.end() || m != *it)
            throw std::invalid_argument("Disk migration route mismatch");
        ++it;
    }
    if (std::find_if(it, b.moves.end(), between) != b.moves.end())
        throw std::invalid_argument("Unexpected migration row");
}

}    // namespace coord::forest::disk
