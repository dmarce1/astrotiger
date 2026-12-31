// Static dyadic forests. Connectivity and plan construction use integer data only.
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdlib>
#include <limits>
#include <span>
#include <stdexcept>
#include <type_traits>
#include <utility>
#include <vector>

#include "box.hpp"
#include "face.hpp"

namespace coord::forest {

using Index = std::uint32_t;
constexpr int maxLevel = 15;    // 32768 level-local boxes, as in amr_partition.hpp.

// Signed, one-based source slots in destination order. Tangents omit the
// normal axis. Bit zero is the lowest numbered tangential axis.
template <int D>
struct Orientation {
    static_assert(1 <= D && D <= 3);
    std::array<std::int8_t, D - 1> axis = [] {
        std::array<std::int8_t, D - 1> a{};
        for (int j = 0; j < D - 1; ++j) a[j] = j + 1;
        return a;
    }();

    bool operator==(Orientation const &) const = default;

    Orientation inverse() const {
        Orientation back;
        unsigned seen = 0;
        for (int j = 0; j < D - 1; ++j) {
            int const i = std::abs(axis[j]) - 1;
            if (i < 0 || i >= D - 1 || (seen & (1u << i)))
                throw std::invalid_argument("Invalid forest tangent permutation");
            seen |= 1u << i;
            back.axis[i] = axis[j] < 0 ? -1 - j : 1 + j;
        }
        return back;
    }

    template <typename T>
    std::array<T, D - 1> apply(std::array<T, D - 1> const &u, T end = {}) const {
        std::array<T, D - 1> v{};
        for (int j = 0; j < D - 1; ++j) {
            T const x = u[std::abs(axis[j]) - 1];
            v[j] = axis[j] < 0 ? end - x : x;
        }
        return v;
    }
};

struct RootFace {
    Index root;
    int face;    // Face<D> encoding, 2 * axis + upper.
    bool operator==(RootFace const &) const = default;
};

enum class Kind : std::uint8_t { physical, interior, periodic };

template <int D>
struct Link {
    RootFace peer{};
    Orientation<D> orientation{};
    Kind kind = Kind::physical;
    std::array<double, D> shift{};    // x_peer = x_local + shift
};

// A corner has equal endpoints. An oriented edge has distinct endpoints
// differing by one Child<D> bit. Enumerate incidence only when requested.
struct Entity {
    Index root;
    int first, last;
    bool operator==(Entity const &) const = default;
};

template <int D>
class Connectivity {
    std::vector<std::array<Link<D>, 2 * D>> links_;

    void join(RootFace a, RootFace b, Orientation<D> orientation, Kind kind,
        std::array<double, D> shift) {
        if (a == b || link(a).kind != Kind::physical || link(b).kind != Kind::physical)
            throw std::invalid_argument("Forest face is already paired or self-linked");
        auto const back = orientation.inverse();
        for (double x : shift)
            if (!std::isfinite(x)) throw std::invalid_argument("Invalid forest translation");
        links_[a.root][a.face] = {b, orientation, kind, shift};
        for (double &x : shift) x = -x;
        links_[b.root][b.face] = {a, back, kind, shift};
    }

public:
    explicit Connectivity(Index roots = 1) : links_(roots) {
        if (!roots) throw std::invalid_argument("Empty forest");
    }
    Index roots() const { return static_cast<Index>(links_.size()); }

    Link<D> const &link(RootFace a) const {
        return links_.at(a.root).at(a.face);
    }

    void connect(RootFace a, RootFace b, Orientation<D> orientation = {}) {
        join(a, b, orientation, Kind::interior, {});
    }
    void periodic(RootFace a, RootFace b, std::array<double, D> shift = {},
        Orientation<D> orientation = {}) {
        join(a, b, orientation, Kind::periodic, shift);
    }

    std::vector<Entity> incident(Entity seed) const {
        int const diff = seed.first ^ seed.last;
        if (seed.root >= roots() || unsigned(seed.first) >= 1u << D ||
            unsigned(seed.last) >= 1u << D || (diff & (diff - 1)))
            throw std::invalid_argument("Invalid forest corner or edge");
        std::vector<Entity> found{seed};
        for (std::size_t i = 0; i < found.size(); ++i) {
            auto const [root, first, last] = found[i];
            for (int d = 0; d < D; ++d) {
                if ((first ^ last) & (1 << d)) continue;
                auto const &to = link({root, 2 * d + ((first >> d) & 1)});
                if (to.kind == Kind::physical) continue;
                auto const map = [&](int corner) {
                    std::array<int, D - 1> u{};
                    for (int j = 0; j < D - 1; ++j)
                        u[j] = (corner >> (j + (j >= d))) & 1;
                    auto const v = to.orientation.apply(u, 1);
                    int child = 0;
                    for (int j = 0; j < D - 1; ++j) child |= v[j] << j;
                    return int(Child<D>(Child<D - 1>(child), Face<D>(to.peer.face)));
                };
                Entity const other{to.peer.root, map(first), map(last)};
                if (std::find(found.begin(), found.end(), other) == found.end())
                    found.push_back(other);
            }
        }
        return found;
    }
};

template <int D>
Connectivity<D> polar() {
    static_assert(D == 2 || D == 3);
    Connectivity<D> mesh;
    mesh.periodic({0, 2}, {0, 3});
    return mesh;
}

// Signed physical axes of the right-handed (normal,t1,t2) frames in
// geometry.hpp. An extrusion keeps z as the last tangent on every seam.
template <int D>
Connectivity<D> coreWedges(int radialDimension = D) {
    static_assert(D == 2 || D == 3);
    if (radialDimension < 2 || radialDimension > D)
        throw std::invalid_argument("Invalid core dimension");
    constexpr int frame[6][3] = {
        {1, 2, 3}, {-1, -2, 3}, {2, -1, 3}, {-2, 1, 3}, {3, 1, 2}, {-3, 1, -2}};
    auto const face = [](int axis) { return 2 * (std::abs(axis) - 1) + (axis > 0); };
    Index const count = 2 * radialDimension;
    Connectivity<D> mesh(count + 1);
    for (Index w = 0; w < count; ++w) {
        int const n = frame[w][0];
        Orientation<D> fromCore;
        for (int j = 1; j < D; ++j) {
            int const t = frame[w][j];
            int const slot = std::abs(t) - (std::abs(t) > std::abs(n));
            fromCore.axis[j - 1] = t > 0 ? slot : -slot;
        }
        mesh.connect({0, face(n)}, {w + 1, 0}, fromCore);
        for (Index v = w + 1; v < count; ++v) {
            int const m = frame[v][0];
            if (std::abs(n) == std::abs(m)) continue;
            auto const side = [&](Index block, int direction) {
                int j = 1;
                while (std::abs(frame[block][j]) != std::abs(direction)) ++j;
                return 2 * j + (frame[block][j] == direction);
            };
            int const a = side(w, m), b = side(v, n);
            Orientation<D> across;
            if constexpr (D == 3)
                if (frame[w][3 - a / 2] != frame[v][3 - b / 2]) across.axis[1] = -2;
            mesh.connect({w + 1, a}, {v + 1, b}, across);
        }
    }
    return mesh;
}

template <int D>
struct Leaf {
    Index root;
    int level;
    std::array<int, D> lower;    // Unit box on the root's level-local lattice.

    Box<D, int> box() const {
        auto upper = lower;
        for (int &x : upper) ++x;
        return {lower, upper};
    }

    Leaf child(int bits) const {
        Leaf result{root, level + 1, {}};
        for (int d = 0; d < D; ++d) result.lower[d] = 2 * lower[d] + ((bits >> d) & 1);
        return result;
    }
};

template <int D>
std::vector<Leaf<D>> uniform(std::span<int const> levels) {
    std::size_t total = 0;
    for (int level : levels) {
        if (level < 0 || level > maxLevel ||
            (std::uint64_t{1} << (D * level)) > std::numeric_limits<Index>::max() - total)
            throw std::invalid_argument("Invalid forest size");
        total += std::uint64_t{1} << (D * level);
    }
    std::vector<Leaf<D>> leaves;
    leaves.reserve(total);
    auto const add = [&](auto const &self, Leaf<D> const &leaf) -> void {
        if (leaf.level == levels[leaf.root]) return leaves.push_back(leaf);
        for (int i = 0; i < 1 << D; ++i) self(self, leaf.child(i));
    };
    for (Index root = 0; root < levels.size(); ++root) add(add, {root, 0, {}});
    return leaves;
}

template <int D>
struct Mortar {
    Index owner, peer;
    std::int8_t ownerFace, peerFace;
    std::int8_t tile;    // -1 for conforming, otherwise owner tangent bits.
    Orientation<D> orientation;
    bool rootSeam;

    auto ownerCoordinates(std::array<double, D - 1> u) const {
        if (tile >= 0)
            for (int j = 0; j < D - 1; ++j)
                u[j] = 0.5 * (u[j] + (((tile >> j) & 1) ? 1. : -1.));
        return u;
    }

    double ownerScale() const { return tile < 0 ? 1. : 1. / (1 << (D - 1)); }
};

namespace detail {

template <int D>
std::uint64_t morton(Leaf<D> const &leaf) {
    std::uint64_t key = 0;
    for (int b = 0; b < leaf.level; ++b)
        for (int d = 0; d < D; ++d)
            key |= std::uint64_t((leaf.lower[d] >> b) & 1) << (D * b + d);
    return key << (D * (maxLevel - leaf.level));
}

// Each subtree is a half-open interval of finest-level Morton keys. Exact
// tiling certifies order, completeness and uniqueness in one linear pass.
template <int D>
class Lookup {
    std::vector<Index> offsets_;
    std::vector<std::uint64_t> starts_;

public:
    Lookup(Index roots, std::span<Leaf<D> const> leaves) {
        if (leaves.size() > std::numeric_limits<Index>::max())
            throw std::overflow_error("Too many forest leaves");
        offsets_.reserve(std::size_t(roots) + 1);
        starts_.reserve(leaves.size());
        for (Index r = 0; r < roots; ++r) {
            offsets_.push_back(starts_.size());
            std::uint64_t next = 0;
            while (starts_.size() < leaves.size() && leaves[starts_.size()].root == r) {
                auto const &leaf = leaves[starts_.size()];
                if (leaf.level < 0 || leaf.level > maxLevel)
                    throw std::invalid_argument("Invalid forest level");
                for (int x : leaf.lower)
                    if (x < 0 || x >= 1 << leaf.level)
                        throw std::invalid_argument("Leaf outside root");
                if (morton(leaf) != next)
                    throw std::invalid_argument("Incomplete or unordered forest");
                starts_.push_back(next);
                next += std::uint64_t{1} << (D * (maxLevel - leaf.level));
            }
            if (next != std::uint64_t{1} << (D * maxLevel))
                throw std::invalid_argument("Incomplete forest root");
        }
        if (starts_.size() != leaves.size()) throw std::invalid_argument("Unknown forest root");
        offsets_.push_back(starts_.size());
    }

    Index locate(Leaf<D> const &candidate) const {
        auto const begin = starts_.begin();
        auto const it = std::upper_bound(begin + offsets_[candidate.root],
            begin + offsets_[candidate.root + 1], morton(candidate));
        return static_cast<Index>(it - begin - 1);
    }
};

}    // namespace detail

// One pass per topology generation. Callbacks populate the consumer's plan,
// never a dense neighbor table. Discard partial output if validation fails.
template <int D>
void plan(Connectivity<D> const &mesh, std::type_identity_t<std::span<Leaf<D> const>> leaves,
    auto const &mortar, auto const &boundary) {
    detail::Lookup<D> const lookup(mesh.roots(), leaves);
    for (Index i = 0; i < leaves.size(); ++i) {
        auto const &leaf = leaves[i];
        int const end = (1 << leaf.level) - 1;
        for (std::int8_t f = 0; f < 2 * D; ++f) {
            int const d = f / 2;
            auto neighbor = leaf;
            auto &x = neighbor.lower;
            x[d] += (f & 1) ? 1 : -1;
            bool const seam = x[d] < 0 || x[d] > end;
            std::int8_t g = f ^ 1;
            Orientation<D> orientation;
            if (seam) {
                auto const &link = mesh.link({leaf.root, f});
                if (link.kind == Kind::physical) {
                    boundary(i, RootFace{leaf.root, f});
                    continue;
                }
                g = link.peer.face;
                neighbor.root = link.peer.root;
                orientation = link.orientation;
                std::array<int, D - 1> u{};
                for (int j = 0; j < D - 1; ++j) u[j] = x[j + (j >= d)];
                auto const v = orientation.apply(u, end);
                x[g / 2] = (g & 1) ? end : 0;
                for (int j = 0; j < D - 1; ++j) x[j + (j >= g / 2)] = v[j];
            }
            Index const p = lookup.locate(neighbor);
            int const delta = leaves[p].level - leaf.level;
            if (delta < 0) continue;    // The coarse side enumerates this tile.
            if (delta == 0) {
                if (i < p || (i == p && f < g))
                    mortar(Mortar<D>{i, p, f, g, -1, orientation, seam});
                continue;
            }
            // The neighbor box is refined. Its first descendant need not
            // touch our face, so test only the children on the shared side.
            for (std::int8_t tile = 0; tile < (1 << (D - 1)); ++tile) {
                std::array<int, D - 1> bits{};
                for (int j = 0; j < D - 1; ++j) bits[j] = (tile >> j) & 1;
                auto const mapped = orientation.apply(bits, 1);
                int child = 0;
                for (int j = 0; j < D - 1; ++j) child |= mapped[j] << j;
                auto const fine = neighbor.child(Child<D>(Child<D - 1>(child), Face<D>(g)));
                Index const q = lookup.locate(fine);
                if (leaves[q].level != fine.level)
                    throw std::invalid_argument("Forest face exceeds 2:1 balance");
                mortar(Mortar<D>{i, q, f, g, tile, orientation, seam});
            }
        }
    }
}

}    // namespace coord::forest
