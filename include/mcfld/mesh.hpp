#pragma once

#include <array>
#include <cstddef>
#include <memory>
#include <span>
#include <vector>

namespace mcfld {

struct Leaf {
    std::array<int, 3> index;
    int level;

    bool operator==(Leaf const&) const = default;
};

std::vector<Leaf> uniformlyRooted(int n);

// Complete dyadic partition of an n^3 root grid. Root and leaf indices are
// zero-based. Face balance includes periodic images, but excludes edges/corners.
struct LeafMesh {
    std::vector<Leaf> leaves;
    int deepestLevel() const {
        return deepest_;
    }

    bool compatible(int roots, bool periodic, int maxLevel) const {
        return roots == n_ && periodic == periodic_ && maxLevel >= deepest_;
    }

    static std::shared_ptr<LeafMesh const> build(
        int n, bool periodic, std::vector<Leaf> leaves, std::size_t limit);

    // Side is -1 or +1. A physical boundary returns {-1}. Four fine neighbors
    // are ordered by the bits in axes (axis+1)%3, (axis+2)%3, low bit first.
    std::span<int const> adjacent(std::size_t cell, int axis, int side) const;

    // Leaf containing the center of an in-domain query cell. A point on a
    // subdivision plane belongs to the upper half of the parent.
    std::size_t locate(std::array<int, 3> index, int level) const;

private:
    friend struct TransportPatch;
    friend struct PacketPatch;
    int n_ = 0, deepest_ = 0;
    bool periodic_ = false;
    // The first n^3 entries are the roots. Negative entries point to an
    // octet of children, so lookup only needs space for occupied nodes.
    std::vector<int> tree_;
    // Most faces need one integer. Only the coarse side of a split face
    // needs an additional four indices, addressed by a negative face code.
    std::vector<std::array<int, 6>> faces_;
    std::vector<std::array<int, 4>> fans_;

    std::size_t slot(std::array<int, 3> const& index, int level) const;
    void construct(bool periodic, std::size_t limit);
};

}    // namespace mcfld
