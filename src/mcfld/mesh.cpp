#include <algorithm>
#include <limits>
#include <stdexcept>
#include <utility>

#include "mcfld/mesh.hpp"

namespace mcfld {
namespace {

    constexpr int maxLevel = 6;
    constexpr int empty = std::numeric_limits<int>::max();

    int rootCount(int n) {
        if (n < 1 || n > 128) {
            throw std::invalid_argument("MCFLD requires 1 to 128 root cells per axis");
        }
        return n * n * n;
    }

    int root(std::array<int, 3> const& p, int level, int n) {
        return (p[0] >> level) + n * ((p[1] >> level) + n * (p[2] >> level));
    }

    int octant(std::array<int, 3> const& p, int bit) {
        return ((p[0] >> bit) & 1) | (((p[1] >> bit) & 1) << 1) | (((p[2] >> bit) & 1) << 2);
    }

    void checkIndex(std::array<int, 3> const& p, int level, int n) {
        if (level < 0 || level > maxLevel ||
            std::any_of(p.begin(), p.end(), [=](int i) { return i < 0 || i >= (n << level); })) {
            throw std::invalid_argument("Invalid MCFLD leaf cell or level");
        }
    }

}    // namespace

std::vector<Leaf> uniformlyRooted(int n) {
    std::vector<Leaf> result;
    result.reserve(rootCount(n));
    for (int k = 0; k < n; ++k) {
        for (int j = 0; j < n; ++j) {
            for (int i = 0; i < n; ++i) {
                result.push_back({{i, j, k}, 0});
            }
        }
    }
    return result;
}

std::size_t LeafMesh::slot(std::array<int, 3> const& index, int level) const {
    int pos = root(index, level, n_);
    for (int bit = level - 1; bit >= 0 && tree_[pos] < 0; --bit) {
        pos = -tree_[pos] + octant(index, bit);
    }
    return pos;
}

std::size_t LeafMesh::locate(std::array<int, 3> index, int level) const {
    if (tree_.empty()) {
        throw std::logic_error("MCFLD transport patches support face traversal only");
    }
    // Fine queries need only their ancestor at the deepest supported level.
    if (level > maxLevel) {
        if (level >= std::numeric_limits<int>::digits) {
            throw std::invalid_argument("MCFLD query level out of range");
        }
        for (int& i : index) {
            i >>= level - maxLevel;
        }
        level = maxLevel;
    }
    checkIndex(index, level, n_);
    int id = tree_[slot(index, level)];
    if (id < 0) {
        // The center is the lower corner of octant 7. Any further
        // subdivisions descend into octant 0.
        id = tree_[-id + 7];
        while (id < 0) {
            id = tree_[-id];
        }
    }
    return static_cast<std::size_t>(id);
}

std::span<int const> LeafMesh::adjacent(std::size_t cell, int axis, int side) const {
    if (cell >= faces_.size() || axis < 0 || axis >= 3 || (side != -1 && side != 1)) {
        throw std::out_of_range("Invalid MCFLD cell face");
    }
    int const& face = faces_[cell][2 * axis + (side > 0)];
    if (face < -1) {
        return fans_[-2 - face];
    }
    return {&face, 1};
}

std::shared_ptr<LeafMesh const> LeafMesh::build(
    int n, bool periodic, std::vector<Leaf> leaves, std::size_t limit) {
    auto mesh = std::make_shared<LeafMesh>();
    mesh->n_ = n;
    mesh->leaves = std::move(leaves);
    mesh->construct(periodic, limit);
    mesh->periodic_ = periodic;
    for (auto const& leaf : mesh->leaves) {
        mesh->deepest_ = std::max(mesh->deepest_, leaf.level);
    }
    return mesh;
}

void LeafMesh::construct(bool periodic, std::size_t limit) {
    std::size_t const roots = rootCount(n_);
    if (leaves.size() > limit) {
        throw std::length_error("MCFLD leaf limit exceeded");
    }
    if (leaves.size() < roots || (leaves.size() - roots) % 7 != 0) {
        throw std::invalid_argument("Incomplete MCFLD leaf partition");
    }
    // Each split adds seven leaves and one internal node. This determines
    // the exact initial allocation and lets us detect holes without a bitmap.
    std::size_t const nodes = leaves.size() + (leaves.size() - roots) / 7;
    if (nodes > empty) {
        throw std::length_error("MCFLD octree index overflow");
    }
    tree_.reserve(nodes);
    tree_.resize(roots, empty);
    auto branch = [&](std::size_t pos) {
        if (tree_.size() > empty - 8) {
            throw std::length_error("MCFLD octree index overflow");
        }
        int const start = static_cast<int>(tree_.size());
        tree_[pos] = -start;
        tree_.resize(tree_.size() + 8, empty);
        return start;
    };
    int deepest = 0;
    for (std::size_t cell = 0; cell < leaves.size(); ++cell) {
        auto const& [p, level] = leaves[cell];
        checkIndex(p, level, n_);
        deepest = std::max(deepest, level);
        int pos = root(p, level, n_);
        for (int bit = level - 1; bit >= 0; --bit) {
            if (tree_[pos] == empty && tree_.size() < nodes) {
                branch(pos);
            }
            if (tree_[pos] >= 0) {
                throw std::invalid_argument("Incomplete or overlapping MCFLD leaves");
            }
            pos = -tree_[pos] + octant(p, bit);
        }
        if (tree_[pos] != empty) {
            throw std::invalid_argument("Overlapping MCFLD leaves");
        }
        tree_[pos] = static_cast<int>(cell);
    }

    // Stop at the query level, even when the opposite subtree is finer.
    auto across = [&](Leaf leaf, int axis, int side) {
        int& i = leaf.index[axis];
        i += side;
        int const width = n_ << leaf.level;
        if (i < 0 || i >= width) {
            if (!periodic) {
                return empty;
            }
            i -= side * width;
        }
        return tree_[slot(leaf.index, leaf.level)];
    };
    // Sweep fine to coarse. Every split requested by level L produces
    // children at most L-1, so later passes handle all induced imbalances.
    for (int level = deepest; level >= 2; --level) {
        std::size_t const end = leaves.size();
        for (std::size_t cell = 0; cell < end; ++cell) {
            Leaf const leaf = leaves[cell];
            if (leaf.level != level) {
                continue;
            }
            for (int axis = 0; axis < 3; ++axis) {
                for (int side : {-1, 1}) {
                    int id = across(leaf, axis, side);
                    while (id >= 0 && id != empty && leaves[id].level < level - 1) {
                        if (limit - leaves.size() < 7) {
                            throw std::length_error("Balancing exceeds MCFLD leaf limit");
                        }
                        Leaf const parent = leaves[id];
                        int const start = branch(slot(parent.index, parent.level));
                        for (int child = 0; child < 8; ++child) {
                            Leaf sub = parent;
                            ++sub.level;
                            for (int d = 0; d < 3; ++d) {
                                sub.index[d] = 2 * sub.index[d] + ((child >> d) & 1);
                            }
                            if (child == 0) {
                                leaves[id] = sub;
                                tree_[start] = id;
                            } else {
                                tree_[start + child] = static_cast<int>(leaves.size());
                                leaves.push_back(sub);
                            }
                        }
                        id = across(leaf, axis, side);
                    }
                }
            }
        }
    }

    faces_.resize(leaves.size());
    for (std::size_t cell = 0; cell < leaves.size(); ++cell) {
        for (int axis = 0; axis < 3; ++axis) {
            for (int side : {-1, 1}) {
                int const id = across(leaves[cell], axis, side);
                int& face = faces_[cell][2 * axis + (side > 0)];
                if (id >= 0) {
                    face = id == empty ? -1 : id;
                    continue;
                }
                if (fans_.size() >= empty - 1) {
                    throw std::length_error("MCFLD split face index overflow");
                }
                face = -2 - static_cast<int>(fans_.size());
                auto& fan = fans_.emplace_back();
                for (int q = 0; q < 4; ++q) {
                    int const child = ((side < 0) << axis) | ((q & 1) << ((axis + 1) % 3)) |
                        ((q >> 1) << ((axis + 2) % 3));
                    fan[q] = tree_[-id + child];
                }
            }
        }
    }
}

}    // namespace mcfld
