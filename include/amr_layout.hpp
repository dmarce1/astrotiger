// Geometry for nonoverlapping active patches in level-local cell coordinates.
#pragma once

#include <algorithm>
#include <array>
#include <bit>
#include <cstddef>
#include <cstdint>
#include <cstdlib>
#include <limits>
#include <numeric>
#include <stdexcept>
#include <utility>
#include <vector>

#include "amr_ratio.hpp"
#include "box.hpp"

namespace amr {

template <int D>
using Region = Box<D, int>;

template <int D>
using PointD = typename Region<D>::Point;
using Point = PointD<2>;

enum class LayoutMode { patch, octree };

// Both ends of an axis are either connected or physical. The model may use
// different data at each physical end (e.g. a wall opposite an inflow).
template <int D>
struct Topology {
    static_assert(D >= 1 && D <= 3);
    std::array<bool, D> physical{};

    // Map a one-layer neighbor into the domain. A physical exterior has
    // no adjacent tile or patch and must be handled by the caller.
    constexpr bool neighbor(int d, int& x, int width) const {
        if (x >= 0 && x < width) {
            return true;
        }
        if (physical[d]) {
            return false;
        }
        x = x < 0 ? width - 1 : 0;
        return true;
    }
};

template <int D>
struct PatchBox {
    int level;
    Region<D> box;
};

template <int D>
Region<D> refine(Region<D> const& box) {
    typename Region<D>::Point lo, hi;
    auto const scaleCoordinate = [](int x) {
        if (x < std::numeric_limits<int>::min() / refinementRatio() ||
            x > std::numeric_limits<int>::max() / refinementRatio()) {
            throw std::overflow_error("AMR coordinate overflow");
        }
        return refinementRatio() * x;
    };
    for (int d = 0; d < D; ++d) {
        lo[d] = scaleCoordinate(box.lowerBound(d));
        hi[d] = scaleCoordinate(box.upperBound(d));
    }
    return {lo, hi};
}

// Peel off at most two slabs per axis, leaving the intersection in the middle.
template <int D>
std::vector<Region<D>> subtract(Region<D> const& base, Region<D> const& cut) {
    if (base.empty()) {
        return {};
    }
    auto const overlap = intersection(base, cut);
    if (overlap.empty()) {
        return {base};
    }
    std::vector<Region<D>> result;
    auto middle = base;
    for (int d = 0; d < D; ++d) {
        auto const [left, rest] = middle.split(d, overlap.lowerBound(d));
        auto const [inside, right] = rest.split(d, overlap.upperBound(d));
        if (!left.empty()) {
            result.push_back(left);
        }
        if (!right.empty()) {
            result.push_back(right);
        }
        middle = inside;
    }
    return result;
}

// Berger–Rigoutsos signatures. Reuse one histogram and partition the tags in place.
template <int D>
std::vector<Region<D>> cluster(
    Region<D> const& domain, std::vector<typename Region<D>::Point> tags, double efficiency) {
    if (!(efficiency > 0 && efficiency <= 1)) {
        throw std::invalid_argument("AMR clustering efficiency must be in (0, 1]");
    }
    std::erase_if(tags, [&](auto const& tag) { return !domain.contains(tag); });
    std::sort(tags.begin(), tags.end());
    tags.erase(std::unique(tags.begin(), tags.end()), tags.end());
    std::vector<Region<D>> result;
    std::vector<int64_t> signature;
    auto const divide = [&](auto const& self, auto first, auto last) -> void {
        auto lo = *first;
        auto hi = lo;
        for (auto it = first; it != last; ++it) {
            for (int d = 0; d < D; ++d) {
                lo[d] = std::min(lo[d], (*it)[d]);
                hi[d] = std::max(hi[d], (*it)[d] + 1);
            }
        }
        auto const span = [&](int d) { return int64_t(hi[d]) - lo[d]; };
        double volume = 1;
        int axis = 0;
        for (int d = 0; d < D; ++d) {
            volume *= span(d);
            if (span(d) > span(axis)) {
                axis = d;
            }
        }
        if (last - first >= efficiency * volume) {
            result.emplace_back(lo, hi);
            return;
        }

        int split = std::midpoint(lo[axis], hi[axis]);
        if (span(axis) > last - first) {
            // A gap is guaranteed. Avoid a domain-sized histogram for sparse tags.
            std::sort(
                first, last, [axis](auto const& a, auto const& b) { return a[axis] < b[axis]; });
            auto imbalance = last - first;
            for (auto it = first + 1; it != last; ++it) {
                auto const width = int64_t((*it)[axis]) - (*(it - 1))[axis];
                auto const difference = std::abs((last - it) - (it - first));
                if (width > 1 && difference < imbalance) {
                    imbalance = difference;
                    split = (*it)[axis];
                }
            }
        } else {
            // Prefer an empty slice, then the strongest inflection, then bisection.
            int64_t nearest = std::numeric_limits<int64_t>::max();
            int64_t strongest = 0;
            for (int d = 0; d < D; ++d) {
                signature.assign(span(d), 0);
                for (auto it = first; it != last; ++it) {
                    ++signature[int64_t((*it)[d]) - lo[d]];
                }
                int64_t previous = 0;
                for (int64_t i = 1; i + 1 < span(d); ++i) {
                    auto const distance = std::abs(2 * i + 1 - span(d));
                    auto const curvature = signature[i - 1] - 2 * signature[i] + signature[i + 1];
                    auto const jump = std::abs(curvature - previous);
                    if (signature[i] == 0 && distance < nearest) {
                        nearest = distance;
                        axis = d;
                        split = int(lo[d] + i);
                    } else if (nearest == std::numeric_limits<int64_t>::max() && jump > strongest &&
                        ((previous < 0 && curvature > 0) || (previous > 0 && curvature < 0))) {
                        strongest = jump;
                        axis = d;
                        split = int(lo[d] + i);
                    }
                    previous = curvature;
                }
            }
        }
        auto const mid =
            std::partition(first, last, [=](auto const& tag) { return tag[axis] < split; });
        self(self, first, mid);
        self(self, mid, last);
    };
    if (!tags.empty()) {
        divide(divide, tags.begin(), tags.end());
    }
    return result;
}

// A median split of patch centres keeps this hierarchy shallow, including
// on a mixture of patch sizes. Only the permutation and one bounding box
// per node survive construction. No table is proportional to grid volume.
template <int D>
class LayoutIndex {
    static constexpr int kLeaf = 8;
    int finest_ = 0;
    Topology<D> topology_{};
    std::vector<int> order_;
    std::vector<Region<D>> bounds_;

    void build(std::vector<Region<D>> const& boxes, size_t node, int first, int last) {
        auto& bound = bounds_[node];
        auto lo = boxes[order_[first]].center();
        auto hi = lo;
        for (int j = first; j < last; ++j) {
            auto const& box = boxes[order_[j]];
            bound = bounding(bound, box);
            auto const center = box.center();
            for (int d = 0; d < D; ++d) {
                lo[d] = std::min(lo[d], center[d]);
                hi[d] = std::max(hi[d], center[d]);
            }
        }
        if (2 * node + 1 < bounds_.size()) {
            int const d = Region<D>(lo, hi).longestDimension();
            int const mid = std::midpoint(first, last);
            std::nth_element(order_.begin() + first, order_.begin() + mid, order_.begin() + last,
                [&](int i, int j) { return boxes[i].center()[d] < boxes[j].center()[d]; });
            build(boxes, 2 * node + 1, first, mid);
            build(boxes, 2 * node + 2, mid, last);
        }
    }

    static PointD<D> convert(PointD<D> x, int delta) {
        if (delta > 0) {
            int const scale = refinementPower(delta);
            for (int& i : x) i *= scale;
        } else if (delta < 0) {
            int const scale = refinementPower(-delta);
            for (int& i : x) i = i < 0 ? -1 - ((-1 - i) / scale) : i / scale;
        }
        return x;
    }

public:
    LayoutIndex() = default;

    Topology<D> topology() const {
        return topology_;
    }

    LayoutIndex(std::vector<Region<D>> const& boxes, int finest, Topology<D> topology = {})
      : finest_(finest)
      , topology_(topology) {
        if (finest < 0 || finest >= std::numeric_limits<int>::digits) {
            throw std::invalid_argument("Invalid finest AMR level");
        }
        if (boxes.size() > kLeaf) {
            order_.resize(boxes.size());
            std::iota(order_.begin(), order_.end(), 0);
            size_t const leaves = std::bit_ceil((boxes.size() + kLeaf - 1) / kLeaf);
            bounds_.resize(2 * leaves - 1);
            build(boxes, 0, 0, int(boxes.size()));
        }
    }

    // Return the first accepted patch index or -1. Small layouts use no tree.
    int find(int count, auto const& overlaps, auto const& accept) const {
        if (order_.empty()) {
            for (int p = 0; p < count; ++p) {
                if (accept(p)) {
                    return p;
                }
            }
            return -1;
        }
        if (size_t(count) != order_.size()) {
            throw std::invalid_argument("AMR patch count differs from the spatial index");
        }
        auto const visit = [&](auto const& self, size_t node, int first, int last) -> int {
            if (!overlaps(bounds_[node])) {
                return -1;
            }
            if (2 * node + 1 < bounds_.size()) {
                int const mid = std::midpoint(first, last);
                int const p = self(self, 2 * node + 1, first, mid);
                return p >= 0 ? p : self(self, 2 * node + 2, mid, last);
            }
            for (int j = first; j < last; ++j) {
                if (accept(order_[j])) {
                    return order_[j];
                }
            }
            return -1;
        };
        return visit(visit, 0, 0, count);
    }

    // Locate the lower corner of a requested volume in the active leaves.
    int locate(std::vector<PatchBox<D>> const& layout, int level, PointD<D> x) const {
        if (level < 0 || level >= std::numeric_limits<int>::digits) {
            throw std::invalid_argument("Invalid AMR lookup level");
        }
        // A finer query is legitimate during restriction. For coarser
        // queries, reject coordinates that would wrap into the domain.
        if (level < finest_) {
            int const limit = std::numeric_limits<int>::max() / refinementPower(finest_ - level);
            for (int i : x) {
                if (i < 0 || i > limit) {
                    throw std::out_of_range("AMR lookup outside representable domain");
                }
            }
        }
        auto const key = convert(x, finest_ - level);
        int const patch = find(
            int(layout.size()), [&](auto const& box) { return box.contains(key); },
            [&](int p) {
                auto const& [l, box] = layout[p];
                return box.contains(convert(x, l - level));
            });
        if (patch < 0) {
            throw std::logic_error("Missing AMR cell");
        }
        return patch;
    }
};

namespace layout_detail {

    // A 3D product can exceed ptrdiff_t before it can be range checked.
    template <int D>
    constexpr __uint128_t volume(Region<D> const& box) {
        __uint128_t cells = 1;
        for (int d = 0; d < D; ++d) {
            cells *= box.span(d);
        }
        return cells;
    }

    template <int D>
    void checkPatchSize(Region<D> const& box) {
        if (volume(box) > std::numeric_limits<int>::max()) {
            throw std::overflow_error("AMR patch exceeds cell index range");
        }
    }

}    // namespace layout_detail

template <int D>
LayoutIndex<D> validateLayout(
    std::vector<PatchBox<D>> const& patches, int baseWidth, int maxLevel, Topology<D> topology = {}) {
    static_assert(D >= 1 && D <= 3);
    constexpr int kMax = std::numeric_limits<int>::max();
    if (patches.size() > kMax || baseWidth <= 0 || maxLevel < 0 ||
        !fitsHierarchy<D>(baseWidth, maxLevel, kMax)) {
        throw std::invalid_argument("Invalid AMR domain or maximum level");
    }
    int const width = baseWidth * refinementPower(maxLevel);
    // Count volume exactly even when the finest 3D domain exceeds 64 bits.
    using layout_detail::volume;
    auto const touches = [width, topology](Region<D> const& a, Region<D> const& b) {
        for (int d = 0; d < D; ++d) {
            if (a.upperBound(d) < b.lowerBound(d) &&
                (topology.physical[d] || a.lowerBound(d) != 0 || b.upperBound(d) != width)) {
                return false;
            }
            if (b.upperBound(d) < a.lowerBound(d) &&
                (topology.physical[d] || b.lowerBound(d) != 0 || a.upperBound(d) != width)) {
                return false;
            }
        }
        return true;
    };
    auto remaining = volume(Region<D>(width));
    std::vector<Region<D>> finest;
    finest.reserve(patches.size());
    for (auto const& [level, box] : patches) {
        if (level < 0 || level > maxLevel || box.empty() ||
            !Region<D>(baseWidth * refinementPower(level)).contains(box)) {
            throw std::invalid_argument("Invalid AMR patch bounds or level");
        }
        typename Region<D>::Point lo, hi;
        for (int d = 0; d < D; ++d) {
            lo[d] = box.lowerBound(d) * refinementPower(maxLevel - level);
            hi[d] = box.upperBound(d) * refinementPower(maxLevel - level);
        }
        remaining -= volume(finest.emplace_back(lo, hi));
    }
    LayoutIndex<D> index(finest, maxLevel, topology);
    for (int i = 0; i < int(finest.size()); ++i) {
        auto const& current = finest[i];
        auto const near = [&](auto const& box) { return touches(current, box); };
        index.find(int(finest.size()), near, [&](int j) {
            if (j < i) {
                if (current.intersects(finest[j])) {
                    throw std::invalid_argument("Overlapping AMR patches");
                }
                if (std::abs(patches[i].level - patches[j].level) > 1 && near(finest[j])) {
                    throw std::invalid_argument("AMR patches violate one-level balance");
                }
            }
            return false;
        });
    }
    if (remaining != 0) {
        throw std::invalid_argument("Incomplete AMR domain coverage");
    }
    return index;
}

template <int D>
LayoutIndex<D> validateLayout(
    std::vector<PatchBox<D>> const& patches, int baseWidth, Topology<D> topology = {}) {
    int maxLevel = 0;
    for (auto const& patch : patches) {
        maxLevel = std::max(maxLevel, patch.level);
    }
    return validateLayout(patches, baseWidth, maxLevel, topology);
}

namespace layout_detail {

    // Expand one axis at a time. Only run endpoints need new tags.
    template <int D>
    void bufferTiles(std::vector<PointD<D>>& tiles, int width, Topology<D> topology) {
        for (int d = D - 1; d >= 0; --d) {
            std::ranges::sort(tiles, {}, [d](auto tile) {
                std::swap(tile[d], tile[D - 1]);
                return tile;
            });
            tiles.erase(std::unique(tiles.begin(), tiles.end()), tiles.end());
            size_t const count = tiles.size();
            for (size_t i = 0; i < count; ++i) {
                auto left = tiles[i];
                auto right = tiles[i];
                --left[d];
                ++right[d];
                if ((i == 0 || tiles[i - 1] != left) && topology.neighbor(d, left[d], width)) {
                    tiles.push_back(left);
                }
                if ((i + 1 == count || tiles[i + 1] != right) &&
                    topology.neighbor(d, right[d], width)) {
                    tiles.push_back(right);
                }
            }
        }
    }

    // Join only complete matching faces. Prefer long runs on the unit-stride axis.
    template <int D>
    void mergeAdjacent(std::vector<Region<D>>& boxes) {
        size_t before;
        do {
            before = boxes.size();
            for (int d = D - 1; d >= 0; --d) {
                auto const transverse = [d](auto const& box) {
                    std::array<int, 2 * (D - 1)> key;
                    int i = 0;
                    for (int a = 0; a < D; ++a) {
                        if (a != d) {
                            key[i++] = box.lowerBound(a);
                            key[i++] = box.upperBound(a);
                        }
                    }
                    return key;
                };
                std::ranges::sort(boxes, {},
                    [&](auto const& box) { return std::pair{transverse(box), box.lowerBound(d)}; });
                size_t count = 0;
                for (auto const& box : boxes) {
                    if (count && boxes[count - 1].upperBound(d) == box.lowerBound(d) &&
                        transverse(boxes[count - 1]) == transverse(box)) {
                        boxes[count - 1] = bounding(boxes[count - 1], box);
                    } else {
                        boxes[count++] = box;
                    }
                }
                boxes.resize(count);
            }
        } while (boxes.size() < before);
    }

    // A coarse ghost must be covered by one complete level of children.
    // Project the split block plus one coarse cell onto neighboring parents.
    // Rebuilding the split set implicitly coarsens each unmarked sibling family.
    template <int D>
    std::vector<PatchBox<D>> tree(
        int width, int blockSize, std::vector<std::vector<PointD<D>>>& split, Topology<D> topology) {
        int const roots = width / blockSize;
        int const levels = int(split.size());
        int const r = refinementRatio();
        int const halo = 1 + (r - 1) / blockSize;
        auto const children = Region<D>(r);
        auto const rootGrid = Region<D>(roots);
        auto leaves = rootGrid.volume();
        for (int level = levels - 1; level >= 0; --level) {
            auto& blocks = split[level];
            std::ranges::sort(blocks);
            blocks.erase(std::unique(blocks.begin(), blocks.end()), blocks.end());
            leaves += (refinementPower(D) - 1) * blocks.size();
            if (!level) {
                break;
            }
            int const n = roots * refinementPower(level - 1);
            for (auto const& block : blocks) {
                PointD<D> lo, hi;
                for (int d = 0; d < D; ++d) {
                    lo[d] = block[d] < halo ? -1 : (block[d] - halo) / r;
                    hi[d] = (block[d] + halo) / r + 1;
                }
                forEach(Region<D>(lo, hi), [&](auto parent) {
                    for (int d = 0; d < D; ++d) {
                        if (!topology.neighbor(d, parent[d], n)) {
                            return;
                        }
                    }
                    split[level - 1].push_back(parent);
                });
            }
        }

        // Emit only leaves, in level order. Each split has exactly r^D
        // children with the same number of cells per axis as the parent.
        if (leaves > std::numeric_limits<int>::max()) {
            throw std::overflow_error("Too many AMR blocks");
        }
        std::vector<PatchBox<D>> result;
        result.reserve(leaves);
        for (int level = 0; level <= levels; ++level) {
            auto const emit = [&](auto block) {
                if (level < levels &&
                    std::binary_search(split[level].begin(), split[level].end(), block)) {
                    return;
                }
                for (int& x : block) {
                    x *= blockSize;
                }
                result.push_back({level, Region<D>(blockSize).shift(block)});
            };
            if (!level) {
                forEach(rootGrid, emit);
            } else {
                for (auto parent : split[level - 1]) {
                    for (int& x : parent) {
                        x *= r;
                    }
                    forEach(children.shift(parent), emit);
                }
            }
        }
        return result;
    }

}    // namespace layout_detail

// tags[l] identifies level-l cells to replace with level-(l+1) cells.
// Patch mode clusters buffered tiles (four cells by default). Octree mode splits entire
// fixed-size blocks into r^D children without merging adjacent leaves.
template <int D = 2>
std::vector<PatchBox<D>> makeLayout(int width, std::vector<std::vector<PointD<D>>> tags,
    LayoutMode mode = LayoutMode::patch, int blockSize = 4, Topology<D> topology = {}) {
    static_assert(D >= 1 && D <= 3);
    constexpr int kMaxWidth = 32768;
    int const tileSize = blockSize;
    if (width <= 0 || tileSize < 2 || tileSize % 2 || width % tileSize ||
        tags.size() >= std::numeric_limits<int>::digits || !fitsHierarchy<D>(width, int(tags.size()), kMaxWidth)) {
        throw std::invalid_argument("Invalid AMR base width, block size or finest resolution");
    }
    int const maxLevel = int(tags.size());
    for (int level = 0; level < maxLevel; ++level) {
        auto& cells = tags[level];
        auto const coarsen = [&](auto& tag) {
            if (!Region<D>(width * refinementPower(level)).contains(tag)) {
                throw std::invalid_argument("AMR refinement tag outside its level");
            }
            for (int& x : tag) {
                x /= tileSize;
            }
        };
        // Face traversal often tags several cells on the same tile in succession.
        // Keep short lists simple. The downstream sort still handles scattered repeats.
        if (cells.size() < 64) {
            for (auto& tag : cells) {
                coarsen(tag);
            }
            continue;
        }
        size_t kept = 0;
        for (auto tag : cells) {
            coarsen(tag);
            if (!kept || tag != cells[kept - 1]) {
                cells[kept++] = tag;
            }
        }
        cells.resize(kept);
    }
    if (mode == LayoutMode::octree) {
        return layout_detail::tree<D>(width, blockSize, tags, topology);
    }

    std::vector<std::vector<Region<D>>> cuts(maxLevel + 1);
    for (int level = maxLevel - 1; level >= 0; --level) {
        auto& tiles = tags[level];
        // Nest the entire clustered fine footprint, including untagged cells it enclosed.
        for (auto const& child : cuts[level + 1]) {
            PointD<D> lo, hi;
            for (int d = 0; d < D; ++d) {
                lo[d] = child.lowerBound(d) / (refinementRatio() * tileSize);
                hi[d] = (child.upperBound(d) + refinementRatio() * tileSize - 1) / (refinementRatio() * tileSize);
            }
            forEach(Region<D>(lo, hi), [&](auto const& tile) { tiles.push_back(tile); });
        }
        int const tileWidth = (width * refinementPower(level)) / tileSize;
        layout_detail::bufferTiles<D>(tiles, tileWidth, topology);
        cuts[level] = cluster(Region<D>(tileWidth), std::move(tiles), 0.70);
        for (auto& cut : cuts[level]) {
            PointD<D> lo, hi;
            for (int d = 0; d < D; ++d) {
                lo[d] = tileSize * cut.lowerBound(d);
                hi[d] = tileSize * cut.upperBound(d);
            }
            cut = {lo, hi};
        }
    }

    std::vector<PatchBox<D>> result;
    std::vector<Region<D>> active{Region<D>(width)};
    for (int level = 0; level <= maxLevel; ++level) {
        for (auto const& cut : cuts[level]) {
            // The new pieces are already disjoint from this cut.
            for (size_t i = active.size(); i > 0; --i) {
                if (active[i - 1].intersects(cut)) {
                    auto const pieces = subtract(active[i - 1], cut);
                    active[i - 1] = active.back();
                    active.pop_back();
                    active.insert(active.end(), pieces.begin(), pieces.end());
                }
            }
        }
        layout_detail::mergeAdjacent(active);
        for (auto const& box : active) {
            result.push_back({level, box});
        }
        active.clear();
        for (auto const& cut : cuts[level]) {
            active.push_back(refine(cut));
        }
    }
    return result;
}

}    // namespace amr
