// Geometry for nonoverlapping active patches in level-local cell coordinates.
#pragma once

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <cstdlib>
#include <limits>
#include <numeric>
#include <stdexcept>
#include <utility>
#include <vector>

#include "box.hpp"

namespace amr {

template <int D>
using Region = Box<D, int>;

template <int D>
struct PatchBox {
    int level;
    Region<D> box;
};

template <int D>
Region<D> refine(Region<D> const& box) {
    typename Region<D>::Point lo, hi;
    auto const twice = [](int x) {
        if (x < std::numeric_limits<int>::min() / 2 || x > std::numeric_limits<int>::max() / 2) {
            throw std::overflow_error("AMR coordinate overflow");
        }
        return 2 * x;
    };
    for (int d = 0; d < D; ++d) {
        lo[d] = twice(box.lowerBound(d));
        hi[d] = twice(box.upperBound(d));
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

template <int D>
void validateLayout(std::vector<PatchBox<D>> const& patches, int baseWidth, int maxLevel) {
    static_assert(D >= 1 && D <= 3);
    constexpr int kMax = std::numeric_limits<int>::max();
    if (baseWidth <= 0 || maxLevel < 0 || maxLevel >= std::numeric_limits<int>::digits ||
        baseWidth > (kMax >> maxLevel)) {
        throw std::invalid_argument("Invalid AMR domain or maximum level");
    }
    int const width = baseWidth << maxLevel;
    // Count volume exactly even when the finest 3D domain exceeds 64 bits.
    auto const volume = [](Region<D> const& box) {
        __uint128_t cells = 1;
        for (int d = 0; d < D; ++d) {
            cells *= box.span(d);
        }
        return cells;
    };
    auto const touches = [width](Region<D> const& a, Region<D> const& b) {
        for (int d = 0; d < D; ++d) {
            if (a.upperBound(d) < b.lowerBound(d) &&
                !(a.lowerBound(d) == 0 && b.upperBound(d) == width)) {
                return false;
            }
            if (b.upperBound(d) < a.lowerBound(d) &&
                !(b.lowerBound(d) == 0 && a.upperBound(d) == width)) {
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
            !Region<D>(baseWidth << level).contains(box)) {
            throw std::invalid_argument("Invalid AMR patch bounds or level");
        }
        typename Region<D>::Point lo, hi;
        for (int d = 0; d < D; ++d) {
            lo[d] = box.lowerBound(d) << (maxLevel - level);
            hi[d] = box.upperBound(d) << (maxLevel - level);
        }
        Region<D> const current(lo, hi);
        for (size_t j = 0; j < finest.size(); ++j) {
            if (current.intersects(finest[j])) {
                throw std::invalid_argument("Overlapping AMR patches");
            }
            if (std::abs(level - patches[j].level) > 1 && touches(current, finest[j])) {
                throw std::invalid_argument("AMR patches violate periodic 2:1 balance");
            }
        }
        remaining -= volume(current);
        finest.push_back(current);
    }
    if (remaining != 0) {
        throw std::invalid_argument("Incomplete AMR domain coverage");
    }
}

namespace layout_detail {

    // Expand one axis at a time. Only run endpoints need new tags.
    inline void bufferTiles(std::vector<Region<2>::Point>& tiles, int width) {
        for (int d : {1, 0}) {
            std::ranges::sort(
                tiles, {}, [d](auto const& tile) { return std::pair{tile[1 - d], tile[d]}; });
            tiles.erase(std::unique(tiles.begin(), tiles.end()), tiles.end());
            size_t const count = tiles.size();
            for (size_t i = 0; i < count; ++i) {
                auto left = tiles[i];
                auto right = tiles[i];
                --left[d];
                ++right[d];
                if (i == 0 || tiles[i - 1] != left) {
                    if (left[d] < 0) {
                        left[d] = width - 1;
                    }
                    tiles.push_back(left);
                }
                if (i + 1 == count || tiles[i + 1] != right) {
                    if (right[d] == width) {
                        right[d] = 0;
                    }
                    tiles.push_back(right);
                }
            }
        }
    }

    // Join only complete matching edges. Prefer long runs on the unit-stride axis.
    inline void mergeAdjacent(std::vector<Region<2>>& boxes) {
        size_t before;
        do {
            before = boxes.size();
            for (int d : {1, 0}) {
                int const t = 1 - d;
                std::ranges::sort(boxes, {}, [=](auto const& box) {
                    return std::array{box.lowerBound(t), box.upperBound(t), box.lowerBound(d)};
                });
                size_t count = 0;
                for (auto const& box : boxes) {
                    if (count && boxes[count - 1].upperBound(d) == box.lowerBound(d) &&
                        boxes[count - 1].lowerBound(t) == box.lowerBound(t) &&
                        boxes[count - 1].upperBound(t) == box.upperBound(t)) {
                        boxes[count - 1] = bounding(boxes[count - 1], box);
                    } else {
                        boxes[count++] = box;
                    }
                }
                boxes.resize(count);
            }
        } while (boxes.size() < before);
    }

}    // namespace layout_detail

// tags[l] identifies level-l cells to replace with level-(l+1) cells.
inline std::vector<PatchBox<2>> makeLayout(
    int width, std::vector<std::vector<Region<2>::Point>> tags) {
    constexpr int kTile = 4;
    constexpr int kMaxWidth = 32768;
    if (width <= 0 || width % kTile || tags.size() >= std::numeric_limits<int>::digits ||
        width > (kMaxWidth >> tags.size())) {
        throw std::invalid_argument("Invalid AMR base width or finest resolution");
    }
    int const maxLevel = int(tags.size());
    std::vector<std::vector<Region<2>>> cuts(maxLevel + 1);
    for (int level = maxLevel - 1; level >= 0; --level) {
        auto& tiles = tags[level];
        int const cells = width << level;
        for (auto& tag : tiles) {
            if (!Region<2>(cells).contains(tag)) {
                throw std::invalid_argument("AMR refinement tag outside its level");
            }
            tag[0] /= kTile;
            tag[1] /= kTile;
        }
        // Nest the entire clustered fine footprint, including untagged cells it enclosed.
        for (auto const& child : cuts[level + 1]) {
            Region<2>::Point lo, hi;
            for (int d = 0; d < 2; ++d) {
                lo[d] = child.lowerBound(d) / (2 * kTile);
                hi[d] = (child.upperBound(d) + 2 * kTile - 1) / (2 * kTile);
            }
            forEach(Region<2>(lo, hi), [&](auto const& tile) { tiles.push_back(tile); });
        }
        int const tileWidth = cells / kTile;
        layout_detail::bufferTiles(tiles, tileWidth);
        cuts[level] = cluster(Region<2>(tileWidth), std::move(tiles), 0.70);
        for (auto& cut : cuts[level]) {
            cut = {{kTile * cut.lowerBound(0), kTile * cut.lowerBound(1)},
                {kTile * cut.upperBound(0), kTile * cut.upperBound(1)}};
        }
    }

    std::vector<PatchBox<2>> result;
    std::vector<Region<2>> active{Region<2>(width)};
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
