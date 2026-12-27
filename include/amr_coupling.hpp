// Intersections of independent, validated three-dimensional leaf layouts.
// An overlap belongs to its finer patch (gas on ties). The coarser endpoint
// restricts split replies in child order, independent of message arrival.
#pragma once

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <stdexcept>
#include <tuple>
#include <utility>
#include <vector>

#include "amr_exchange.hpp"
#include "amr_ownership.hpp"
#include "amr_ratio.hpp"

namespace amr::distributed {

struct CouplingTile {
    Cell coarse;
    int finePatch;
    bool gasCoarse;
    // node lies depth subdivisions below coarse. The subtree below node
    // has levels further subdivisions, all in one fine patch.
    PointD<3> node;
    int depth, levels;

    Region<3> leaves() const {
        int const scale = refinementPower(levels);
        PointD<3> lo, hi;
        for (int d = 0; d < 3; ++d) {
            lo[d] = node[d] * scale;
            hi[d] = lo[d] + scale;
        }
        return {lo, hi};
    }

    auto donor() const { return std::tuple{gasCoarse, coarse.patch, coarse.index}; }
};

class CouplingPlan {
    using Box3 = Region<3>;
    using Point3 = PointD<3>;
    struct Block {
        int gas, light;
        Box3 roots;
    };
    struct Piece {
        CouplingTile tile;
        std::uint64_t first;
    };

    MeshStamp gas_, light_;
    int ratio_, base_, gasOffset_, lightOffset_, finest_;
    std::size_t me_;
    std::vector<Block> whole_;
    std::vector<Piece> pieces_;

    static int offset(int width, int base) {
        int n = 0;
        while (width > base && width % refinementRatio() == 0) {
            width /= refinementRatio();
            ++n;
        }
        if (width != base)
            throw std::invalid_argument("Unaligned gas and radiation base widths");
        return n;
    }

    static Box3 scale(Box3 const &box, int factor) {
        Point3 lo, hi;
        for (int d = 0; d < 3; ++d) {
            lo[d] = box.lowerBound(d) * factor;
            hi[d] = box.upperBound(d) * factor;
        }
        return {lo, hi};
    }

    static Cell address(int p, Box3 const &box, Point3 const &x) {
        return {p, int(box.flatten(x))};
    }

    // A patch face may cut a coarse cell. Descend only those cells,
    // stopping at the largest subtrees contained by this fine patch.
    void cut(Box3 const &overlap, CouplingTile tile, std::uint64_t first,
        std::uint64_t volume) {
        auto const box = tile.leaves();
        if (!box.intersects(overlap)) return;
        if (overlap.contains(box)) {
            pieces_.push_back({tile, first});
            return;
        }
        if (!tile.levels) throw std::logic_error("Nonintegral AMR intersection");
        int const children = refinementPower(3);
        volume /= children;
        auto child = tile;
        ++child.depth;
        --child.levels;
        int const stride = refinementPower(child.levels);
        auto const part = intersection(box, overlap);
        Point3 lo, hi;
        for (int d = 0; d < 3; ++d) {
            lo[d] = part.lowerBound(d) / stride;
            hi[d] = (part.upperBound(d) + stride - 1) / stride;
        }
        forEach(Box3(lo, hi), [&](Point3 const &x) {
            child.node = x;
            cut(overlap, child, first + childIndex(x) * volume, volume);
        });
    }

    // Split off the aligned interior. Its storage cost is one box, not
    // one record per cell. Boundary slabs are disjoint even at corners.
    void add(int g, int l, bool gasCoarse, Box3 const &coarse, Box3 const &overlap,
        int levels, int coarseLevel) {
        int const factor = refinementPower(levels);
        Point3 begin, end, lo, hi;
        for (int d = 0; d < 3; ++d) {
            int const a = overlap.lowerBound(d), b = overlap.upperBound(d);
            begin[d] = a / factor;
            end[d] = (b + factor - 1) / factor;
            lo[d] = (a + factor - 1) / factor;
            hi[d] = b / factor;
        }
        Box3 const inside(lo, hi), all(begin, end);
        if (!inside.empty()) whole_.push_back({g, l, inside});
        if (inside == all) return;
        auto const size = std::uint64_t(refinementPower(finest_ - coarseLevel));
        for (auto const &slab : subtract(all, inside)) {
            forEach(slab, [&](Point3 const &x) {
                auto const src = address(gasCoarse ? g : l, coarse, x);
                cut(overlap, {src, gasCoarse ? l : g, gasCoarse, x, 0, levels},
                    0, size * size * size);
            });
        }
    }

    // Each endpoint enumerates its incident pairs from its own patches.
    // The two indices can have different maximum levels and base widths.
    template <bool fromGas>
    void discover(auto const &local, auto const &other) {
        int const localOffset = fromGas ? gasOffset_ : lightOffset_;
        int const otherOffset = fromGas ? lightOffset_ : gasOffset_;
        int const toCommon = refinementPower(finest_ - otherOffset - other.maxLevel());
        for (int p = 0; p < int(local.size()); ++p) {
            if (local.owner(p) != me_) continue;
            auto const &[level, patch] = local.region(p);
            int const here = level + localOffset;
            Box3 const box = scale(patch, refinementPower(finest_ - here));
            std::uint64_t covered = 0;
            other.spatialIndex().find(int(other.size()),
                [&](Box3 const &bounds) { return box.intersects(scale(bounds, toCommon)); },
                [&](int q) {
                    auto const &[l, target] = other.region(q);
                    int const there = l + otherOffset;
                    auto const common = intersection(box, scale(target, refinementPower(finest_ - there)));
                    if (common.empty()) return false;
                    covered += common.volume();
                    if (!fromGas && other.owner(q) == me_) return false;
                    int const fine = std::max(here, there), coarse = std::min(here, there);
                    int const stride = refinementPower(finest_ - fine);
                    Point3 lo, hi;
                    for (int d = 0; d < 3; ++d) {
                        lo[d] = common.lowerBound(d) / stride;
                        hi[d] = common.upperBound(d) / stride;
                    }
                    bool const gasCoarse = fromGas ? here < there : there < here;
                    add(fromGas ? p : q, fromGas ? q : p, gasCoarse,
                        gasCoarse == fromGas ? patch : target, {lo, hi}, fine - coarse, coarse);
                    return false;
                });
            if (covered != std::uint64_t(box.volume()))
                throw std::invalid_argument("Incomplete gas-radiation overlap");
        }
    }

    static void check(auto const &mesh) {
        if (!mesh.size() || mesh.size() > std::size_t(std::numeric_limits<int>::max()) ||
            !fitsHierarchy<3>(mesh.baseWidth(), mesh.maxLevel()))
            throw std::invalid_argument("Invalid gas-radiation hierarchy");
    }

public:
    // Meshes already own validateLayout indices. Retain neither their
    // addresses nor any solution data, so an old plan can safely be tested
    // after either hierarchy has been destroyed.
    CouplingPlan(auto const &gas, MeshStamp g, auto const &light, MeshStamp l)
      : gas_(g), light_(l), ratio_(refinementRatio()),
        base_(std::min(gas.baseWidth(), light.baseWidth())), me_(rank()) {
        check(gas);
        check(light);
        if (!g.id || !l.id || g.id == l.id)
            throw std::invalid_argument("Two live AMR meshes required");
        gasOffset_ = offset(gas.baseWidth(), base_);
        lightOffset_ = offset(light.baseWidth(), base_);
        finest_ = std::max(gasOffset_ + gas.maxLevel(), lightOffset_ + light.maxLevel());
        if (!fitsHierarchy<3>(base_, finest_))
            throw std::invalid_argument("Invalid common AMR scale");
        discover<true>(gas, light);
        discover<false>(light, gas);
        std::sort(whole_.begin(), whole_.end(), [](auto const &a, auto const &b) {
            return std::tie(a.gas, a.light) < std::tie(b.gas, b.light);
        });
        std::sort(pieces_.begin(), pieces_.end(), [](auto const &a, auto const &b) {
            return std::pair{a.tile.donor(), a.first} < std::pair{b.tile.donor(), b.first};
        });
    }

    bool matches(MeshStamp g, MeshStamp l) const {
        return gas_ == g && light_ == l && ratio_ == refinementRatio();
    }
    std::size_t blocks() const { return whole_.size(); }
    std::size_t fragments() const { return pieces_.size(); }

    // Visit both ends of remote work and each purely local tile once.
    // A sender and receiver see each other's tiles in exactly the same order.
    void visit(auto const &gas, MeshStamp g, auto const &light, MeshStamp l,
        auto const &apply) const {
        if (!matches(g, l)) throw std::logic_error("Stale AMR coupling plan");
        auto const emit = [&](CouplingTile const &tile) {
            auto const src = tile.gasCoarse ? gas.owner(tile.coarse.patch) :
                                             light.owner(tile.coarse.patch);
            auto const dst = tile.gasCoarse ? light.owner(tile.finePatch) :
                                             gas.owner(tile.finePatch);
            apply(tile, src, dst);
        };
        for (auto const &[i, j, roots] : whole_) {
            auto const &a = gas.region(i);
            auto const &b = light.region(j);
            int const delta = a.level + gasOffset_ - b.level - lightOffset_;
            bool const fromGas = delta < 0;
            forEach(roots, [&](Point3 const &x) {
                auto const src = fromGas ? address(i, a.box, x) : address(j, b.box, x);
                emit({src, fromGas ? j : i, fromGas, x, 0, fromGas ? -delta : delta});
            });
        }
        for (auto const &piece : pieces_) emit(piece.tile);
    }
};

}    // namespace amr::distributed
