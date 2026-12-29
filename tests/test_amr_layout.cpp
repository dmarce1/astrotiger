#include <algorithm>
#include <array>
#include <limits>
#include <map>
#include <stdexcept>
#include <vector>

#include <gtest/gtest.h>

#include "amr_exchange.hpp"
#include "amr_layout.hpp"
#include "options.hpp"

namespace {

using amr::LayoutMode;
using amr::PatchBox;
using amr::PointD;
using amr::Region;

TEST(AmrLayout, ChildIndicesRoundTripAcrossTheOrigin) {
    for (int const x : {std::numeric_limits<int>::min() + 1, -3, -2, -1, 0, 1, 2, 3}) {
        std::array const point{x, -1, 2};
        EXPECT_EQ(amr::childPoint(amr::parent(point), amr::childIndex(point)), point);
    }
}

TEST(AmrLayout, OversizedPatchRejectedBeforeHaloAllocation) {
    for (int const width : {2048, 1 << 21}) {
        std::vector<PatchBox<3>> const layout{{0, Region<3>(width)}};
        EXPECT_THROW((amr::ExchangePlanD<3>(layout, width)), std::overflow_error);
    }
}

TEST(AmrLayout, InvalidLookupCannotWrapOntoAnActivePatch) {
    std::vector<PatchBox<2>> const layout{{2, Region<2>(8)}};
    auto const index = amr::validateLayout(layout, 2);
    EXPECT_THROW(index.locate(layout, 0, {1 << 30, 0}), std::logic_error);
    EXPECT_THROW(index.locate(layout, -1, {0, 0}), std::logic_error);
    EXPECT_THROW(index.locate(layout, 32, {0, 0}), std::logic_error);
    EXPECT_EQ(index.locate(layout, 3, {15, 15}), 0);
    // A saved tree cannot be traversed with a larger, regridded patch count.
    auto const tree = amr::validateLayout(amr::makeLayout<2>(24, {}, LayoutMode::octree, 8), 24);
    auto const other = amr::makeLayout<2>(24, {}, LayoutMode::octree, 6);
    EXPECT_THROW(tree.locate(other, 0, {0, 0}), std::logic_error);
}

TEST(AmrLayout, SubtractionCoversEachRemainingCellOnce) {
    Region<3> const base{{-2, 1, 3}, {4, 6, 8}};
    for (auto const& cut : {Region<3>{{-1, 2, 4}, {3, 5, 7}}, Region<3>{{0, 0, 4}, {6, 9, 7}},
             base.shift(0, 6), base.pad(2), Region<3>{}}) {
        auto const parts = amr::subtract(base, cut);
        EXPECT_LE(parts.size(), 6u);
        for (auto const& part : parts) {
            EXPECT_TRUE(base.contains(part));
            EXPECT_FALSE(part.empty());
        }
        forEach(base, [&](auto const& cell) {
            auto const count = std::count_if(
                parts.begin(), parts.end(), [&](auto const& part) { return part.contains(cell); });
            EXPECT_EQ(count, cut.contains(cell) ? 0 : 1);
        });
    }
    EXPECT_TRUE(amr::subtract(Region<3>{}, base).empty());
    EXPECT_EQ(amr::refine(base), (Region<3>{{-4, 2, 6}, {8, 12, 16}}));
    EXPECT_THROW(amr::refine(Region<1>(std::numeric_limits<int>::max())), std::overflow_error);
}

TEST(AmrLayout, ClusterCountsDistinctInteriorTagsAndSplitsAtGaps) {
    Region<2> const domain{{0, 0}, {6, 3}};
    std::vector<Region<2>> const expected{{{0, 0}, {2, 2}}, {{4, 1}, {6, 3}}};
    std::vector<Region<2>::Point> tags{{-1, 0}, {6, 1}, {3, 3}};
    EXPECT_TRUE(amr::cluster(domain, tags, 0.8).empty());
    for (auto const& patch : expected) {
        forEach(patch, [&](auto const& cell) { tags.insert(tags.end(), 3, cell); });
    }
    EXPECT_EQ(amr::cluster(domain, tags, 0.8), expected);
    EXPECT_EQ(amr::cluster(domain, tags, 0.4), (std::vector{domain}));
    EXPECT_THROW(amr::cluster(domain, tags, 0.0), std::invalid_argument);
    EXPECT_THROW(amr::cluster(domain, tags, 1.1), std::invalid_argument);
}

TEST(AmrLayout, ClusterSeparatesDenseSignaturesAndSparseCoordinates) {
    Region<2> const domain{{0, 0}, {6, 4}};
    std::vector<Region<2>::Point> tags;
    forEach(domain, [&](auto const& cell) {
        if (cell[1] < 2 || cell[0] == 2 || cell[0] == 3) {
            tags.push_back(cell);
        }
    });
    auto const patches = amr::cluster(domain, tags, 1.0);
    forEach(domain, [&](auto const& cell) {
        auto const count = std::count_if(patches.begin(), patches.end(),
            [&](auto const& patch) { return patch.contains(cell); });
        EXPECT_EQ(count, std::count(tags.begin(), tags.end(), cell));
    });
    Region<1> const line(1000000000);
    EXPECT_EQ(amr::cluster(line, {{1}, {999999999}}, 0.8).size(), 2u);
}

TEST(AmrLayout, CoverageUsesActiveCellsAcrossLevels) {
    std::vector<PatchBox<2>> patches{
        {0, {{0, 0}, {2, 4}}}, {1, {{4, 0}, {8, 3}}}, {1, {{4, 3}, {8, 8}}}};
    EXPECT_NO_THROW(amr::validateLayout(patches, 4, 2));
    // Equal total volume, but a hole and an overlap.
    patches.back().box = patches.back().box.shift(1, -1);
    EXPECT_THROW(amr::validateLayout(patches, 4, 2), std::invalid_argument);
    patches.pop_back();
    EXPECT_THROW(amr::validateLayout(patches, 4, 2), std::invalid_argument);
    patches.back().box = {{4, 0}, {9, 8}};
    EXPECT_THROW(amr::validateLayout(patches, 4, 2), std::invalid_argument);
}

TEST(AmrLayout, BalanceIncludesPeriodicFacesAndCorners) {
    std::vector<PatchBox<1>> const strip{{0, {0, 1}}, {1, {2, 6}}, {2, {12, 16}}};
    EXPECT_THROW(amr::validateLayout(strip, 4, 2), std::invalid_argument);
    // The two extreme patches meet only at the doubly periodic corner.
    std::vector<PatchBox<2>> patches{{0, Region<2>(1)}, {1, {{0, 2}, {2, 8}}},
        {1, {{2, 0}, {6, 8}}}, {1, {{6, 0}, {8, 6}}}, {2, Region<2>(12, 16)}};
    EXPECT_THROW(amr::validateLayout(patches, 4, 2), std::invalid_argument);
    patches.back() = {1, Region<2>(6, 8)};
    EXPECT_NO_THROW(amr::validateLayout(patches, 4, 2));
}

TEST(AmrLayout, BoundsAreCheckedBeforeShifts) {
    std::vector<PatchBox<3>> patches{{0, Region<3>(1)}};
    EXPECT_NO_THROW(amr::validateLayout(patches, 1, 30));
    EXPECT_THROW(amr::validateLayout(patches, 2, 30), std::invalid_argument);
    EXPECT_THROW(amr::validateLayout(patches, 1, 32), std::invalid_argument);
    EXPECT_THROW(amr::validateLayout(patches, 1, -1), std::invalid_argument);
    EXPECT_THROW(amr::validateLayout(patches, 0, 0), std::invalid_argument);
    for (int level : {-1, 3}) {
        patches.front().level = level;
        EXPECT_THROW(amr::validateLayout(patches, 1, 2), std::invalid_argument);
    }
}

TEST(AmrLayout, EmptyAndFullLevelsRespectResolutionLimits) {
    auto const base = amr::makeLayout(32, {{}, {}});
    ASSERT_EQ(base.size(), 1u);
    EXPECT_EQ(base.front().level, 0);
    EXPECT_EQ(base.front().box, Region<2>(32));
    auto const full = amr::makeLayout(4, {{}, {{0, 0}}});
    ASSERT_EQ(full.size(), 1u);
    EXPECT_EQ(full.front().level, 2);
    EXPECT_EQ(full.front().box, Region<2>(16));
    EXPECT_THROW(amr::makeLayout(6, {}), std::invalid_argument);
    EXPECT_THROW(amr::makeLayout(32768, {{}}), std::invalid_argument);
    EXPECT_THROW(amr::makeLayout(16, {{{16, 1}}}), std::invalid_argument);
}

TEST(AmrLayout, SparseTagAtMaximumResolutionReplacesOneBufferedTile) {
    auto const patches = amr::makeLayout(16384, {{{8192, 4096}, {8192, 4096}, {8195, 4099}}});
    EXPECT_NO_THROW(amr::validateLayout(patches, 16384, 1));
    ASSERT_EQ(patches.size(), 5u);
    EXPECT_EQ(patches.back().level, 1);
    EXPECT_EQ(patches.back().box, (Region<2>{{16376, 8184}, {16400, 8208}}));
}

TEST(AmrLayout, RepeatedTileRunsPreserveOrderAndValidateEveryCell) {
    for (auto mode : {LayoutMode::patch, LayoutMode::octree}) {
        std::vector<PointD<2>> tags;
        for (auto p : {PointD<2>{0, 0}, PointD<2>{16, 12}, PointD<2>{0, 0}}) {
            for (int i = 0; i < 32; ++i)
                tags.push_back({p[0] + i % 4, p[1] + i / 4 % 4});
        }
        auto const expected = amr::makeLayout(32, {{{0, 0}, {16, 12}}}, mode);
        auto const actual = amr::makeLayout(32, {tags}, mode);
        ASSERT_EQ(actual.size(), expected.size());
        for (size_t i = 0; i < expected.size(); ++i) {
            EXPECT_EQ(actual[i].level, expected[i].level);
            EXPECT_EQ(actual[i].box, expected[i].box);
        }
        // Division would round -1 into the preceding tile.
        tags.back()[1] = -1;
        EXPECT_THROW(amr::makeLayout(32, {tags}, mode), std::invalid_argument);
    }
}

TEST(AmrLayout, PeriodicBufferWrapsAcrossBothSeams) {
    auto const patches = amr::makeLayout(64, {{{0, 0}}});
    EXPECT_NO_THROW(amr::validateLayout(patches, 64, 1));
    forEach(Region<2>(64), [&](auto const& cell) {
        bool const buffered = (cell[0] < 8 || cell[0] >= 60) && (cell[1] < 8 || cell[1] >= 60);
        auto const coarse = std::any_of(patches.begin(), patches.end(),
            [&](auto const& patch) { return patch.level == 0 && patch.box.contains(cell); });
        EXPECT_EQ(coarse, !buffered);
    });
}

TEST(AmrLayout, FineTagsForceNestedCoverageWithoutParentTags) {
    auto const patches = amr::makeLayout(32, {{}, {}, {{0, 0}, {8, 8}, {12, 4}, {67, 76}}});
    EXPECT_NO_THROW(amr::validateLayout(patches, 32, 3));
    auto const levelAt = [&](int x, int y) {
        for (auto const& [level, box] : patches) {
            if (box.contains({x >> (3 - level), y >> (3 - level)})) {
                return level;
            }
        }
        return -1;
    };
    EXPECT_EQ(levelAt(0, 0), 3);
    EXPECT_EQ(levelAt(255, 255), 3);
    EXPECT_EQ(levelAt(134, 152), 3);
    for (auto const& [level, box] : patches) {
        for (int d = 0; d < 2; ++d) {
            EXPECT_EQ(box.lowerBound(d) % 4, 0);
            EXPECT_EQ(box.upperBound(d) % 4, 0);
        }
        if (level >= 2) {
            // Probe a whole parent cell outside every fine edge and corner.
            int const scale = 1 << (3 - level);
            forEach(box.pad(2), [&](auto const& cell) {
                if (!box.contains(cell)) {
                    EXPECT_GE(levelAt((cell[0] * scale + 256) % 256, (cell[1] * scale + 256) % 256),
                        level - 1);
                }
            });
        }
    }
}

TEST(AmrLayout, RectangularPatchesNestThreeDimensionalPeriodicTags) {
    auto const layout = amr::makeLayout<3>(32, {{}, {{0, 0, 0}, {31, 28, 32}}});
    auto const index = amr::validateLayout(layout, 32, 2);
    auto const level = [&](PointD<3> x) { return layout[index.locate(layout, 2, x)].level; };
    EXPECT_EQ(level({0, 0, 0}), 2);
    EXPECT_EQ(level({127, 127, 127}), 2);
    EXPECT_EQ(level({62, 56, 64}), 2);
    EXPECT_EQ(level({8, 119, 1}), 1);
    auto const single = amr::makeLayout<3>(48, {{{24, 24, 24}, {28, 25, 24}}});
    ASSERT_NO_THROW(amr::validateLayout(single, 48, 1));
    EXPECT_EQ(single.back().box, (Region<3>{{40, 40, 40}, {72, 64, 64}}));
}

TEST(AmrLayout, OctreeSplitsWholeBlocksAndCoarsensSiblings) {
    auto const mode = LayoutMode::octree;
    auto const leaves = amr::makeLayout<3>(16, {{{9, 3, 2}, {8, 0, 1}}}, mode, 8);
    ASSERT_NO_THROW(amr::validateLayout(leaves, 16, 1));
    ASSERT_EQ(leaves.size(), 7u + 8u);
    int children = 0;
    for (auto const& [level, box] : leaves) {
        EXPECT_EQ(box.span(), Region<3>(8).span());
        for (int d = 0; d < 3; ++d) {
            EXPECT_EQ(box.lowerBound(d) % 8, 0);
        }
        if (level) {
            EXPECT_TRUE((Region<3>{{16, 0, 0}, {32, 16, 16}}.contains(box)));
            ++children;
        }
    }
    EXPECT_EQ(children, 8);
    auto const coarse = amr::makeLayout<3>(16, {{}}, mode, 8);
    ASSERT_EQ(coarse.size(), 8u);
    for (auto const& [level, box] : coarse) {
        EXPECT_EQ(level, 0);
        EXPECT_EQ(box.span(), Region<3>(8).span());
    }
    EXPECT_EQ(amr::makeLayout<2>(8, {{{1, 5}}}, mode).size(), 7u);
    EXPECT_THROW(amr::makeLayout<3>(8, {}, mode, 0), std::invalid_argument);
    EXPECT_THROW(amr::makeLayout<3>(12, {}, mode, 3), std::invalid_argument);
    EXPECT_THROW(amr::makeLayout<3>(12, {}, mode, 8), std::invalid_argument);
    EXPECT_THROW(amr::makeLayout<3>(8, {{{0, 0, -1}}}, mode), std::invalid_argument);
}

TEST(AmrLayout, OctreeNestsTheEntireGhostWhenOneCellSpansSeveralBlocks) {
    struct RestoreRatio {
        int const old = globalOptions.amr.ratio;
        ~RestoreRatio() { globalOptions.amr.ratio = old; }
    } const restore;
    for (int const r : {3, 4, 5}) {
        globalOptions.amr.ratio = r;
        // Split the second block of a parent, first in the interior and
        // then across a periodic seam. A ghost extends r fine cells.
        for (int const x : {2 * r + 2, 2, 8 * r - 4}) {
            SCOPED_TRACE(r);
            SCOPED_TRACE(x);
            auto const layout = amr::makeLayout<2>(8, {{}, {{x, x}}}, LayoutMode::octree, 2);
            ASSERT_NO_THROW(amr::validateLayout(layout, 8, 2));
            EXPECT_NO_THROW((amr::ExchangePlanD<2>(layout, 8)));
        }
    }
}

TEST(AmrLayout, OctreeBalancePropagatesAcrossPeriodicEdgesAndCorners) {
    auto const layout = amr::makeLayout<3>(16, {{}, {{0, 0, 0}}}, LayoutMode::octree);
    auto const index = amr::validateLayout(layout, 16, 2);
    // Eight roots touch the split level-1 block, including across seams.
    EXPECT_EQ(layout.size(), 64u + 7u * (8 + 1));
    auto const level = [&](PointD<3> x) { return layout[index.locate(layout, 2, x)].level; };
    EXPECT_EQ(level({0, 0, 0}), 2);
    EXPECT_EQ(level({63, 0, 0}), 1);
    EXPECT_EQ(level({0, 63, 63}), 1);
    EXPECT_EQ(level({63, 63, 63}), 1);
    EXPECT_EQ(level({16, 0, 0}), 0);
    EXPECT_EQ(level({32, 32, 32}), 0);
    auto const deep =
        amr::makeLayout<3>(12, {{}, {}, {{47, 33, 9}, {8, 0, 4}}}, LayoutMode::octree);
    EXPECT_NO_THROW(amr::validateLayout(deep, 12, 3));
}

TEST(AmrLayout, IndexTracksMixedLevelsAndRejectsGapsWithOverlaps) {
    auto layout = amr::makeLayout<3>(64, {{}, {{0, 17, 28}, {51, 119, 60}}}, LayoutMode::octree);
    std::reverse(layout.begin(), layout.end());
    ASSERT_GT(layout.size(), 4096u);
    auto const index = amr::validateLayout(layout, 64, 2);
    for (int p = 0; p < int(layout.size()); ++p) {
        auto const& [level, box] = layout[p];
        PointD<3> x;
        for (int d = 0; d < 3; ++d) {
            x[d] = (box.upperBound(d) << (2 - level)) - 1;
        }
        ASSERT_EQ(index.locate(layout, 2, x), p);
        ASSERT_EQ(index.locate(layout, level, box.center()), p);
    }
    EXPECT_THROW(index.locate(layout, 2, {256, 0, 0}), std::logic_error);
    layout.back() = layout[layout.size() - 2];
    EXPECT_THROW(amr::validateLayout(layout, 64, 2), std::invalid_argument);
    // A periodic 2:1 violation straddling separate index subtrees.
    std::vector<PatchBox<1>> strip{{0, {0, 1}}, {2, {60, 64}}};
    for (int i = 1; i < 15; ++i) {
        strip.push_back({1, {2 * i, 2 * i + 2}});
    }
    EXPECT_THROW(amr::validateLayout(strip, 16, 2), std::invalid_argument);
}

template <int D>
void checkExchange(std::vector<PatchBox<D>> const& layout, int width) {
    using Plan = amr::ExchangePlanD<D>;
    using Point = PointD<D>;
    Plan const plan(layout, width, amr::validateLayout(layout, width));
    ASSERT_EQ(plan.halos.size(), layout.size());
    int fineGhosts = 0, coarseGhosts = 0;
    for (size_t p = 0; p < layout.size(); ++p) {
        auto const& [level, box] = layout[p];
        int const cells = width << level;
        auto const padded = box.pad(1);
        std::vector<int> visits(padded.volume());
        auto const check = [&](auto const& g, int axis) {
            auto x = g.point(padded);
            ASSERT_TRUE(padded.contains(x));
            ASSERT_EQ(g.slot, padded.flatten(x));
            ++visits[g.slot];
            int outside = 0;
            for (int d = 0; d < D; ++d) {
                if (x[d] < box.lowerBound(d) || x[d] >= box.upperBound(d)) {
                    ++outside;
                    if (axis >= 0) {
                        EXPECT_EQ(d, axis);
                    }
                }
                x[d] = (x[d] + cells) % cells;
            }
            EXPECT_TRUE(axis < 0 ? outside >= 2 : outside == 1);
            int const delta = layout.at(g.first.patch).level - level;
            fineGhosts += delta > 0;
            coarseGhosts += delta < 0;
            ASSERT_EQ(g.count, delta > 0 ? 1 << D : 1);
            EXPECT_EQ(g.child, delta < 0 ? amr::childIndex(x) : -1);
            for (int c = 0; c < g.count; ++c) {
                auto const [q, i] = plan.halos[p].donor(g, c);
                auto const& source = layout.at(q);
                EXPECT_EQ(source.level, level + delta);
                Point const y = delta > 0 ? amr::childPoint(x, c) : delta < 0 ? amr::parent(x) : x;
                EXPECT_TRUE(source.box.contains(y));
                EXPECT_EQ(source.box.flatten(y), i);
            }
        };
        for (int d = 0; d < D; ++d) {
            for (auto const& g : plan.halos[p].faces[d]) {
                check(g, d);
            }
        }
        for (auto const& g : plan.halos[p].corners) {
            check(g, -1);
        }
        forEach(padded,
            [&](Point const& x) { EXPECT_EQ(visits[padded.flatten(x)], box.contains(x) ? 0 : 1); });
    }
    EXPECT_GT(fineGhosts, 0);
    EXPECT_GT(coarseGhosts, 0);

    auto const position = [&](amr::Cell c) {
        auto const& box = layout.at(c.patch).box;
        Point x;
        for (int d = 0; d < D; ++d) {
            x[d] = box.lowerBound(d) + c.index / box.strides()[d] % box.span(d);
        }
        return x;
    };
    // Each cell on a patch boundary has either one complete face or all
    // tangential quadrants. Check both orientations and the periodic seams.
    constexpr int full = (1 << (1 << (D - 1))) - 1;
    std::map<std::array<int, 4>, int> masks;
    std::array<int, D> leftCoarse{}, rightCoarse{};
    for (auto const& face : plan.interfaces) {
        int const d = face.axis;
        int const l = layout.at(face.left.patch).level;
        int const r = layout.at(face.right.patch).level;
        auto const a = position(face.left);
        auto const b = position(face.right);
        int half = 0, bit = 0;
        for (int j = 0; j < D; ++j) {
            int const lhs = (a[j] + (j == d)) % (width << l);
            if (j == d) {
                EXPECT_EQ(lhs << (r > l), b[j] << (l > r));
            } else {
                EXPECT_EQ(lhs >> (l > r), b[j] >> (r > l));
                half |= (((l > r ? a : b)[j]) & 1) << bit++;
            }
        }
        ASSERT_EQ(face.half, l == r ? -1 : half);
        leftCoarse[d] += l < r;
        rightCoarse[d] += r < l;
        auto const record = [&](amr::Cell cell, int sign, bool coarse) {
            int& mask = masks[{cell.patch, cell.index, d, sign}];
            int const part = coarse ? 1 << half : full;
            EXPECT_EQ(mask & part, 0);
            mask |= part;
        };
        record(face.left, 1, l < r);
        record(face.right, -1, r < l);
    }
    for (int d = 0; d < D; ++d) {
        EXPECT_GT(leftCoarse[d], 0);
        EXPECT_GT(rightCoarse[d], 0);
        for (int p = 0; p < int(layout.size()); ++p) {
            auto const& box = layout[p].box;
            for (int sign : {-1, 1}) {
                int const edge = sign < 0 ? box.lowerBound(d) : box.upperBound(d) - 1;
                forEach(box.slice(d, edge), [&](Point const& x) {
                    std::array const key{p, int(box.flatten(x)), d, sign};
                    EXPECT_EQ(masks[key], full);
                    masks.erase(key);
                });
            }
        }
    }
    EXPECT_TRUE(masks.empty());
}

TEST(AmrLayout, ExchangeCoversFullVolumesAndEachMortarExactlyOnce) {
    checkExchange(amr::makeLayout<2>(8, {{{4, 1}}}, LayoutMode::octree), 8);
    checkExchange(amr::makeLayout<3>(8, {{{2, 5, 1}}}, LayoutMode::octree), 8);
    std::vector<PatchBox<3>> split{{1, Region<3>(4)}};
    for (auto const& box : amr::subtract(Region<3>(4), Region<3>(2))) {
        split.push_back({0, box});
    }
    // Split a sibling family across unequal patches at an odd fine coordinate.
    auto const [lhs, rhs] = split.front().box.split(1, 1);
    split.front().box = lhs;
    split.push_back({1, rhs});
    ASSERT_NO_THROW(amr::validateLayout(split, 4, 1));
    checkExchange(split, 4);
}

}    // namespace
