#include <algorithm>
#include <limits>
#include <stdexcept>
#include <vector>

#include <gtest/gtest.h>

#include "amr_layout.hpp"

namespace {

using amr::PatchBox;
using amr::Region;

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

}    // namespace
