// Independent stencil and payload checks. No locality startup is needed.
#include <array>
#include <bit>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <limits>
#include <stdexcept>
#include <vector>

#include <gtest/gtest.h>

#include "amr_checkpoint_words.hpp"
#include "amr_halo_fields.hpp"
#include "amr_partition.hpp"
#include "amr_simd.hpp"

namespace {

using amr::distributed::HaloUse;
using amr::distributed::HydroPacket;
using enum amr::distributed::HydroTrace;

template <int D>
void checkFaces(amr::Region<D> const &box) {
    amr::simd_detail::LimiterLayout<D> const layout(box);
    size_t cells = box.volume();
    for (int d = 0; d < D; ++d) cells += 2 * box.volume() / box.span(d);
    ASSERT_EQ(layout.count, cells);
    std::vector<int> hits(cells);
    forEach(box, [&](auto const &x) {
        auto const center = layout.rows.flatten(x);
        ++hits.at(center);
        for (int d = 0; d < D; ++d) {
            for (int sign : {-1, 1}) {
                auto y = x;
                y[d] += sign;
                auto const j = layout.neighbor(x, center, d, sign);
                if (box.contains(y)) {
                    EXPECT_EQ(j, size_t(layout.rows.flatten(y)));
                } else {
                    EXPECT_EQ(j, layout.face(d, y));
                    ++hits.at(j);
                }
                if (d == D - 1) {
                    EXPECT_EQ(j, size_t(center + sign));
                }
            }
        }
    });
    for (auto count : hits) EXPECT_EQ(count, 1);
}

TEST(AmrHalos, NoEdgeOrCornerHolesInLimiter) {
    checkFaces<2>({{3, 2}, {4, 3}});
    checkFaces<2>({{3, 2}, {10, 11}});
    checkFaces<3>({{1, 4, 2}, {5, 5, 7}});
    checkFaces<3>({{2, 1, 3}, {6, 4, 11}});
}

TEST(AmrHalos, CornerFreePlanRetainsEveryVolumeFace) {
    auto const layout = amr::makeLayout<3>(8, {{{0, 0, 0}}}, amr::LayoutMode::octree, 4);
    amr::ExchangePlanD<3> full(layout, 8);
    amr::ExchangePlanD<3> faces(layout, 8, amr::validateLayout(layout, 8), true, false);
    ASSERT_EQ(faces.interfaces.size(), full.interfaces.size());
    for (size_t i = 0; i < layout.size(); ++i) {
        auto const& box = layout[i].box;
        amr::simd_detail::LimiterLayout<3> const limiter(box);
        EXPECT_FALSE(full.halos[i].corners.empty());
        EXPECT_TRUE(faces.halos[i].corners.empty());
        for (int d = 0; d < 3; ++d) {
            auto const &a = full.halos[i].faces[d], &b = faces.halos[i].faces[d];
            ASSERT_EQ(a.size(), b.size());
            for (size_t j = 0; j < a.size(); ++j) {
                EXPECT_EQ(a[j].slot, b[j].slot);
                EXPECT_EQ(limiter.faceSlot(d, j, a.size() / 2), limiter.face(d, a[j].point(box.pad(1))));
                ASSERT_EQ(a[j].count, b[j].count);
                for (int c = 0; c < a[j].count; ++c) {
                    auto const lhs = full.halos[i].donor(a[j], c);
                    auto const rhs = faces.halos[i].donor(b[j], c);
                    EXPECT_EQ(lhs.patch, rhs.patch);
                    EXPECT_EQ(lhs.index, rhs.index);
                }
            }
        }
    }
}

TEST(AmrHalos, CompactGhostStorageAndIndependentCopies) {
    using Plan = amr::ExchangePlanD<3>;
    auto const layout = amr::makeLayout<3>(16, {{{0, 0, 0}}}, amr::LayoutMode::octree, 4);
    Plan const plan(layout, 16);
    auto copy = plan;
    size_t ghosts = 0, extra = 0, capacity = 0;
    for (size_t i = 0; i < layout.size(); ++i) {
        auto const& halo = plan.halos[i];
        auto& other = copy.halos[i];
        size_t children = 0;
        auto check = [&](auto const& list, auto& fresh) {
            capacity += list.capacity() * sizeof(Plan::Ghost);
            ghosts += list.size();
            for (size_t j = 0; j < list.size(); ++j) {
                auto const& g = list[j];
                children += g.count - 1;
                for (int k = 0; k < g.count; ++k) {
                    auto const saved = halo.donor(g, k);
                    auto& current = other.donor(fresh[j], k);
                    EXPECT_EQ(current.index, saved.index);
                    EXPECT_EQ(current.patch, saved.patch);
                    current = {-1, -1};
                    EXPECT_EQ(halo.donor(g, k).index, saved.index);
                }
            }
        };
        for (int d = 0; d < 3; ++d) check(halo.faces[d], other.faces[d]);
        check(halo.corners, other.corners);
        EXPECT_EQ(children, halo.extra.size());
        extra += children;
        capacity += halo.extra.capacity() * sizeof(amr::Cell) + sizeof(Plan::Halo);
    }
    EXPECT_GT(extra, 0u);
    EXPECT_EQ(sizeof(Plan::Ghost), 24u);
    std::printf("AMR ghosts=%zu bytes_per_record=%zu extra_cells=%zu halo_capacity_bytes=%zu\n",
        ghosts, sizeof(Plan::Ghost), extra, capacity);
    auto const compact = amr::distributed::partition<3, std::uint32_t>(layout, 1, 3, true);
    auto const wide = amr::distributed::partition<3>(layout, 1, 3, true);
    EXPECT_EQ((std::vector<size_t>(compact.begin(), compact.end())), wide);
}

TEST(AmrHalos, RestartWordsPreserveEndpointAndEveryHistoryBit) {
    namespace words = amr::checkpoint_words;
    for (int level : {0, 1, 13, 14}) {
        for (int i = 0; i < 32768; i += 2) {
            auto const word = words::interval(level, i, i + 2);
            ASSERT_EQ(words::level(word), level);
            ASSERT_EQ(words::lower(word), i);
            ASSERT_EQ(words::upper(word), i + 2);
        }
    }
    words::Buffer packet;
    auto const count = std::numeric_limits<std::uint64_t>::max();
    for (double x : {-0., 1. / 3., std::numeric_limits<double>::denorm_min(),
             std::numeric_limits<double>::max()}) {
        packet.clear();
        words::append(packet, x);
        words::append(packet, count);
        ASSERT_EQ(packet.size(), 4u);
        size_t i = 0;
        EXPECT_EQ(std::bit_cast<std::uint64_t>(words::take<double>(packet, i)),
            std::bit_cast<std::uint64_t>(x));
        EXPECT_EQ(words::take<std::uint64_t>(packet, i), count);
    }
}

TEST(AmrHalos, NarrowPartitionRejectsOutOfRangeOwner) {
    std::vector<amr::PatchBox<1>> layout;
    for (int i = 0; i <= 256; ++i) layout.push_back({0, amr::Region<1>(i, i + 1)});
    using amr::distributed::partition;
    EXPECT_THROW((partition<1, std::uint8_t>(layout, 0, 257, false)), std::overflow_error);
    auto const compact = partition<1, std::uint8_t>(layout, 0, 256, false);
    EXPECT_EQ(compact.back(), 255);
}

TEST(AmrHalos, EntropyUsesOnlyMeanAndWaitingParentHistory) {
    HaloUse u{.corner = HaloUse::same};
    auto const get = [&](auto trace) { return HydroPacket::select(u, trace, 1, 0, 10, 10); };
    EXPECT_TRUE(get(endpoint).energy);
    for (auto trace : {state, rkStart, rkFirst, rkSecond, limitedStart, limited, predictor}) {
        auto const p = get(trace);
        EXPECT_FALSE(p.state || p.energy || p.history || p.energyHistory || p.species);
    }
    u.merge({.corner = HaloUse::finer});
    EXPECT_TRUE(get(rkStart).save && get(rkStart).energy);
    for (auto trace : {rkFirst, rkSecond, predictor}) {
        auto const p = get(trace);
        EXPECT_TRUE(p.energyHistory);
        EXPECT_FALSE(p.state || p.history || p.speciesHistory);
    }
    EXPECT_FALSE(HydroPacket::select(u, predictor, 1, -1, 20, 10).energyHistory);
    u.merge({.interface = HaloUse::same, .volume = HaloUse::same});
    EXPECT_EQ(get(endpoint).state, 10);
    EXPECT_FALSE(get(endpoint).energy);
    EXPECT_TRUE(get(rkFirst).energyHistory);
    EXPECT_FALSE(get(rkFirst).speciesHistory);
    EXPECT_TRUE(get(predictor).species);
    EXPECT_FALSE(get(predictor).energyHistory);
}

TEST(AmrHalos, MixedRestrictionAndWaitingReceiver) {
    HaloUse u{.volume = HaloUse::coarser};
    auto const get = [&](auto trace, int start) {
        return HydroPacket::select(u, trace, 1, start, 10, 4);
    };
    EXPECT_EQ(get(state, -1).state, 4);
    EXPECT_EQ(get(rkStart, 0).state, 4);
    EXPECT_EQ(get(rkFirst, 0).history, 4);
    EXPECT_FALSE(get(rkSecond, 0).speciesHistory);
    EXPECT_FALSE(get(rkFirst, 1).history);
    EXPECT_EQ(get(endpoint, 1).state, 0);
    for (auto trace : {limitedStart, limited, predictor}) EXPECT_EQ(get(trace, 0).state, 0);
    u.merge({.interface = HaloUse::same, .volume = HaloUse::same});
    EXPECT_EQ(get(rkStart, 1).state, 4);
    EXPECT_EQ(get(rkFirst, 0).state, 4);
    EXPECT_EQ(get(limitedStart, 1).state, 10);
    EXPECT_FALSE(get(limitedStart, 0).speciesHistory);
    u.merge({.interface = HaloUse::coarser});
    EXPECT_EQ(get(rkStart, 0).state, 10);
    EXPECT_EQ(get(rkFirst, 0).history, 10);
    EXPECT_EQ(get(endpoint, 0).state, 4);
    EXPECT_TRUE(get(limitedStart, 0).speciesHistory);
    EXPECT_FALSE(get(limitedStart, 1).speciesHistory);
    EXPECT_TRUE(get(limited, 1).species);
    EXPECT_EQ(get(predictor, 2).state, 0);
    u.merge({.interface = HaloUse::finer, .volume = HaloUse::finer});
    EXPECT_EQ(get(state, -1).state, 10);
    EXPECT_EQ(get(endpoint, 1).state, 10);
}

}    // namespace
