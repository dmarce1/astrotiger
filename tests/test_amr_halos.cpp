// Independent stencil and payload checks. No locality startup is needed.
#include <array>
#include <cstddef>
#include <vector>

#include <gtest/gtest.h>

#include "amr_halo_fields.hpp"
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
                if (d == D - 1) EXPECT_EQ(j, size_t(center + sign));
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
        EXPECT_FALSE(full.halos[i].corners.empty());
        EXPECT_TRUE(faces.halos[i].corners.empty());
        for (int d = 0; d < 3; ++d) {
            auto const &a = full.halos[i].faces[d], &b = faces.halos[i].faces[d];
            ASSERT_EQ(a.size(), b.size());
            for (size_t j = 0; j < a.size(); ++j) {
                EXPECT_EQ(a[j].point, b[j].point);
                ASSERT_EQ(a[j].count, b[j].count);
                for (int c = 0; c < a[j].count; ++c) {
                    EXPECT_EQ(a[j].donors[c].patch, b[j].donors[c].patch);
                    EXPECT_EQ(a[j].donors[c].index, b[j].donors[c].index);
                }
            }
        }
    }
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
