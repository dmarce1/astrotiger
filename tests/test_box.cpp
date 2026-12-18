#include <algorithm>
#include <array>
#include <bit>
#include <cstddef>
#if __has_include(<experimental/simd>)
#include <experimental/simd>
#endif
#include <stdexcept>
#include <type_traits>
#include <utility>
#include <vector>

#include <gtest/gtest.h>

#include "box.hpp"
#include "multi_index.hpp"

namespace {

TEST(Box, HalfOpenBoundsAndRowMajorOffsets) {
    constexpr Box<2> kBox{{-2, 4}, {2, 9}};
    static_assert(kBox.kDimensionCount == 2);
    static_assert(kBox.span() == Box<2>::Point{4, 5});
    static_assert(kBox.volume() == 20 && kBox.flatten({1, 8}) == 19);
    static_assert(kBox.contains({-2, 4}) && !kBox.contains({2, 9}));
    static_assert(kBox.contains(std::array<size_t, 2>{0, 5}));
    static_assert(kBox.contains(Box<2, size_t>{{0, 4}, {2, 8}}));
    static_assert(!kBox.contains(std::array<double, 2>{1.5, 9.0}));
    constexpr Box<2> kInner{{-1, 5}, {1, 8}};
    static_assert(kBox.contains(kInner) && kBox.contains(kBox));
    constexpr LiteralBox<2> kOuterBounds = kBox;
    constexpr LiteralBox<2> kInnerBounds = kInner;
    static_assert(std::is_aggregate_v<LiteralBox<2>>);
    static_assert(std::is_convertible_v<LiteralBox<2>, Box<2>>);
    static_assert(Box(kOuterBounds) == kBox);
    static_assert(kInnerBounds.lower[0] == -1 && kInnerBounds.upper[1] == 8);
    constexpr auto kMap = createMultiIndexMap<kOuterBounds, kInnerBounds>();
    static_assert(kMap.size() == 6 && kMap[0] == 6 && kMap[5] == 13);
    static_assert(sizeof(kMap[0]) == sizeof(Box<2>::Point));
    auto index = MultiIndex<kOuterBounds, kInnerBounds>::begin();
    for (auto const& expected : kMap) {
        EXPECT_EQ(index++, expected);
    }
    EXPECT_EQ(index, (MultiIndex<kOuterBounds, kInnerBounds>::end()));
}

TEST(Box, SplitAndIntersectionUseHalfOpenFaces) {
    constexpr Box<2> kBox{{-3, 5}, {2, 8}};
    constexpr auto kParts = kBox.split(kBox.longestDimension());
    static_assert(kBox.center() == Box<2>::Point{-1, 6});
    static_assert(kParts.first.upperBound(0) == -1 && kParts.second.lowerBound(0) == -1);
    static_assert(!kParts.first.intersects(kParts.second));
    static_assert(bounding(kParts.first, kParts.second) == kBox);
    static_assert(intersection(kBox, kBox.shift(0, 2)).volume() == 9);
    static_assert(bounding(Box<2>{}, kBox) == kBox);
    constexpr Box<2> kStrip{{1, 8}};
    static_assert(kStrip.volume() == 8 && kStrip.lowerBound(1) == 0);
    auto const parts = kStrip.decompose(4);
    ASSERT_EQ(parts.size(), 4u);
    for (size_t i = 0; i < parts.size(); ++i) {
        EXPECT_EQ(parts[i].volume(), 2);
        EXPECT_EQ(parts[i].lowerBound(1), 2 * i);
    }
    EXPECT_THROW(kBox.decompose(0), std::invalid_argument);
}

TEST(Box, PaddingAndReshaping) {
    constexpr Box<3> kBox{{-2, 0, 3}, {1, 4, 8}};
    static_assert(kBox.pad(2).shrink(2) == kBox);
    static_assert(kBox.pad(1, {3, 2}).shrink(1, {3, 2}) == kBox);
    static_assert(kBox.shift({2, -1, 3}) == Box<3>{{0, -1, 6}, {3, 3, 11}});
    static_assert(kBox.transpose(0, 2) == Box<3>{{3, 0, -2}, {8, 4, 1}});
    static_assert(kBox.slice(1) == Box<2>{{-2, 3}, {1, 8}});
    static_assert(kBox.slice(1, 2).volume() == 15);
    constexpr auto kFlat = kBox.collapse<2>(1);
    static_assert(kFlat == Box<2>{{-2, 0}, {1, 20}});
    static_assert(kFlat.prolong(1, kBox.slice(0)) == kBox);
    static_assert(kBox.packCompress<4>(2).span(2) == 2);
    EXPECT_EQ(kFlat.volume(), kBox.volume());
}

TEST(Box, ForwardReverseAndPairedTraversal) {
    constexpr Box<2, int> kBox{{-1, 3}, {1, 6}};
    std::array<int, 6> values{};
    int n = 0;
    forEach(kBox, [&](auto const& i) { values[n++] = 10 * i[0] + i[1]; });
    EXPECT_EQ(values, (std::array{-7, -6, -5, 3, 4, 5}));
    revForEach(kBox, [&](auto const& i) { EXPECT_EQ(values[--n], 10 * i[0] + i[1]); });
    EXPECT_EQ(n, 0);
    forEach(kBox, kBox.shift({5, -4}), [&](auto const& a, auto const& b) {
        EXPECT_EQ(b, (std::array{a[0] + 5, a[1] - 4}));
        ++n;
    });
    EXPECT_EQ(n, 6);
    EXPECT_THROW(forEach(kBox, kBox.transpose(0, 1), [](auto, auto) {}), std::invalid_argument);
}

TEST(Box, EmptyAxesAndPoint) {
    int visits = 0;
    for (auto const& box : {Box<2>{{1, 0}, {1, 8}}, Box<2>{{-1, 8}, {2, 3}}}) {
        EXPECT_TRUE(box.empty());
        EXPECT_EQ(box.volume(), 0);
        forEach(box, [&](auto const&) { ++visits; });
        revForEach(box, [&](auto const&) { ++visits; });
        forEachSimd<8>(box, [&]<int>(auto const&) { ++visits; });
    }
    EXPECT_EQ(visits, 0);
    constexpr Box<0> kPoint{};
    static_assert(kPoint.volume() == 1 && !kPoint.empty());
    constexpr LiteralBox<0> kBounds = kPoint;
    using Index = MultiIndex<kBounds>;
    auto point = Index::begin();
    EXPECT_NE(point, Index::end());
    EXPECT_EQ(++point, Index::end());
    forEach(kPoint, [&](auto const&) { ++visits; });
    revForEach(kPoint, [&](auto const&) { ++visits; });
    forEachSimd<8>(kPoint, [&]<int width>(auto const&) { visits += width; });
    EXPECT_EQ(visits, 3);
}

constexpr auto widthsAtCompileTime() {
    constexpr Box<1> kRow(-5, 10);
    std::array<int, 4> widths{};
    size_t n = 0;
    forEachSimd<8>(kRow, [&]<int width>(auto const&) { widths[n++] = width; });
    int cells = 0;
    forEach(kRow, [&](auto const&) { ++cells; });
    return std::pair{widths, cells};
}
static_assert(widthsAtCompileTime() == std::pair{std::array{8, 4, 2, 1}, 15});

TEST(Box, PacksNeverCrossRows) {
    for (int length = 0; length <= 33; ++length) {
        Box<3, int> const box{{-1, 3, -7}, {1, 6, -7 + length}};
        int offset = 0;
        forEachSimd<8>(box, [&]<int width>(auto const& index) {
            auto const remaining = unsigned(box.upperBound(2) - index.back());
            EXPECT_EQ(width, std::bit_floor(std::min(8u, remaining)));
            EXPECT_EQ(box.flatten(index), offset);
            offset += width;
        });
        EXPECT_EQ(offset, 6 * length);
    }
}

#if __has_include(<experimental/simd>)
template <typename T>
void checkNativePacks() {
    namespace simd = std::experimental;
    using Native = simd::native_simd<T>;
    constexpr int kWidth = Native::size();
    for (int length = 1; length <= 2 * kWidth + 1; ++length) {
        Box<2, int> const box{{3, -2}, {6, length - 2}};
        std::vector<T> data(box.volume() + 2, -1);
        forEachSimd<T>(box, [&]<typename V>(auto const& index) {
            auto const remaining = unsigned(box.upperBound(1) - index.back());
            auto const width = std::bit_floor(std::min(unsigned(kWidth), remaining));
            auto* p = data.data() + 1 + box.flatten(index);
            if constexpr (std::is_same_v<T, V>) {
                EXPECT_EQ(width, 1u);
                *p += T(2);
            } else {
                static_assert(V::size() > 1);
                EXPECT_EQ(width, V::size());
                if constexpr (V::size() == kWidth) {
                    static_assert(std::is_same_v<V, Native>);
                }
                V const values(p, simd::element_aligned);
                (values + T(2)).copy_to(p, simd::element_aligned);
            }
        });
        EXPECT_EQ(data.front(), -1);
        EXPECT_EQ(data.back(), -1);
        for (int i = 1; i <= box.volume(); ++i) {
            EXPECT_EQ(data[i], 1);
        }
    }
}

TEST(Box, NativeFloatAndDoublePacksTouchEachCellOnce) {
    checkNativePacks<float>();
    checkNativePacks<double>();
}
#endif

}    // namespace
