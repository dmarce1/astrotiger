#include <algorithm>
#include <array>
#include <bit>
#include <cstddef>
#if __has_include(<experimental/simd>)
#include <experimental/simd>
#endif
#include <iterator>
#include <limits>
#include <numeric>
#include <sstream>
#include <stdexcept>
#include <type_traits>
#include <utility>
#include <vector>

#include <gtest/gtest.h>

#include "box.hpp"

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
    static_assert(kInner.lowerBound(0) == -1 && kInner.upperBound(1) == 8);
    static_assert(kInner.volume() == 6);
    EXPECT_EQ(kBox.strides(), (Box<2>::Point{5, 1}));
}

TEST(Box, MixedCoordinatesPreserveHalfOpenFaces) {
    constexpr int edge = 1 << 24;
    Box<1, int> const row(0, edge + 1);
    EXPECT_TRUE(row.contains(std::array{float(edge)}));
    EXPECT_FALSE((Box<1, int>(edge + 1, edge + 4).contains(std::array{float(edge)})));
    EXPECT_FALSE((Box<1, float>(0, float(edge)).contains(row)));
    EXPECT_FALSE((Box<1, int>(edge + 1, edge + 4).contains(Box<1, float>(edge, edge + 2))));
    EXPECT_TRUE((Box<1, int>(-edge - 1, 0).contains(std::array{-float(edge)})));
    EXPECT_TRUE((Box<1, int>(-2, -1).contains(std::array{-1.5f})));
    constexpr float nan = std::numeric_limits<float>::quiet_NaN();
    EXPECT_FALSE(row.contains(std::array{nan}));
    EXPECT_FALSE(row.contains(Box<1, float>(nan, 1)));
    EXPECT_FALSE(row.contains(Box<1, float>(0, nan)));
    EXPECT_FALSE((Box<1, float>(nan, 1).contains(std::array{0.f})));
    EXPECT_FALSE(row.contains(std::array{std::numeric_limits<float>::infinity()}));
    if constexpr (std::numeric_limits<size_t>::digits == 64) {
        size_t const high = std::numeric_limits<size_t>::max();
        EXPECT_TRUE((Box<1, size_t>(0, high).contains(std::array{0x1p63})));
        EXPECT_FALSE((Box<1, size_t>(0, high).contains(Box<1, double>(0, 0x1p64))));
        EXPECT_TRUE((Box<1, double>(0, 0x1p64).contains(std::array{high})));
    }
}

TEST(Box, WideAxisTransformsOnlyRequireRepresentableResults) {
    using Limit = std::numeric_limits<std::ptrdiff_t>;
    constexpr auto low = Limit::min();
    Box<1> const row(low, 0);
    EXPECT_EQ(row.shrink(0), row);
    EXPECT_EQ(row.shrink(1), Box<1>(low + 1, -1));
    EXPECT_EQ(row.packCompress<2>(0), Box<1>(Limit::max() / 2 + 1));
    EXPECT_THROW(row.packCompress<1>(0), std::overflow_error);
    EXPECT_THROW(row.shrink({-1, 0}), std::overflow_error);
    Box<2> const wide{{low, low}, {0, 1}};
    EXPECT_EQ(wide.longestDimension(), 1);
    auto const parts = wide.decompose(2);
    ASSERT_EQ(parts.size(), 2u);
    EXPECT_EQ(bounding(parts[0], parts[1]), wide);
    EXPECT_FALSE(parts[0].intersects(parts[1]));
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

TEST(Box, DecompositionUsesAllAvailableCellsBeforeCreatingEmptyPieces) {
    constexpr Box<2> box{{-1, 4}, {2, 7}};
    for (size_t count = 1; count <= 10; ++count) {
        auto const parts = box.decompose(count);
        ASSERT_EQ(parts.size(), count);
        size_t nonempty = 0;
        size_t volume = 0;
        for (size_t i = 0; i < count; ++i) {
            volume += parts[i].volume();
            nonempty += !parts[i].empty();
            for (size_t j = 0; j < i; ++j) {
                EXPECT_FALSE(parts[i].intersects(parts[j]));
            }
        }
        EXPECT_EQ(volume, 9u);
        EXPECT_EQ(nonempty, std::min(count, size_t(9)));
    }
}

TEST(Box, DecompositionDoesNotRequireVolumeToFitInCoordinateType) {
    Box<2, unsigned char> const box{{33, 16}};
    auto const parts = box.decompose(2);
    ASSERT_EQ(parts.size(), 2u);
    EXPECT_EQ(parts[0].span(0), 16);
    EXPECT_EQ(parts[1].span(0), 17);
    auto const large = Box<3, int>(2048).decompose(2);
    ASSERT_EQ(large.size(), 2u);
    EXPECT_EQ(large[0].span(0), 1024);
}

TEST(Box, LinearOffsetsAreIndependentOfCoordinateWidth) {
    constexpr Box<2, unsigned char> box{{33, 16}};
    std::array<int, 33 * 16> data, transposed{};
    std::iota(data.begin(), data.end(), 1);
    box.copyWithReversedAxes(data.begin(), data.end(), transposed.begin());
    EXPECT_EQ(box.volume(), data.size());
    EXPECT_EQ(box.flatten({32, 15}), data.size() - 1);
    for (int i = 0; i < 33; ++i) {
        for (int j = 0; j < 16; ++j) {
            ASSERT_EQ(transposed[i + 33 * j], data[16 * i + j]);
        }
    }
    Box<3, signed char> const cube(16);
    EXPECT_EQ(cube.strides()[0], 256);
    EXPECT_EQ(cube.flatten({15, 15, 15}), 4095);
    EXPECT_THROW(cube.collapse<2>(0), std::overflow_error);
    constexpr Box<1, signed char> row(-120, 120);
    EXPECT_EQ(row.span(0), 240);
    EXPECT_EQ(row.flatten({119}), 239);
    EXPECT_THROW(row.packCompress<1>(0), std::overflow_error);
    EXPECT_EQ(row.packCompress<2>(0).volume(), 120);
    Box<3, int> const large(2048);
    EXPECT_EQ(large.volume(), 8589934592LL);
    EXPECT_EQ(large.flatten({2047, 2047, 2047}), 8589934591LL);
}

TEST(Box, ShrinkingAnAxisHandlesOversizedAndSignedHalos) {
    EXPECT_EQ(Box<1>(0, 4).shrink({4, -2}), Box<1>(4, 6));
    constexpr Box<2, size_t> box{{1, 4}};
    EXPECT_TRUE(box.shrink(2).empty());
    EXPECT_TRUE(box.shrink(0, {0, 2}).empty());
    EXPECT_TRUE(box.shrink({0, 5}).empty());
    EXPECT_EQ(box.shrink(1, {1, 2}).volume(), 1u);
}

TEST(Box, AxisReversalReadsSinglePassIteratorsOnce) {
    std::istringstream input("1 2 3 4");
    std::array<int, 4> result{};
    Box<2>(2).copyWithReversedAxes(std::istream_iterator<int>(input), {}, result.begin());
    EXPECT_EQ(result, (std::array{1, 3, 2, 4}));
}

TEST(Box, EmptyVolumeDoesNotMultiplyOversizedSpans) {
    constexpr int lo = std::numeric_limits<int>::min(), hi = std::numeric_limits<int>::max();
    constexpr Box<3, int> box{{lo, lo, 0}, {hi, hi, 0}};
    static_assert(box.volume() == 0);
    EXPECT_TRUE(box.empty());
}

TEST(Box, EmptyReshapesIgnoreUnrepresentableSpans) {
    constexpr auto low = std::numeric_limits<std::ptrdiff_t>::min();
    constexpr Box<3> box{{7, low, 1}, {9, 0, 1}};
    EXPECT_EQ(box.strides(), (Box<3>::Extents{0, 0, 1}));
    EXPECT_EQ(box.collapse<2>(1), (Box<2>{{7, 0}, {9, 0}}));
    EXPECT_EQ(box.transpose(1, 2).collapse<2>(1), (Box<2>{{7, 0}, {9, 0}}));
    EXPECT_THROW(box.collapse<2>(0), std::overflow_error);

    int value = 7;
    box.copyWithReversedAxes(&value, &value, &value);
    EXPECT_THROW(box.copyWithReversedAxes(&value, &value + 1, &value), std::invalid_argument);
    std::istringstream empty, extra("8");
    using Input = std::istream_iterator<int>;
    box.copyWithReversedAxes(Input(empty), {}, &value);
    EXPECT_THROW(box.copyWithReversedAxes(Input(extra), {}, &value), std::invalid_argument);
    EXPECT_EQ(value, 7);
}

TEST(Box, OversizedCopyRejectsSinglePassInputBeforeWriting) {
    constexpr Box<2> box{{std::numeric_limits<std::ptrdiff_t>::max(), 2}};
    std::istringstream input("8");
    int value = 7;
    EXPECT_THROW(box.copyWithReversedAxes(std::istream_iterator<int>(input), {}, &value),
        std::overflow_error);
    EXPECT_EQ(value, 7);
}

TEST(Box, LinearOffsetChecksTheProductAndFinalSum) {
    auto const check = []<typename T>() {
        constexpr T high = std::numeric_limits<T>::max(), half = high / 2 + 1;
        constexpr Box<2, T> rows{{high, 2}}, wide{{3, half + 1}};
        EXPECT_EQ(rows.flatten({half - 1, 1}), high);
        EXPECT_THROW(rows.flatten({half, 0}), std::overflow_error);
        EXPECT_EQ(wide.flatten({1, half - 2}), high);
        EXPECT_THROW(wide.flatten({1, half - 1}), std::overflow_error);
    };
    check.template operator()<std::ptrdiff_t>();
    check.template operator()<std::size_t>();
    using Limit = std::numeric_limits<std::ptrdiff_t>;
    constexpr Box<1> line(Limit::min(), 1);
    EXPECT_EQ(line.flatten({-1}), Limit::max());
    EXPECT_THROW(line.flatten({0}), std::overflow_error);
    constexpr Box<2> plane{{0, Limit::min()}, {2, 1}};
    EXPECT_EQ(plane.flatten({0, -1}), Limit::max());
    EXPECT_THROW(plane.flatten({1, Limit::min()}), std::overflow_error);
}

TEST(Box, TraversalDoesNotNeedARepresentableLinearSpan) {
    using Limit = std::numeric_limits<std::ptrdiff_t>;
    constexpr Box<1> a(Limit::min(), 1), b(-2, Limit::max());
    struct Stop {};
    auto const pair = [](auto const& x, auto const& y) {
        EXPECT_EQ(x[0], Limit::min());
        EXPECT_EQ(y[0], -2);
        throw Stop{};
    };
    EXPECT_THROW(forEach(a, b, pair), Stop);
    EXPECT_THROW(forEach(a, Box<1>(Limit::min(), 0), pair), std::invalid_argument);
    auto const pack = []<int width>(auto const& first) {
        EXPECT_EQ(width, 4);
        EXPECT_EQ(first[0], Limit::min());
        throw Stop{};
    };
    EXPECT_THROW(forEachSimd<4>(a, pack), Stop);
    Box<2> const empty{{0, Limit::min()}, {0, 1}};
    forEach(empty, empty, [](auto, auto) { FAIL(); });
}

TEST(Box, IntegralSpanMustFitTheOffsetType) {
    using Limit = std::numeric_limits<std::ptrdiff_t>;
    constexpr Box<1> row(Limit::min(), 0);
    EXPECT_THROW(row.span(0), std::overflow_error);
    EXPECT_THROW(row.volume(), std::overflow_error);
    static_assert(Box<1>(Limit::min(), -1).span(0) == Limit::max());
    static_assert(Box<1>(0, Limit::min()).span(0) == 0);
}

TEST(Box, OversizedVolumeAndStridesCannotWrap) {
    constexpr auto half = std::numeric_limits<std::ptrdiff_t>::max() / 2 + 1;
    constexpr Box<3> large{{1, half, 2}};
    EXPECT_THROW(large.volume(), std::overflow_error);
    EXPECT_THROW(large.strides(), std::overflow_error);
    constexpr Box<2, size_t> wide{{size_t(half) * 2, 2}};
    EXPECT_THROW(wide.volume(), std::overflow_error);
    constexpr Box<2> fits{{half - 1, 2}};
    static_assert(fits.volume() == std::numeric_limits<std::ptrdiff_t>::max() - 1);
    static_assert(fits.strides()[0] == 2);
}

TEST(Box, AxisReversalRequiresExactlyOneValuePerCell) {
    Box<2> const box(2);
    std::array<int, 5> input{1, 2, 3, 4, 5};
    std::array<int, 4> output{};
    EXPECT_THROW(box.copyWithReversedAxes(input.begin(), input.begin() + 3, output.begin()),
        std::invalid_argument);
    EXPECT_THROW(box.copyWithReversedAxes(input.begin(), input.end(), output.begin()),
        std::invalid_argument);
    EXPECT_EQ(output, (std::array<int, 4>{}));
    for (auto data : {"1 2 3", "1 2 3 4 5"}) {
        std::istringstream stream(data);
        EXPECT_THROW(box.copyWithReversedAxes(std::istream_iterator<int>(stream), {}, output.begin()),
            std::invalid_argument);
    }
}

TEST(Box, BoundChangesRejectUnrepresentableCoordinates) {
    using Interval = Box<1, int>;
    constexpr int lo = std::numeric_limits<int>::min();
    constexpr int hi = std::numeric_limits<int>::max();
    constexpr Interval left(lo, lo + 3), right(hi - 3, hi);
    EXPECT_THROW(left.pad(1), std::overflow_error);
    EXPECT_THROW(right.pad(0, 1), std::overflow_error);
    EXPECT_THROW(left.shift(0, -1), std::overflow_error);
    EXPECT_THROW(right.shift({1}), std::overflow_error);
    EXPECT_THROW(right.shrink({0, -1}), std::overflow_error);
    EXPECT_THROW(right.slice(0, hi), std::overflow_error);
    EXPECT_THROW((Box<1, unsigned>(0, 3).pad(1)), std::overflow_error);
    EXPECT_THROW((Box<1, signed char>(126, 127).shift(0, 1)), std::overflow_error);
    static_assert(Interval(lo, 3).pad({lo, 0}) == Interval(0, 3));
    static_assert(left.shift(0, hi) == Interval(-1, 2));
    static_assert(right.shrink(4).empty());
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
    static_assert(kPoint.strides().empty() && kPoint.flatten({}) == 0);
    int const input = 42;
    int output = 0;
    kPoint.copyWithReversedAxes(&input, &input + 1, &output);
    EXPECT_EQ(output, input);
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
    int points = 0;
    forEachSimd<T>(Box<0>{}, [&]<typename V>(auto const&) {
        static_assert(std::is_same_v<V, T>);
        ++points;
    });
    EXPECT_EQ(points, 1);
    for (int length = 0; length <= 2 * kWidth + 1; ++length) {
        Box<2, int> const box{{3, -2}, {6, length - 2}};
        std::vector<T> data(box.volume() + 2, -1);
        forEachSimd<T>(box, [&]<typename V>(auto const& index) {
            int const remaining = box.upperBound(1) - index.back();
            auto* p = data.data() + 1 + box.flatten(index);
            if constexpr (std::is_same_v<T, V>) {
                EXPECT_TRUE(kWidth == 1 || remaining < kWidth);
                *p += T(2);
            } else {
                static_assert(std::is_same_v<V, Native>);
                ASSERT_GE(remaining, kWidth);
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
