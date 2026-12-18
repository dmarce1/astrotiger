// Check modal indexing, tensor strides, permutations and arithmetic.
#include <array>
#include <cstddef>
#include <experimental/simd>
#include <sstream>
#include <type_traits>
#include <valarray>

#include <gtest/gtest.h>

#include "box.hpp"
#include "matrix.hpp"
#include "simd.hpp"
#include "tri_index.hpp"
#include "util.hpp"

TEST(TriIndex, EnumerationAndOffsetsFollowGradedLexicographicOrder) {
    using Index = TriIndex<4, 3>;
    auto index = Index::begin();
    int offset = 0;
    for (int degree = 0; degree < 4; ++degree) {
        EXPECT_EQ(index, Index::begin(degree));
        for (int x = 0; x <= degree; ++x) {
            for (int y = 0; y <= degree - x; ++y) {
                Index const expected({x, y, degree - x - y});
                EXPECT_EQ(int(expected), offset++);
                EXPECT_EQ(index++, expected);
            }
        }
        EXPECT_EQ(index, Index::end(degree));
    }
    EXPECT_EQ(offset, Index::count());
    EXPECT_EQ(index, Index::end());
    EXPECT_EQ(int(index), offset);
}

TEST(TriIndex, DegreeMapsMatchTheFullMap) {
    constexpr auto kAll = createTriIndexMap<3, 4>();
    constexpr auto kConstant = createTriIndexMap<3, 4, 0>();
    constexpr auto kQuadratic = createTriIndexMap<3, 4, 2>();
    static_assert(kAll.size() == 20 && kConstant.size() == 1 && kQuadratic.size() == 6);
    EXPECT_EQ(kConstant[0], kAll[0]);
    for (size_t i = 0; i < kQuadratic.size(); ++i) {
        EXPECT_EQ(kQuadratic[i], kAll[4 + i]);
    }
    EXPECT_EQ(kAll[6], (TriIndex<4, 3>({0, 2, 0})));
    EXPECT_EQ(kAll[7], (TriIndex<4, 3>({1, 0, 1})));
}

TEST(TriIndex, ComponentChangesKeepDegreeAndRankConsistent) {
    using Index = TriIndex<4, 2>;
    auto i = Index::begin();
    i[1] = 1;
    EXPECT_EQ(i.degree(), 1);
    EXPECT_EQ(int(i), 1);
    auto const mixed = i.inc(0);
    EXPECT_EQ(mixed.degree(), 2);
    EXPECT_EQ(int(mixed), 4);
    EXPECT_EQ(mixed.dec(0), i);
    std::ostringstream out;
    out << mixed;
    EXPECT_EQ(out.str(), "2:(1, 1)");
}

TEST(Box, InteriorTraversalUsesExteriorRowStrides) {
    constexpr Box<2, int> kOuter{{-2, 4}, {2, 9}};
    constexpr Box<2, int> kInner{{-1, 5}, {1, 8}};
    static_assert(kOuter.strides() == std::array{5, 1});
    std::array<int, kInner.volume()> offsets;
    auto next = offsets.begin();
    forEach(kInner, [&](auto const& i) { *next++ = kOuter.flatten(i); });
    EXPECT_EQ(offsets, (std::array{6, 7, 8, 11, 12, 13}));
}

TEST(Box, EmptyAxisLeavesDestinationUntouched) {
    constexpr Box<2, int> kBox{{0, 3}, {2, 3}};
    static_assert(kBox.volume() == 0);
    int value = 42;
    kBox.copyWithReversedAxes(&value, &value, &value);
    EXPECT_EQ(value, 42);
}

TEST(Box, ReverseRectangularDataWithOffsetOrigins) {
    constexpr Box<2, int> kBox{{-3, 4}, {-1, 7}};
    std::array<int, 6> const input{0, 1, 2, 3, 4, 5};
    std::array<int, 6> output{};
    kBox.copyWithReversedAxes(input.begin(), input.end(), output.begin());
    EXPECT_EQ(output, (std::array<int, 6>{0, 3, 1, 4, 2, 5}));
}

TEST(Box, ReverseCubicDataExchangesFirstAndLastAxes) {
    constexpr Box<3, int> kBox{{0, 0, 0}, {2, 2, 2}};
    std::array<int, 8> const input{0, 1, 2, 3, 4, 5, 6, 7};
    std::array<int, 8> output{};
    kBox.copyWithReversedAxes(input.begin(), input.end(), output.begin());
    EXPECT_EQ(output, (std::array<int, 8>{0, 4, 2, 6, 1, 5, 3, 7}));
}

TEST(Util, FactorialIncludesZeroAndPositiveArguments) {
    static_assert(factorial<int>(0) == 1);
    EXPECT_EQ(factorial<int>(6), 720);
}

TEST(Util, InsertAtBothEndsAndInTheMiddle) {
    constexpr std::array<int, 2> kInput{1, 3};
    constexpr auto kTail = insert<3>(4, 2, kInput);
    EXPECT_EQ(kTail, (std::array<int, 3>{1, 3, 4}));
    EXPECT_EQ(insert<3>(0, 0, kInput), (std::array<int, 3>{0, 1, 3}));
    EXPECT_EQ(insert<3>(2, 1, kInput), (std::array<int, 3>{1, 2, 3}));
}

TEST(Util, PackLoadsAndStoresRespectRowBounds) {
    constexpr size_t kWidth = std::experimental::native_simd<double>::size();
    constexpr size_t kRows = 3;
    for (size_t count = 0; count < 3 * kWidth; ++count) {
        Box<2, size_t> const interior{{0, 1}, {kRows, count + 1}};
        auto const padded = interior.pad(1, 1);
        std::valarray<double> input(padded.volume());
        std::valarray<double> output(-1.0, padded.volume());
        for (size_t i = 0; i < input.size(); ++i) {
            input[i] = double(i);
        }
        size_t visited = 0;
        size_t packs = 0;
        forEachSimd<double>(interior, [&]<typename V>(auto const& index) {
            size_t width = 1;
            if constexpr (!std::is_same_v<V, double>) {
                static_assert(V::size() > 1);
                width = V::size();
            }
            ASSERT_TRUE(interior.contains(index));
            ASSERT_LE(index[1] + width, interior.upperBound(1));
            size_t const i = padded.flatten(index);
            auto const x = cell_simd::load<V>(input, i);
            cell_simd::store(output, i, x * 2.0 + 1.0);
            visited += width;
            packs += width == kWidth;
        });
        EXPECT_EQ(visited, kRows * count);
        EXPECT_EQ(packs, kRows * (count / kWidth));
        for (size_t i = 0; i < output.size(); ++i) {
            size_t const column = i % (count + 2);
            bool const guard = column == 0 || column == count + 1;
            EXPECT_EQ(output[i], guard ? -1.0 : 2.0 * double(i) + 1.0)
                << "row length " << count << ", offset " << i;
        }
    }
}

TEST(Matrix, RectangularKroneckerProductUsesRowMajorBlocks) {
    Matrix<int, 2, 3> const a{1, 0, -2, 3, 4, 5};
    Matrix<int, 2, 3> const b{1, 2, 3, 4, 5, 6};
    EXPECT_EQ(a(1, 0), 3);
    Matrix<int, 4, 9> const expected{{1, 2, 3, 0, 0, 0, -2, -4, -6},
        {4, 5, 6, 0, 0, 0, -8, -10, -12}, {3, 6, 9, 4, 8, 12, 5, 10, 15},
        {12, 15, 18, 16, 20, 24, 20, 25, 30}};
    EXPECT_EQ(matrixKroneckerProduct(a, b), expected);
}
