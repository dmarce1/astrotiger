// Check modal indexing, tensor strides, permutations and arithmetic.
#include <algorithm>
#include <array>
#include <experimental/simd>
#include <sstream>
#include <valarray>

#include <gtest/gtest.h>

#include "matrix.hpp"
#include "multi_index.hpp"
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

TEST(MultiIndex, InteriorIteratorUsesExteriorRowStrides) {
    constexpr Range<int, 2> kOuter{{-2, 4}, {2, 9}};
    constexpr Range<int, 2> kInner{{-1, 5}, {1, 8}};
    using Index = MultiIndex<kOuter, kInner>;
    constexpr auto kMap = createMultiIndexMap<kOuter, kInner>();
    static_assert(kMap.size() == 6);
    EXPECT_EQ(Index::strides(), (std::array<int, 2>{5, 1}));
    std::array<int, 6> const expected{6, 7, 8, 11, 12, 13};
    for (size_t i = 0; i < kMap.size(); ++i) {
        EXPECT_EQ(int(kMap[i]), expected[i]);
    }
}

TEST(MultiIndex, EmptyAxisProducesAnEmptyRange) {
    constexpr Range<int, 2> kBox{{0, 3}, {2, 3}};
    using Index = MultiIndex<kBox>;
    EXPECT_EQ(Index::count(), 0);
    EXPECT_EQ(Index::begin(), Index::end());
}

TEST(MultiIndex, ReverseRectangularDataWithOffsetOrigins) {
    constexpr Range<int, 2> kBox{{-3, 4}, {-1, 7}};
    std::array<int, 6> const input{0, 1, 2, 3, 4, 5};
    std::array<int, 6> output{};
    reverseMultiIndexData<kBox>(input.begin(), input.end(), output.begin());
    EXPECT_EQ(output, (std::array<int, 6>{0, 3, 1, 4, 2, 5}));
}

TEST(MultiIndex, ReverseCubicDataExchangesFirstAndLastAxes) {
    constexpr Range<int, 3> kBox{{0, 0, 0}, {2, 2, 2}};
    std::array<int, 8> const input{0, 1, 2, 3, 4, 5, 6, 7};
    std::array<int, 8> output{};
    reverseMultiIndexData<kBox>(input.begin(), input.end(), output.begin());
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
    for (size_t count = 0; count <= 2 * kWidth + 1; ++count) {
        std::valarray<double> input(count + 2);
        std::valarray<double> output(-1.0, count + 2);
        for (size_t i = 0; i < count; ++i) {
            input[i + 1] = double(i) - 2;
        }
        size_t packs = 0;
        cell_simd::forEach<double>(count, [&]<typename V>(size_t i) {
            auto const x = cell_simd::load<V>(input, i + 1);
            cell_simd::store(output, i + 1, max(V(0), min(V(1), x)));
            packs += V::size() == kWidth;
        });
        EXPECT_EQ(packs, count / kWidth);
        EXPECT_EQ(output[0], -1);
        EXPECT_EQ(output[count + 1], -1);
        for (size_t i = 1; i <= count; ++i) {
            EXPECT_EQ(output[i], std::clamp(input[i], 0.0, 1.0));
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
