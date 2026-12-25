// Check tensor strides, permutations and arithmetic.
#include <array>
#include <cmath>
#include <cstddef>
#include <experimental/simd>
#include <limits>
#include <stdexcept>
#include <type_traits>
#include <valarray>
#include <vector>

#include <gtest/gtest.h>

#include "box.hpp"
#include "container_arithmetic.hpp"
#include "matrix.hpp"
#include "simd.hpp"
#include "util.hpp"

TEST(Box, InteriorTraversalUsesExteriorRowStrides) {
    constexpr Box<2, int> kOuter{{-2, 4}, {2, 9}};
    constexpr Box<2, int> kInner{{-1, 5}, {1, 8}};
    static_assert(kOuter.strides() == Box<2, int>::Extents{5, 1});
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

TEST(Util, BinomialCoefficientsAvoidIntermediateOverflow) {
    static_assert(binco(1.5, 1.0) == 1.5);
    static_assert(binco(18, 9) == 48620);
    EXPECT_THROW(binco(34, 17), std::overflow_error);
    EXPECT_EQ(binco(33, 16), 1166803110);
    EXPECT_EQ(binco(33, 32), 33);
    EXPECT_EQ(binco(150.f, 149.f), 150.f);
    EXPECT_EQ(binco(150.f, 151.f), 0.f);
    EXPECT_EQ(binco(1100., 1099.), 1100.);
    EXPECT_EQ(binco(1, 2), 0);
}

TEST(Util, NegativeExponentsAvoidOverflow) {
    EXPECT_EQ(ipow(2.0, -1024), 0x1p-1024);
    EXPECT_EQ(ipow(1.0, std::numeric_limits<int>::min()), 1);
}

TEST(Util, ScalarOperandCanBeAnArrayEntry) {
    std::array values{2., 4., 6.};
    values /= values[0];
    EXPECT_EQ(values, (std::array{1., 2., 3.}));
    values *= values[1];
    EXPECT_EQ(values, (std::array{2., 4., 6.}));
}

TEST(Util, NormAndDirectionSurviveExtremeScales) {
    for (double const scale : {1e-200, 1e200}) {
        std::array const a{3 * scale, 4 * scale};
        EXPECT_NEAR(norm(a) / scale, 5., 1e-14);
        auto const unit = normalize(a);
        EXPECT_NEAR(unit[0], .6, 1e-14);
        EXPECT_NEAR(unit[1], .8, 1e-14);
    }
    std::array const zero{0., 0.};
    EXPECT_EQ(normalize(zero), zero);
    double const big = std::numeric_limits<double>::max();
    EXPECT_NEAR(norm(normalize(std::array{big, big})), 1., 1e-14);
    EXPECT_DOUBLE_EQ(normalize(std::array{3, 4})[0], .6);
    using V = std::experimental::fixed_size_simd<double, 3>;
    V const scales([](auto i) { return i == 0 ? 0. : i == 1 ? 1e200 : 1e-200; });
    auto const packed = normalize(std::array{3 * scales, 4 * scales});
    EXPECT_EQ(packed[0][0], 0.);
    EXPECT_NEAR(packed[0][1], .6, 1e-14);
    EXPECT_NEAR(packed[1][2], .8, 1e-14);
    EXPECT_EQ(norm(std::array<double, 0>{}), 0.);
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

TEST(Matrix, InitializersRespectRowAndStorageBounds) {
    using M = Matrix<int, 2, 2>;
    static_assert(M{} == M::zero());
    EXPECT_EQ((M{{1}, {2, 3}}), (M{1, 0, 2, 3}));
    EXPECT_EQ((M{1, 2}), (M{1, 2, 0, 0}));
    EXPECT_THROW((M{1, 2, 3, 4, 5}), std::invalid_argument);
    EXPECT_THROW((M{{1, 2, 3}, {4}}), std::invalid_argument);
    EXPECT_THROW((M{{1, 2}, {3, 4}, {5, 6}}), std::invalid_argument);
    EXPECT_THROW((Matrix<int, 2, 1>{1, 2, 3}), std::invalid_argument);
    EXPECT_THROW((Matrix<int, 1, 1>{1, 2}), std::invalid_argument);
}

TEST(Matrix, VectorProductsReturnOneEntryPerRow) {
    constexpr Matrix<int, 3, 2> a{1, 2, 3, 4, 5, 6};
    static_assert(a * std::array{2, 3} == std::array{8, 18, 28});
    static_assert(matrixTranspose(a) * std::array{1, 2, 3} == std::array{22, 28});
    EXPECT_EQ(a * (std::vector{2, 3}), (std::vector{8, 18, 28}));
    EXPECT_THROW(a * (std::vector{2}), std::invalid_argument);
    DiagonalMatrix<int, 2> d;
    d(0, 0) = 2;
    d(1, 1) = 5;
    EXPECT_EQ(d * (std::vector{3, 4}), (std::vector{6, 20}));
}

TEST(Matrix, MixedProductsKeepFractionalResults) {
    Matrix<double, 1, 2> const a{.25, .5};
    EXPECT_EQ((a * std::array{1, 1})[0], .75);
    EXPECT_EQ((a * std::vector{1, 1})[0], .75);
    EXPECT_EQ((a * std::valarray{1, 1})[0], .75);
    DiagonalMatrix<double, 2> d;
    d(0, 0) = .25;
    d(1, 1) = .5;
    EXPECT_EQ((d * std::array{1, 1})[0], .25);
}

TEST(Matrix, VectorValuedProductsKeepTheirStorage) {
    using Row = std::valarray<double>;
    std::array const rows{Row{1., 2.}, Row{2., 3.}};
    auto const sum = dot(rows, rows);
    ASSERT_EQ(sum.size(), 2u);
    EXPECT_EQ(sum[0], 5.);
    EXPECT_EQ(sum[1], 13.);
    auto const product = Matrix<double, 1, 2>{1., 2.} * rows;
    ASSERT_EQ(product[0].size(), 2u);
    EXPECT_EQ(product[0][0], 5.);
    EXPECT_EQ(product[0][1], 8.);
}

TEST(Matrix, InversePivotsPastSmallNonzeroEntries) {
    SquareMatrix<double, 2> const a{0x1p-60, 1, 1, 1};
    auto inverse = a;
    EXPECT_EQ(matrixInverseAndDeterminant(inverse), -1.);
    EXPECT_NEAR((a * inverse)(1, 0), 0., 1e-15);
    EXPECT_NEAR(inverse(0, 0), -1., 1e-15);
}

TEST(Matrix, MissingPivotReturnsZeroDeterminant) {
    SquareMatrix<double, 2> singular{1, 2, 2, 4};
    EXPECT_EQ(matrixInverseAndDeterminant(singular), 0);
    SquareMatrix<double, 2> pivot{0, 2, 1, 0};
    EXPECT_EQ(matrixInverseAndDeterminant(pivot), -2);
    EXPECT_EQ(pivot, (SquareMatrix<double, 2>{0, 1, 0.5, 0}));
}

TEST(Matrix, InPlaceSquareUsesOriginalRows) {
    SquareMatrix<int, 2> a{1, 2, 3, 4};
    a *= a;
    EXPECT_EQ(a, (SquareMatrix<int, 2>{7, 10, 15, 22}));
}

TEST(Matrix, ScalarInverseAndIntegralColumnDivision) {
    EXPECT_EQ(matrixInverse(SquareMatrix<double, 1>{4.0})(0, 0), 0.25);
    EXPECT_EQ((Matrix<int, 2, 1>{4, 7} / 2), (Matrix<int, 2, 1>{2, 3}));
    EXPECT_EQ((Matrix<int, 1, 1>{7} / 2)(0), 3);
}

TEST(Matrix, QrSkipsZeroPairs) {
    SquareMatrix<double, 3> const a{0, 1, 0, 0, 0, 1, 1, 0, 0};
    SquareMatrix<double, 3> q, r;
    matrixQRDecomposition(a, q, r);
    EXPECT_EQ(r(1, 0), 0);
    EXPECT_EQ(r(2, 0), 0);
    EXPECT_EQ(r(2, 1), 0);
    EXPECT_EQ(q * r, a);
    EXPECT_EQ(matrixTranspose(q) * q, (SquareMatrix<double, 3>::identity()));
}

TEST(Matrix, SimdMinorsOmitExactlyOneRowAndColumn) {
    using V = std::experimental::native_simd<double>;
    SquareMatrix<V, 5> a;
    for (int r = 0; r < 5; ++r) {
        for (int c = 0; c < 5; ++c) {
            a(r, c) = V([=](auto lane) { return 25.0 * lane + 5 * r + c; });
        }
    }
    for (int row = 0; row < 5; ++row) {
        for (int col = 0; col < 5; ++col) {
            auto const minor = subMatrix(a, row, col);
            int i = 0;
            for (int r = 0; r < 5; ++r) {
                for (int c = 0; c < 5; ++c) {
                    if (r != row && c != col) {
                        EXPECT_TRUE(std::experimental::all_of(minor(i / 4, i % 4) == a(r, c)))
                            << "omitted (" << row << ", " << col << "), entry " << i;
                        ++i;
                    }
                }
            }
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
