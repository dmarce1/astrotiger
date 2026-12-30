// Check tensor strides, permutations and arithmetic.
#include <array>
#include <cfenv>
#include <cmath>
#include <cstddef>
#include <cstdint>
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
#include "random.hpp"
#include "simd.hpp"
#include "util.hpp"

TEST(Random, DistributionsDoNotReplayTheSameDraws) {
    bool identical = true;
    for (int i = 0; i < 8; ++i) {
        double const u = rand1();
        double const v = std::log(randomLog(1., std::exp(1.)));
        identical = identical && std::abs(u - v) < 1.e-14;
    }
    EXPECT_FALSE(identical);
}

TEST(Random, SamplesStayInsideWideAndNarrowIntervals) {
    constexpr double limit = std::numeric_limits<double>::max();
    for (int i = 0; i < 8; ++i) {
        double const value = random(-limit, limit);
        EXPECT_GT(value, -limit);
        EXPECT_LT(value, limit);
    }
    // The two log endpoints round to the same number. Only the middle
    // double is representable in the requested open interval.
    for (double middle : {1.e-300, 1.e300}) {
        double const a = std::nextafter(middle, 0.);
        double const b = std::nextafter(middle, limit);
        EXPECT_EQ(random(a, b), middle);
        EXPECT_EQ(randomLog(a, b), middle);
        EXPECT_THROW(random(a, middle), std::invalid_argument);
        EXPECT_THROW(randomLog(middle, b), std::invalid_argument);
    }
    EXPECT_THROW(random(2., 1.), std::invalid_argument);
    EXPECT_THROW(randomLog(-1., 1.), std::invalid_argument);
}

TEST(Random, RejectsUndefinedDistributionParameters) {
    EXPECT_THROW(randomLog(0., 1.), std::invalid_argument);
    for (auto sample : {randomNormal, randomLogNormal}) {
        EXPECT_THROW(sample(0., 0.), std::invalid_argument);
        EXPECT_THROW(sample(0., -1.), std::invalid_argument);
        EXPECT_THROW(sample(0., std::numeric_limits<double>::infinity()), std::invalid_argument);
        EXPECT_THROW(sample(std::numeric_limits<double>::quiet_NaN(), 1.), std::invalid_argument);
    }
}

TEST(Arithmetic, DotPromotesBeforeMultiplyingShortEntries) {
    std::array<std::uint16_t, 2> const high{65535, 65535};
    std::array<std::int16_t, 2> const low{-32768, -32768};
    EXPECT_EQ(dot(high, high), 8589672450LL);
    EXPECT_EQ(dot(low, low), 2147483648LL);
}

TEST(Arithmetic, DotKeepsTheFullSumUntilCancellation) {
    int const high = std::numeric_limits<int>::max();
    auto const x = std::array{high, high};
    EXPECT_EQ(dot(x, std::array{2, -1}), high);
    EXPECT_THROW(dot(x, (std::array{1, 1})), std::overflow_error);
    auto const u = std::array{std::numeric_limits<std::uint64_t>::max()};
    EXPECT_THROW(dot(u, u), std::overflow_error);
    auto const a = std::numeric_limits<std::int64_t>::max();
    EXPECT_EQ(dot(std::array{a, a, a, a, a, a}, std::array{a, a, a, -a, -a, -a}), 0);
}

TEST(Arithmetic, CheckFactorialAndPromoteSmallDotProducts) {
    EXPECT_THROW(factorial<int>(-1), std::domain_error);
    EXPECT_EQ(factorial<std::uint8_t>(5), 120);
    EXPECT_THROW(factorial<std::uint8_t>(6), std::overflow_error);
    EXPECT_EQ(factorial<int>(12), 479001600);
    EXPECT_THROW(factorial<int>(13), std::overflow_error);
    std::array<std::uint8_t, 2> const bytes{16, 16};
    EXPECT_EQ(dot(bytes, bytes), 512);
}

TEST(Matrix, QrRequiresRepresentableRotations) {
    SquareMatrix<int, 2> const a{3, 0, 4, 1};
    SquareMatrix<int, 2> q, r;
    EXPECT_THROW(matrixQRDecomposition(a, q, r), std::domain_error);
    SquareMatrix<int, 2> const swap{0, 3, 4, 1};
    matrixQRDecomposition(swap, q, r);
    EXPECT_EQ(q * r, swap);
    EXPECT_EQ(r(1, 0), 0);
    EXPECT_EQ(matrixTranspose(q) * q, (SquareMatrix<int, 2>::identity()));
}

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

TEST(Util, FractionalBinomialsStayFinitePastTheMiddle) {
    // C(m - 1/2, m) = C(2m, m) / 4^m. Reference values rounded
    // from the exact integer numerator and power-of-two denominator.
    auto const check = []<typename T>(T m, T expected) {
        volatile T upper = m - T(.5);
        std::feclearexcept(FE_ALL_EXCEPT);
        T const tolerance = 32 * std::numeric_limits<T>::epsilon() * expected;
        EXPECT_NEAR(binco(T(upper), m), expected, tolerance);
        EXPECT_NEAR(binco(T(upper), m - 1), 2 * m * expected, 2 * m * tolerance);
        EXPECT_NEAR(binco(T(upper), m + 1), -expected / (2 * (m + 1)), tolerance / m);
        EXPECT_EQ(std::fetestexcept(FE_OVERFLOW | FE_INVALID | FE_DIVBYZERO), 0);
    };
    check(150.f, 0.04602751441903444f);
    check(1100., 0.017009023039939734);
}

TEST(Util, BinomialIndexMustAllowTheNextIncrement) {
    EXPECT_THROW(binco(-1.f, 0x1p24f), std::overflow_error);
    EXPECT_THROW(binco(1.5, 0x1p53), std::overflow_error);
    EXPECT_THROW(binco(-1., std::numeric_limits<double>::infinity()), std::domain_error);
    EXPECT_THROW(binco(std::numeric_limits<float>::quiet_NaN(), 1.f), std::domain_error);
    EXPECT_EQ(binco(0x1p24f, 0x1p24f - 1.f), 0x1p24f);
    EXPECT_EQ(binco(0x1p54, 0x1p54), 1.);
}

TEST(Util, IntegerSquaresCheckTheResultType) {
    static_assert(sqr(-46340) == 2147395600);
    static_assert(sqr(std::uint16_t(255)) == 65025);
    EXPECT_THROW(sqr(46341), std::overflow_error);
    EXPECT_THROW(sqr(std::uint16_t(65535)), std::overflow_error);
    EXPECT_THROW(sqr(65536u), std::overflow_error);
    EXPECT_EQ(sqr(-1.5), 2.25);
}

TEST(Util, IntegerPowersCheckTheResultType) {
    static_assert(ipow(-2, 31) == std::numeric_limits<int>::min());
    static_assert(ipow(-1, std::numeric_limits<int>::min()) == 1);
    static_assert(ipow(0, 0) == 1);
    static_assert(ipow(3, -2) == 0);
    EXPECT_EQ(ipow(std::uint16_t(255), 2), 65025);
    EXPECT_THROW(ipow(std::uint16_t(256), 2), std::overflow_error);
    EXPECT_THROW(ipow(2, 31), std::overflow_error);
    EXPECT_THROW(ipow(65536u, 2), std::overflow_error);
    EXPECT_THROW(ipow(0, -1), std::domain_error);
}

TEST(Util, NegativeBinomialIndexIsZeroForGeneralUpperArguments) {
    EXPECT_EQ(binco(1.5, -1.), 0.);
    EXPECT_EQ(binco(-2., -1.), 0.);
    EXPECT_EQ(binco(-2., 0.), 1.);
    EXPECT_EQ(binco(-2., 3.), -4.);
}

TEST(Util, SignedBinomialCoefficientsAgreeWithGeneralUpperArguments) {
    EXPECT_EQ(binco(-2, 3), -4);
    EXPECT_EQ(binco(-2, 4), 5);
    EXPECT_EQ(binco(-2, -1), 0);
    EXPECT_EQ(binco(-2, 0), 1);
    constexpr int high = std::numeric_limits<int>::max();
    constexpr int low = std::numeric_limits<int>::min();
    EXPECT_EQ(binco(low, 1), low);
    EXPECT_EQ(binco(-1, high), -1);
    EXPECT_EQ(binco(-2, high), low);
    EXPECT_EQ(binco(-2, high - 1), high);
    EXPECT_THROW(binco(low, 2), std::overflow_error);
    EXPECT_THROW(binco<std::int8_t>(-16, 2), std::overflow_error);
    EXPECT_THROW(binco<std::int8_t>(-9, 3), std::overflow_error);
}

TEST(Util, IntegerScalingRetainsLowBitsUntilTruncation) {
    std::array values{16777219, -16777219};
    auto divided = values;
    values *= .5f;
    divided /= 2.f;
    EXPECT_EQ(values, (std::array{8388609, -8388609}));
    EXPECT_EQ(divided, values);
    constexpr auto high = std::numeric_limits<std::uint64_t>::max();
    std::array<std::uint64_t, 2> wide{high, high - 2};
    wide *= 1.;
    wide /= 1.;
    EXPECT_EQ(wide[0], high);
    wide *= .75;
    EXPECT_EQ(wide[0], high / 4 * 3 + 2);
    EXPECT_EQ(wide[1], high / 4 * 3);
    EXPECT_THROW(wide *= 2., std::overflow_error);
}

TEST(Util, PreciselyRepresentableInputsCanHaveWideScaledResults) {
    std::array x{16777215, -16777215};
    x *= 3.f;
    EXPECT_EQ(x, (std::array{50331645, -50331645}));
    x = {16777213, -16777213};
    x /= .75f;
    EXPECT_EQ(x, (std::array{22369617, -22369617}));
    Matrix<int, 2, 1> m{65535, -65535};
    m *= 32768.5f;
    EXPECT_EQ(m(0), std::numeric_limits<int>::max());
    EXPECT_EQ(m(1), -std::numeric_limits<int>::max());
    std::array wide{9007199254740991LL, -9007199254740991LL};
    wide *= 3.;
    EXPECT_EQ(wide, (std::array{27021597764222973LL, -27021597764222973LL}));
}

TEST(Util, ScaleRangeErrorsDoNotRaiseFloatingPointOverflow) {
    volatile int initial = 8;
    std::array<int, 1> a{initial};
    std::feclearexcept(FE_ALL_EXCEPT);
    EXPECT_THROW(a *= std::numeric_limits<float>::max(), std::overflow_error);
    EXPECT_THROW(a /= std::numeric_limits<float>::min(), std::overflow_error);
    EXPECT_EQ(std::fetestexcept(FE_OVERFLOW | FE_INVALID | FE_DIVBYZERO), 0);
    EXPECT_EQ(a[0], 8);
    a[0] = 0;
    a *= std::numeric_limits<float>::max();
    a /= std::numeric_limits<float>::min();
    EXPECT_EQ(a[0], 0);
}

TEST(Matrix, IntegerScalingControlsExtremeExponentsAndSigns) {
    constexpr auto high = std::numeric_limits<std::int64_t>::max();
    Matrix<std::int64_t, 2, 1> m{high, -high};
    m /= -2.;
    EXPECT_EQ(m(0), -(high / 2));
    EXPECT_EQ(m(1), high / 2);
    EXPECT_THROW(m /= 0x1p-1000, std::overflow_error);
    EXPECT_THROW(m *= 0x1p1000, std::overflow_error);
    m *= 0x1p-1000;
    EXPECT_EQ(m(0), 0);
    EXPECT_EQ(m(1), 0);
    m(0) = std::numeric_limits<std::int64_t>::min();
    EXPECT_THROW(m /= -1., std::overflow_error);
    m /= 0x1p1000;
    EXPECT_EQ(m(0), 0);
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

TEST(Util, FractionalScalesAreAppliedBeforeIntegerConversion) {
    std::array values{3, 6};
    EXPECT_EQ((values * .5)[0], 1.5);
    EXPECT_EQ((.5 * values)[1], 3.);
    EXPECT_EQ((values / .5)[0], 6.);
    values *= .5;
    EXPECT_EQ(values, (std::array{1, 3}));
    values /= .5;
    EXPECT_EQ(values, (std::array{2, 6}));
    std::array<unsigned char, 1> bytes{32};
    EXPECT_EQ((bytes / 256)[0], 0);
    EXPECT_EQ((bytes * 256)[0], 8192);
}

TEST(Util, IntegerArraysCheckEachDestination) {
    constexpr int low = std::numeric_limits<int>::min();
    constexpr int high = std::numeric_limits<int>::max();
    constexpr std::array big{high}, small{low}, one{1}, zero{0}, negative{-1};
    static_assert(big + small == negative && small - small == zero);
    static_assert(small % negative == zero);
    EXPECT_THROW(big + one, std::overflow_error);
    EXPECT_THROW(small - one, std::overflow_error);
    EXPECT_THROW(-small, std::overflow_error);
    EXPECT_THROW(big * big, std::overflow_error);
    EXPECT_THROW(small / negative, std::overflow_error);
    EXPECT_THROW(one / zero, std::domain_error);
    EXPECT_THROW(one % zero, std::domain_error);
    EXPECT_THROW(one / 0, std::domain_error);
    EXPECT_THROW(small / -1, std::overflow_error);
    EXPECT_THROW(big * 2, std::overflow_error);
    EXPECT_THROW(2u * big * 2u, std::overflow_error);
    EXPECT_THROW(-std::array{1u}, std::overflow_error);
    using I = std::int16_t;
    constexpr std::array<I, 1> narrow{-32768};
    static_assert((narrow / -1)[0] == 32768);
    EXPECT_THROW(narrow / I(-1), std::overflow_error);
    EXPECT_THROW(narrow * I(2), std::overflow_error);
}

TEST(Util, MixedArrayScalesRespectTheDestinationSign) {
    std::array a{-7, 7};
    EXPECT_THROW(a / 2u, std::overflow_error);
    a /= 2u;
    EXPECT_EQ(a, (std::array{-3, 3}));
    a *= 2u;
    EXPECT_EQ(a, (std::array{-6, 6}));
    EXPECT_THROW(a /= 0u, std::domain_error);
    std::array<unsigned, 1> u{1};
    EXPECT_THROW(u *= -1, std::overflow_error);
    EXPECT_THROW(u /= -1, std::overflow_error);
    EXPECT_THROW(u *= 0x1p32, std::overflow_error);
    EXPECT_THROW(u /= 0., std::domain_error);
    EXPECT_THROW(u *= std::numeric_limits<double>::quiet_NaN(), std::overflow_error);
    u *= -.5;
    EXPECT_EQ(u[0], 0u);
}

TEST(Matrix, FractionalCompoundScalesCheckTheTruncatedValue) {
    Matrix<std::int8_t, 2, 1> a{1, -1};
    a *= 127.75;
    EXPECT_EQ(a(0), 127);
    EXPECT_EQ(a(1), -127);
    EXPECT_THROW(a *= 2., std::overflow_error);
    EXPECT_THROW(a /= .5, std::overflow_error);
    EXPECT_THROW(a /= 0., std::domain_error);
    Matrix<std::int64_t, 1, 1> b{1};
    EXPECT_THROW(b *= 0x1p63, std::overflow_error);
    b *= -0x1p63;
    EXPECT_EQ(b(0), std::numeric_limits<std::int64_t>::min());
}

TEST(Util, MixedPrecisionScalesRemainWideUntilTheResult) {
    std::array a{0x1p-126f};
    EXPECT_EQ((a / 0x1p-150)[0], 0x1p24);
    EXPECT_EQ((a * 0x1p150)[0], 0x1p24);
    EXPECT_EQ((0x1p150 * a)[0], 0x1p24);
    a *= 0x1p150;
    EXPECT_EQ(a[0], 0x1p24f);
    a /= 0x1p150;
    EXPECT_EQ(a[0], 0x1p-126f);
    Matrix<float, 1, 2> m{0x1p-126f, 1.f};
    EXPECT_EQ((m / 0x1p-150)(0, 1), 0x1p150);
    EXPECT_EQ((0x1p150 * m)(0, 0), 0x1p24);
    m(0, 1) = 0;
    m /= 0x1p-150;
    EXPECT_EQ(m(0, 0), 0x1p24f);
    m *= 0x1p-150;
    EXPECT_EQ(m(0, 0), 0x1p-126f);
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

TEST(Matrix, IntegerProductsCheckOnlyTheFinalDotProduct) {
    int const high = std::numeric_limits<int>::max();
    Matrix<int, 1, 2> const row{high, high};
    EXPECT_EQ((row * Matrix<int, 2, 1>{2, -1})(0), high);
    EXPECT_EQ((row * std::array{2, -1})[0], high);
    EXPECT_THROW((row * Matrix<int, 2, 1>{1, 1}), std::overflow_error);
    EXPECT_THROW((row * std::vector{1, 1}), std::overflow_error);
    EXPECT_EQ((Matrix<int, 1, 2>{-1, 2} * std::array{1u, 1u})[0], 1u);
    EXPECT_THROW((Matrix<int, 1, 2>{-2, 1} * std::array{1u, 1u}), std::overflow_error);
}

TEST(Matrix, WideIntegerProductsPreserveCarries) {
    using I = std::int64_t;
    I const a = std::numeric_limits<I>::max();
    // Three positive products exceed signed 128 bits before cancellation.
    Matrix<I, 1, 6> const row{a, a, a, a, a, a};
    EXPECT_EQ((row * std::array{a, a, a, -a, -a, -a})[0], 0);
    EXPECT_EQ((row * std::array{-a, -a, -a, a, a, a})[0], 0);
    using U = std::uint64_t;
    U const b = std::numeric_limits<U>::max();
    // (2^64 - 1)^2 + 2 (2^64 - 1) + 1 is exactly 2^128.
    EXPECT_THROW((Matrix<U, 1, 3>{b, b, 1} * std::array<U, 3>{b, 2, 1}), std::overflow_error);
}

TEST(Matrix, IntegralTraceChecksTheFinalSum) {
    int const high = std::numeric_limits<int>::max();
    SquareMatrix<int, 3> a{high, 0, 0, 0, 1, 0, 0, 0, -1};
    EXPECT_EQ(matrixTrace(a), high);
    a(2, 2) = 0;
    EXPECT_THROW(matrixTrace(a), std::overflow_error);
    EXPECT_THROW(matrixTrace((SquareMatrix<unsigned, 2>{~0u, 0, 0, 1})), std::overflow_error);
}

TEST(Matrix, IntegerArithmeticRejectsUnrepresentableEntries) {
    auto const check = []<typename M>() {
        constexpr int high = std::numeric_limits<int>::max(), low = std::numeric_limits<int>::min();
        constexpr M big(high), small(low), one(1);
        static_assert(big + small == M(-1));
        static_assert(small - small == M(0));
        static_assert(-big == M(-high));
        EXPECT_THROW(big + one, std::overflow_error);
        EXPECT_THROW(small - one, std::overflow_error);
        EXPECT_THROW(-small, std::overflow_error);
        EXPECT_THROW(small / -1, std::overflow_error);
        EXPECT_THROW(one / 0, std::domain_error);
        auto copy = big;
        EXPECT_THROW(copy += one, std::overflow_error);
        EXPECT_EQ(copy, big);
    };
    check.template operator()<Matrix<int, 1, 1>>();
    check.template operator()<Matrix<int, 2, 1>>();
    check.template operator()<Matrix<int, 2, 3>>();
    Matrix<unsigned, 2, 1> const positive{0, 1};
    EXPECT_THROW(-positive, std::overflow_error);
    EXPECT_THROW(positive - positive * 2u, std::overflow_error);
}

TEST(Matrix, IntegerDivisionChecksTheDestinationWidth) {
    using I = std::int16_t;
    Matrix<I, 2, 1> x{-32768, 3};
    EXPECT_EQ((x / -1)(0), 32768);
    EXPECT_THROW(x / I(-1), std::overflow_error);
    EXPECT_THROW(x /= -1, std::overflow_error);
    EXPECT_THROW(x /= 0u, std::domain_error);
    EXPECT_EQ((x / std::int64_t(-2))(1), -1);
    EXPECT_THROW(x / 2u, std::overflow_error);
    x /= 2u;
    EXPECT_EQ(x, (Matrix<I, 2, 1>{-16384, 1}));
    Matrix<unsigned, 2, 1> u{2, 4};
    EXPECT_THROW(u /= -2, std::overflow_error);
}

TEST(Matrix, SingleIntegerProductsRejectOverflow) {
    using I = std::int16_t;
    Matrix<I, 2, 1> const a{30000, 1};
    EXPECT_THROW((a * I(2)), std::overflow_error);
    EXPECT_EQ((a * 2)(0), 60000);
    EXPECT_THROW((matrixKroneckerProduct(a, Matrix<I, 1, 1>{2})), std::overflow_error);
    DiagonalMatrix<int, 2> d{};
    d(0, 0) = std::numeric_limits<int>::max();
    EXPECT_THROW((d * std::array{2, 1}), std::overflow_error);
}

TEST(Matrix, TriangularInversePreservesExtremeOffDiagonalEntries) {
    for (double const s : {0x1p700, 0x1p-700}) {
        double const h = 1 / s;
        SquareMatrix<double, 2> const a{s, h, 0, h};
        SquareMatrix<double, 2> const inverse{h, -h, 0, s};
        EXPECT_EQ(matrixInverse(a), inverse);
        auto lower = matrixTranspose(a);
        EXPECT_EQ(matrixInverseAndDeterminant(lower), 1.);
        EXPECT_EQ(lower, matrixTranspose(inverse));
        SquareMatrix<double, 2> const sameScale{s, s, 0, s};
        EXPECT_EQ(matrixInverse(sameScale), (SquareMatrix<double, 2>{h, -h, 0, h}));
    }
}

TEST(Matrix, InversePreservesWidelySeparatedColumnScales) {
    auto const check = []<typename T>(T s) {
        T const h = 1 / s;
        SquareMatrix<T, 2> const a{s, h, s, -h};
        SquareMatrix<T, 2> const expected{h / 2, h / 2, s / 2, -s / 2};
        auto copy = a;
        std::feclearexcept(FE_ALL_EXCEPT);
        EXPECT_EQ(matrixInverseAndDeterminant(copy), -2);
        EXPECT_EQ(copy, expected);
        EXPECT_EQ(matrixInverse(a), expected);
        EXPECT_EQ(std::fetestexcept(FE_OVERFLOW | FE_INVALID | FE_DIVBYZERO), 0);
    };
    check(0x1p100f);
    check(0x1p-100f);
    check(0x1p700);
    check(0x1p-700);
}

TEST(Matrix, LargerInversesKeepSmallAndLargeColumnsThroughElimination) {
    auto const check = []<typename T>(T s) {
        T const h = 1 / s;
        // The first pivot would form h/s before the second one cancels h.
        SquareMatrix<T, 3> const a{s, h, 0, 0, h, 0, 0, 0, 1};
        SquareMatrix<T, 3> const inverse{h, -h, 0, 0, s, 0, 0, 0, 1};
        auto copy = a;
        std::feclearexcept(FE_ALL_EXCEPT);
        EXPECT_EQ(matrixInverseAndDeterminant(copy), 1);
        EXPECT_EQ(copy, inverse);
        EXPECT_EQ(matrixInverse(a), inverse);
        EXPECT_EQ(matrixInverse(matrixTranspose(a)), matrixTranspose(inverse));
        EXPECT_EQ(std::fetestexcept(FE_OVERFLOW | FE_INVALID | FE_DIVBYZERO), 0);
    };
    check(0x1p100f);
    check(0x1p-100f);
    check(0x1p700);
    check(0x1p-700);
}

TEST(Matrix, DensePivotUpdatesPreserveOppositeColumnScales) {
    for (double const s : {0x1p-700, 0x1p700}) {
        double const h = 1 / s;
        SquareMatrix<double, 4> a{s, h, 0, 0, s, -h, 0, 0, 0, 0, 0, 1, 0, 0, 1, 0};
        SquareMatrix<double, 4> const expected{
            h / 2, h / 2, 0, 0, s / 2, -s / 2, 0, 0, 0, 0, 0, 1, 0, 0, 1, 0};
        auto singular = a;
        singular(1, 1) = h;
        std::feclearexcept(FE_ALL_EXCEPT);
        EXPECT_EQ(matrixInverseAndDeterminant(a), 2.);
        EXPECT_EQ(a, expected);
        EXPECT_THROW(matrixInverse(singular), std::domain_error);
        EXPECT_EQ(matrixInverseAndDeterminant(singular), 0.);
        EXPECT_EQ(std::fetestexcept(FE_OVERFLOW | FE_INVALID | FE_DIVBYZERO), 0);
    }
}

TEST(Matrix, InverseAcrossSuccessivePivotRatios) {
    for (double const s : {0x1p-300, 0x1p300}) {
        double const h = 1 / s;
        // The (0,2) entry passes through (h/s)^2 before division by h.
        SquareMatrix<double, 3> a{s, h, 0., 0., s, h, 0., 0., h};
        SquareMatrix<double, 3> const expected{h, -h * h * h, h * h * h, 0., h, -h, 0., 0., s};
        std::feclearexcept(FE_ALL_EXCEPT);
        EXPECT_EQ(matrixInverseAndDeterminant(a), s);
        EXPECT_EQ(a, expected);
        EXPECT_EQ(std::fetestexcept(FE_OVERFLOW | FE_INVALID | FE_DIVBYZERO), 0);
    }
}

TEST(Matrix, InverseRetainsUnitDeterminantAfterCancellation) {
    // (n+1)(n-1) and n*n round to the same double.
    constexpr double n = 0x1p32;
    SquareMatrix<double, 2> const a{n + 1, n, n, n - 1};
    SquareMatrix<double, 2> const expected{1 - n, n, n, -n - 1};
    auto copy = a;
    EXPECT_EQ(matrixDeterminant(a), -1.);
    EXPECT_EQ(matrixInverseAndDeterminant(copy), -1.);
    EXPECT_EQ(copy, expected);
    EXPECT_EQ(matrixInverse(a), expected);
    // Exchange rows so the other product needs exponent alignment.
    SquareMatrix<double, 2> const swapped{n, n - 1, n + 1, n};
    EXPECT_EQ(matrixDeterminant(swapped), 1.);
    EXPECT_EQ(matrixInverse(swapped), (SquareMatrix<double, 2>{n, 1 - n, -n - 1, n}));
    for (double const s : {0x1p-700, 0x1p700}) {
        EXPECT_EQ(matrixInverse(a * s), expected / s);
    }
}

TEST(Matrix, DenseDeterminantCombinesScaledCofactors) {
    constexpr double large = 0x1p700;
    constexpr double small = 0x1p-700;
    EXPECT_EQ(matrixDeterminant((SquareMatrix<double, 2>{large, large, large, large})), 0.);
    EXPECT_EQ(matrixDeterminant((SquareMatrix<double, 2>{large, 1, 1, 2 * small})), 1.);
    EXPECT_EQ(matrixDeterminant((SquareMatrix<double, 2>{1, large, 2 * small, 1})), -1.);
    // The two products underflow individually, but their difference is representable.
    double const tiny = std::numeric_limits<double>::denorm_min();
    EXPECT_EQ(matrixDeterminant((SquareMatrix<double, 2>{tiny, tiny, -.5, .5})), tiny);
}

TEST(Matrix, DeterminantKeepsTheExponentUntilTheFinalProduct) {
    for (double const s : {0x1p700, 0x1p-700}) {
        DiagonalMatrix<double, 4> d{};
        SquareMatrix<double, 4> a{};
        for (int i = 0; i < 4; ++i) {
            a(i, i) = d(i, i) = i < 2 ? s : 1 / s;
        }
        EXPECT_EQ(matrixDeterminant(d), 1.);
        EXPECT_EQ(matrixDeterminant(a), 1.);
        a(0, 1) = 2 * s;
        EXPECT_EQ(matrixDeterminant(a), 1.);
        std::swap(a(0, 0), a(1, 0));
        std::swap(a(0, 1), a(1, 1));
        EXPECT_EQ(matrixInverseAndDeterminant(a), -1.);
        EXPECT_EQ(a(0, 0), -2 / s);
        EXPECT_EQ(a(1, 0), 1 / s);
        EXPECT_EQ(a(2, 2), s);
        d(3, 3) = 0.;
        EXPECT_EQ(matrixDeterminant(d), 0.);
    }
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

TEST(Matrix, FractionalScalesApplyToEachShape) {
    Matrix<int, 2, 2> a{1, 2, 3, 4};
    EXPECT_EQ((a * .5)(1, 0), 1.5);
    EXPECT_EQ((.5 * a)(0, 0), .5);
    EXPECT_EQ((a / .5)(0, 1), 4.);
    a *= .5;
    a /= .5;
    EXPECT_EQ(a, (Matrix<int, 2, 2>{0, 2, 2, 4}));
    EXPECT_EQ((Matrix<int, 2, 1>{1, 2} / .25)(1), 8.);
    EXPECT_EQ((.5 * Matrix<int, 1, 1>{1})(0), .5);
}

TEST(Matrix, VectorValuedIntegerProductsPromoteEachEntry) {
    using Pair = std::array<int, 2>;
    std::array<Pair, 2> const entries{Pair{1, 2}, Pair{3, 4}};
    auto const a = Matrix<double, 1, 2>{.5, 1} * entries;
    Matrix<Pair, 1, 2> const b{entries[0], entries[1]};
    auto const c = b * std::array{.5, 1.};
    EXPECT_EQ(a[0], (std::array{3.5, 5.}));
    EXPECT_EQ(c[0], a[0]);
    DiagonalMatrix<double, 2> d{};
    d(0, 0) = .5;
    d(1, 1) = 1.;
    EXPECT_EQ((d * entries)[0], (std::array{.5, 1.}));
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
    Matrix<Row, 1, 2> const vectors{rows[0], rows[1]};
    auto const reversed = vectors * std::array{1., 2.};
    ASSERT_EQ(reversed[0].size(), 2u);
    EXPECT_EQ(reversed[0][0], 5.);
    EXPECT_EQ(reversed[0][1], 8.);
}

TEST(Matrix, MathematicaExportPreservesRealAndIntegerEntries) {
    Matrix<int, 2, 2> const integers{1, -2, 0, 4};
    EXPECT_EQ(toMathematica(integers), "A = {\n\t{1,-2},\n\t{0,4}\n}");
    Matrix<double, 2, 2> const values{1.e-8, -2.5e100, 1., std::nextafter(1., 2.)};
    EXPECT_EQ(toMathematica(values),
        "A = {\n\t{1.0*^-8,-2.5*^100},\n\t{1.0,1.0000000000000002}\n}");
    constexpr float inf = std::numeric_limits<float>::infinity();
    Matrix<float, 1, 4> const limits{inf, -inf, std::numeric_limits<float>::quiet_NaN(), 1.5f};
    EXPECT_EQ(toMathematica(limits), "A = {\n\t{Infinity,-Infinity,Indeterminate,1.5}\n}");
}

TEST(Matrix, EmptyInnerProductsAndMinorsUseTheirIdentities) {
    Matrix<double, 2, 0> const rows{};
    Matrix<double, 0, 3> const columns{};
    EXPECT_EQ(rows * columns, (Matrix<double, 2, 3>::zero()));
    EXPECT_EQ((rows * std::array<double, 0>{}), (std::array<double, 2>{}));
    EXPECT_EQ(matrixTrace(SquareMatrix<double, 0>{}), 0.);
    EXPECT_EQ(matrixDeterminant(SquareMatrix<double, 0>{}), 1.);
    EXPECT_EQ(matrixDeterminant(SquareMatrix<int, 0>{}), 1);
}

TEST(Matrix, EqualColumnsRemainSingularAfterRowScaling) {
    // Multiplying 49 by its rounded reciprocal does not give exactly 1.
    SquareMatrix<double, 2> const singular{49., 49., 1., 1.};
    auto copy = singular;
    EXPECT_EQ(matrixInverseAndDeterminant(copy), 0.);
    EXPECT_THROW(matrixInverse(singular), std::domain_error);
    EXPECT_THROW(matrixInverse(DiagonalMatrix<double, 2>{}), std::domain_error);
    auto nearby = singular;
    nearby(1, 1) = std::nextafter(1., 2.);
    EXPECT_NE(matrixInverseAndDeterminant(nearby), 0.);
}

TEST(Matrix, InversePivotsPastSmallNonzeroEntries) {
    SquareMatrix<double, 2> const a{0x1p-60, 1, 1, 1};
    auto inverse = a;
    EXPECT_EQ(matrixInverseAndDeterminant(inverse), -1.);
    EXPECT_NEAR((a * inverse)(1, 0), 0., 1e-15);
    EXPECT_NEAR(inverse(0, 0), -1., 1e-15);
}

TEST(Matrix, IntegralInverseUsesExactPivots) {
    constexpr SquareMatrix<unsigned, 2> permutation{0, 1, 1, 0};
    static_assert(matrixInverse(permutation) == permutation);
    constexpr SquareMatrix<int, 2> a{2, 1, 1, 1};
    constexpr auto inverse = matrixInverse(a);
    EXPECT_EQ(inverse, (SquareMatrix<int, 2>{1, -1, -1, 2}));
    SquareMatrix<int, 3> swapped{0, 1, 0, 2, 1, 1, 1, 1, 1};
    auto const original = swapped;
    EXPECT_EQ(matrixInverseAndDeterminant(swapped), -1);
    EXPECT_EQ(swapped * original, (SquareMatrix<int, 3>::identity()));
    // Large cross products cancel to one, even though each overflows int.
    SquareMatrix<int, 2> large{100001, 100000, 100000, 99999};
    EXPECT_EQ(matrixInverseAndDeterminant(large), -1);
    EXPECT_EQ(large, (SquareMatrix<int, 2>{-99999, 100000, 100000, -100001}));
}

TEST(Matrix, IntegralInversesRejectUnrepresentableResults) {
    SquareMatrix<int, 2> singular{2, 2, 1, 1};
    EXPECT_EQ(matrixInverseAndDeterminant(singular), 0);
    EXPECT_THROW(matrixInverse(singular), std::domain_error);
    SquareMatrix<int, 2> fractional{2, 0, 0, 1};
    EXPECT_THROW(matrixInverseAndDeterminant(fractional), std::domain_error);
    EXPECT_THROW(matrixInverse(fractional), std::domain_error);
    DiagonalMatrix<int, 2> diagonal{};
    EXPECT_THROW(matrixInverse(diagonal), std::domain_error);
    SquareMatrix<signed char, 2> narrow{1, -128, 0, 1};
    EXPECT_THROW(matrixInverse(narrow), std::overflow_error);
}

TEST(Matrix, InverseDoesNotRequireARepresentableDeterminant) {
    for (double s : {0x1p-600, 0x1p600}) {
        SquareMatrix<double, 2> const a{0., s, s, s};
        auto const inverse = matrixInverse(a);
        EXPECT_EQ(inverse, (SquareMatrix<double, 2>{-1 / s, 1 / s, 1 / s, 0.}));
    }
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

TEST(Matrix, IntegralMinorsCancelBeforeRangeChecks) {
    constexpr SquareMatrix<int, 2> a{100001, 100000, 100000, 99999};
    static_assert(matrixDeterminant(a) == -1);
    constexpr auto u = std::numeric_limits<std::uint64_t>::max();
    constexpr SquareMatrix<std::uint64_t, 2> large{u - 1, u, u - 2, u - 1};
    static_assert(matrixDeterminant(large) == 1);
    EXPECT_THROW(matrixCofactor(large, 0, 1), std::overflow_error);
    constexpr int high = std::numeric_limits<int>::max();
    SquareMatrix<int, 3> const b{1, high, high - 1, 0, high, high - 1, high, 1, 1};
    EXPECT_EQ(matrixDeterminant(b), 1);
    EXPECT_THROW(matrixCofactor(b, 0, 1), std::overflow_error);
    EXPECT_THROW(matrixDeterminant(SquareMatrix<int, 2>{high, 0, 0, 2}), std::overflow_error);
}

TEST(Matrix, IntegralDiagonalHandlesLateZerosAndSignChanges) {
    DiagonalMatrix<int, 3> d{};
    d(0, 0) = std::numeric_limits<int>::lowest();
    d(1, 1) = -1;
    EXPECT_EQ(matrixDeterminant(d), 0);
    d(2, 2) = 1;
    EXPECT_THROW(matrixDeterminant(d), std::overflow_error);
    d(2, 2) = -1;
    EXPECT_EQ(matrixDeterminant(d), d(0, 0));
}

TEST(Matrix, LuKeepsFiniteUpdatesAcrossOverflowingProducts) {
    auto const check = []<typename T>(T high) {
        // 2 * high overflows, but both signed updates equal +/-high.
        SquareMatrix<T, 2> const a{1, high, 2, high};
        SquareMatrix<T, 2> const factors{1, high, 2, -high};
        std::feclearexcept(FE_ALL_EXCEPT);
        EXPECT_EQ(matrixLUDecompose(a), factors);
        auto copy = factors;
        matrixLURecompose(copy);
        EXPECT_EQ(copy, a);
        auto product = SquareMatrix<T, 2>::identity();
        matrixLUMultiply(factors, product);
        EXPECT_EQ(product, a);
        EXPECT_EQ(std::fetestexcept(FE_OVERFLOW | FE_INVALID | FE_DIVBYZERO), 0);
    };
    check(0x1p127f);
    check(0x1p1023);
}

TEST(Matrix, LuNarrowsOnlyAfterOppositeTermsCancel) {
    auto const check = []<typename T>(T high) {
        // L(2,0) and L(2,1) are both one. The two upper entries
        // cancel, but the first partial update would produce 2 * high.
        SquareMatrix<T, 3> const a{1, 0, -high, 0, 1, high, 1, 1, high};
        std::feclearexcept(FE_ALL_EXCEPT);
        EXPECT_EQ(matrixLUDecompose(a), a);
        auto lu = a;
        matrixLURecompose(lu);
        EXPECT_EQ(lu, a);
        EXPECT_EQ(std::fetestexcept(FE_OVERFLOW | FE_INVALID | FE_DIVBYZERO), 0);
    };
    check(std::numeric_limits<int>::max());
    check(std::numeric_limits<std::int64_t>::max());
    check(0x1p127f);
    check(0x1p1023);
}

TEST(Matrix, LuExtremeColumnPreservesAnUnrelatedZeroPivot) {
    SquareMatrix<double, 3> const a{3., 3., 0., 1., 1., 1., 0., 0., 0x1p1023};
    EXPECT_THROW(matrixLUDecompose(a), std::domain_error);
}

TEST(Matrix, LuScaledRepeatedColumnsKeepTheirZeroPivot) {
    auto const check = []<typename T>(T top, T bottom) {
        SquareMatrix<T, 3> a{top, top, 0, bottom, bottom, 1, 0, 0, 1};
        std::feclearexcept(FE_ALL_EXCEPT);
        EXPECT_THROW(matrixLUDecompose(a), std::domain_error);
        // One ULP separates these columns. Preserve that pivot exactly.
        a(1, 1) = std::nextafter(bottom, std::numeric_limits<T>::max());
        auto const factors = matrixLUDecompose(a);
        EXPECT_EQ(factors(1, 1), a(1, 1) - bottom);
        EXPECT_EQ(std::fetestexcept(FE_OVERFLOW | FE_INVALID | FE_DIVBYZERO), 0);
    };
    check(3 * 0x1p80f, 0x1p80f);
    check(3 * 0x1p600, 0x1p600);
    check(3 * 0x1p1022, 0x1p1022);
    check(3.f, 0x1p127f);
    check(3., 0x1p1023);
}

TEST(Matrix, LuNarrowsAfterDividingByThePivot) {
    constexpr int h = std::numeric_limits<int>::max() - 1;
    constexpr SquareMatrix<int, 3> a{1, -h, 0, 0, 3, 0, 1, h, 1};
    constexpr SquareMatrix<int, 3> factors{1, -h, 0, 0, 3, 0, 1, 2 * (h / 3), 1};
    EXPECT_EQ(matrixLUDecompose(a), factors);
    auto lu = factors;
    matrixLURecompose(lu);
    EXPECT_EQ(lu, a);
}

TEST(Matrix, LuProductKeepsWideIntermediateColumns) {
    constexpr double high = 0x1p1023;
    SquareMatrix<double, 2> const lu{1, high, 2, -high};
    // The second entry of U X overflows before multiplication by L
    // cancels it. The other column is unaffected.
    SquareMatrix<double, 2> x{-high, 1., 2., 0.};
    std::feclearexcept(FE_ALL_EXCEPT);
    matrixLUMultiply(lu, x);
    EXPECT_EQ(x, (SquareMatrix<double, 2>{high, 1., 0., 2.}));
    EXPECT_EQ(std::fetestexcept(FE_OVERFLOW | FE_INVALID | FE_DIVBYZERO), 0);
}

TEST(Matrix, LuRetainsTheZeroPivotOfRepeatedColumns) {
    // (1/3) * 3 rounds to one. Unconditionally fusing the subtraction
    // would leave a nonzero pivot in the second column.
    SquareMatrix<double, 3> const a{3., 3., 0., 1., 1., 1., 0., 0., 1.};
    EXPECT_THROW(matrixLUDecompose(a), std::domain_error);
}

TEST(Matrix, LuPreservesExactIntegralFactors) {
    SquareMatrix<int, 2> const a{2, 1, 4, 3};
    auto lu = matrixLUDecompose(a);
    Matrix<int, 2, 1> const x{3, 5};
    auto product = x;
    matrixLUMultiply(lu, product);
    EXPECT_EQ(product, a * x);
    matrixLURecompose(lu);
    EXPECT_EQ(lu, a);
    EXPECT_THROW(matrixLUDecompose(SquareMatrix<int, 2>{2, 1, 3, 1}), std::domain_error);
}

TEST(Matrix, LuChecksPivotsAndIntegralRange) {
    constexpr int low = std::numeric_limits<int>::lowest();
    constexpr int high = std::numeric_limits<int>::max();
    EXPECT_THROW(matrixLUDecompose(SquareMatrix<int, 2>{0, 1, 1, 0}), std::domain_error);
    EXPECT_THROW(matrixLUDecompose(SquareMatrix<int, 2>{-1, 1, low, 1}), std::overflow_error);
    EXPECT_THROW(matrixLUDecompose(SquareMatrix<int, 2>{1, high, 2, 0}), std::overflow_error);
    EXPECT_THROW(matrixLUDecompose(SquareMatrix<unsigned, 2>{1, 2, 1, 1}), std::overflow_error);
    SquareMatrix<int, 2> const a{1, high, 2, high};
    auto lu = matrixLUDecompose(a);
    EXPECT_EQ(lu(1, 1), -high);
    matrixLURecompose(lu);
    EXPECT_EQ(lu, a);
}

TEST(Matrix, LuProductCancelsBeforeNarrowing) {
    constexpr int high = std::numeric_limits<int>::max();
    auto const lu = matrixLUDecompose(SquareMatrix<int, 2>{1, high, 2, high});
    Matrix<int, 2, 1> x{-high, 2};
    matrixLUMultiply(lu, x);
    EXPECT_EQ(x, (Matrix<int, 2, 1>{high, 0}));
}

TEST(Matrix, LuAllowsTheFactorsToAliasTheProduct) {
    auto const check = []<typename T>() {
        SquareMatrix<T, 2> lu{2, 1, 3, 4};
        matrixLUMultiply(lu, lu);
        EXPECT_EQ(lu, (SquareMatrix<T, 2>{7, 6, 33, 34}));
    };
    check.template operator()<double>();
    check.template operator()<int>();
}

TEST(Matrix, LuRecompositionChecksTheLowerColumn) {
    SquareMatrix<unsigned, 2> lu{std::numeric_limits<unsigned>::max(), 0, 2, 1};
    EXPECT_THROW(matrixLURecompose(lu), std::overflow_error);
}

TEST(Matrix, LuProductChecksIntegralRange) {
    constexpr unsigned high = std::numeric_limits<unsigned>::max();
    Matrix<unsigned, 2, 1> x{2, 1};
    EXPECT_THROW(matrixLUMultiply((SquareMatrix<unsigned, 2>{high, 0, 0, 1}), x),
        std::overflow_error);
    x = {1, 1};
    EXPECT_THROW(matrixLUMultiply((SquareMatrix<unsigned, 2>{1, high, 0, 1}), x),
        std::overflow_error);
    x = {1, 1};
    EXPECT_THROW(matrixLUMultiply((SquareMatrix<unsigned, 2>{1, 0, high, 1}), x),
        std::overflow_error);
}

TEST(Matrix, QrPreservesOrthogonalityForSubnormalPivots) {
    double const d = std::numeric_limits<double>::denorm_min();
    SquareMatrix<double, 2> const a{d, 0, d, 1};
    SquareMatrix<double, 2> q, r;
    matrixQRDecomposition(a, q, r);
    auto const gram = matrixTranspose(q) * q;
    EXPECT_DOUBLE_EQ(gram(0, 0), 1.);
    EXPECT_DOUBLE_EQ(gram(1, 1), 1.);
    EXPECT_EQ(r(1, 0), 0.);
    EXPECT_EQ(r(0, 0), std::hypot(d, d));
}

TEST(Matrix, LuHandlesTinyNonzeroPivots) {
    constexpr double tiny = 0x1p-1025;
    SquareMatrix<double, 2> const a{tiny, 1, tiny, 2};
    auto lu = matrixLUDecompose(a);
    EXPECT_EQ(lu(1, 0), 1.);
    matrixLURecompose(lu);
    EXPECT_EQ(lu, a);
}

TEST(Matrix, QrComposesRotationsInFactorizationOrder) {
    SquareMatrix<double, 3> const a{3, -1, 5, 4, 2, 0, -2, 1, 3};
    SquareMatrix<double, 3> q, r;
    matrixQRDecomposition(a, q, r);
    auto const product = q * r;
    auto const gram = matrixTranspose(q) * q;
    for (int i = 0; i < 3; ++i) {
        for (int j = 0; j < 3; ++j) {
            EXPECT_NEAR(product(i, j), a(i, j), 5e-15);
            EXPECT_NEAR(gram(i, j), double(i == j), 1e-15);
            if (j < i) {
                EXPECT_EQ(r(i, j), 0.);
            }
        }
    }
    SquareMatrix<unsigned, 3> const permutation{0, 1, 0, 0, 0, 1, 1, 0, 0};
    SquareMatrix<unsigned, 3> integralQ, integralR;
    matrixQRDecomposition(permutation, integralQ, integralR);
    EXPECT_EQ(integralQ * integralR, permutation);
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
