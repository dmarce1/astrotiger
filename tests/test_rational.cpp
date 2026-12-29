#include <array>
#include <bit>
#include <cstdint>
#include <limits>
#include <stdexcept>
#include <type_traits>

#include <gtest/gtest.h>

#include "amr_transfer.hpp"
#include "rational.hpp"
#include "runge_kutta.hpp"

namespace {

constexpr auto lo = std::numeric_limits<Rational::Integer>::min();
constexpr auto hi = std::numeric_limits<Rational::Integer>::max();
static_assert(!std::is_constructible_v<Rational, double>);
static_assert(!std::is_constructible_v<Rational, int, float>);
static_assert(!std::is_constructible_v<Rational, __int128_t>);
static_assert(!std::is_constructible_v<Rational, int, __uint128_t>);
static_assert(Rational(UINT64_MAX, UINT64_MAX) == 1);
static_assert(Rational(0, lo).denominator() == 1);
static_assert(Rational(lo, lo) == 1);
static_assert(Rational(6, -8) == Rational(-3, 4));
static_assert(Rational(hi, 2) * Rational(2, hi) == 1);
static_assert(Rational(lo) - Rational(lo) == 0);
static_assert(Rational(hi - 1, hi) > Rational(hi - 2, hi - 1));
static_assert(Rational(hi, 2) + Rational(hi, 2) == hi);

TEST(RationalCoefficients, RoundTheRatioOnce) {
    constexpr auto n = 1LL << 53;
    constexpr double belowOne = 0x1.fffffffffffffp-1;
    EXPECT_EQ(double(Rational(n, n + 1)), belowOne);
    EXPECT_EQ(double(Rational(n + 1, n)), 1.);
    EXPECT_EQ(double(Rational(n + 3, n)), 0x1.0000000000002p0);
    // Less than half a long-double ulp below the midpoint.
    EXPECT_EQ(double(Rational(2 * n - 2, 2 * n - 1)), belowOne);
    EXPECT_EQ(double(Rational(2 - 2 * n, 2 * n - 1)), -belowOne);
    EXPECT_EQ(double(Rational(1, hi)), 0x1p-63);
    EXPECT_EQ(double(Rational(lo, 1)), -0x1p63);
}

TEST(RationalCoefficients, CheckedAfterReduction) {
    EXPECT_THROW((void)Rational(UINT64_MAX), std::overflow_error);
    EXPECT_THROW((void)Rational(1, 0), std::domain_error);
    EXPECT_THROW((void)(Rational(1) / 0), std::domain_error);
    EXPECT_THROW((void)Rational(1, lo), std::overflow_error);
    EXPECT_THROW((void)-Rational(lo), std::overflow_error);
    EXPECT_THROW((void)(Rational(hi) + 1), std::overflow_error);
    EXPECT_THROW((void)(Rational(1, hi) * Rational(1, 2)), std::overflow_error);
}

// P[j][k] is the coefficient of Legendre j in P_k(t+s*x).
// Restriction uses the mass adjoint with the child Jacobian s.
constexpr auto prolongation(int ratio, int digit) {
    Rational const s(1, ratio), t(2 * digit + 1 - ratio, ratio);
    using Row = std::array<Rational, 3>;
    return std::array{Row{1, t, (3 * t * t + s * s - 1) / 2},
        Row{0, s, 3 * t * s}, Row{0, 0, s * s}};
}

constexpr bool recoversParent(int ratio) {
    for (int k = 0; k < 3; ++k)
        for (int i = 0; i < 3; ++i) {
            Rational entry;
            for (int d = 0; d < ratio; ++d) {
                auto const p = prolongation(ratio, d);
                for (int j = 0; j < 3; ++j)
                    entry += p[j][i] * p[j][k] * Rational(2 * i + 1, ratio * (2 * j + 1));
            }
            if (entry != int(i == k)) return false;
        }
    return true;
}

static_assert(recoversParent(2) && recoversParent(3));
static_assert(prolongation(3, 1)[0][2] == Rational(-4, 9));

TEST(RationalCoefficients, DyadicLegendreTransfer) {
    constexpr auto children = [] {
        std::array<std::array<std::array<double, 3>, 3>, 2> result{};
        for (int d = 0; d < 2; ++d)
            for (int i = 0; i < 3; ++i) {
                std::array<double, 3> unit{};
                unit[i] = 1.;
                result[d][i] = amr::prolong<1, 3>(unit, d);
            }
        return result;
    }();
    for (int d = 0; d < 2; ++d)
        for (int i = 0; i < 3; ++i)
            for (int j = 0; j < 3; ++j)
                EXPECT_EQ(children[d][i][j], double(prolongation(2, d)[j][i]));
}

TEST(RationalCoefficients, ExactThirdOrderWeights) {
    constexpr Rational b = Rational(1, 6);
    constexpr Rational c = 1 - 2 * b;
    static_assert(b + c / 2 == Rational(1, 2));
    static_assert(b + c / 4 == Rational(1, 3));
    static_assert(c / 4 == b);
    constexpr double old[] = {1. / 6., 1. / 6., 2. / 3.};
    for (int i = 0; i < 3; ++i)
        EXPECT_EQ(std::bit_cast<std::uint64_t>(Rk3Stage3<double>::b(i)),
            std::bit_cast<std::uint64_t>(old[i]));
}

}    // namespace
