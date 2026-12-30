#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <iomanip>
#include <iostream>
#include <limits>
#include <random>
#include <stdexcept>
#include <type_traits>

#include <boost/multiprecision/cpp_int.hpp>

#include <bfp/bfp.hpp>

namespace {

using boost::multiprecision::cpp_int;
constexpr std::int32_t unit = 1 << 30;

// Exact signed rational times a power of two. No floating-point arithmetic
// participates in the reference operation or the rounding decision.
struct exact {
    cpp_int num, den;
    int exponent;

    cpp_int rounded(int target) const {
        if (num == 0) return 0;
        cpp_int n = abs(num), d = abs(den);
        if (exponent > target) n <<= exponent - target;
        else d <<= target - exponent;
        cpp_int q = n / d;
        cpp_int const twice = 2 * (n % d);
        if (twice > d || (twice == d && (q & 1) != 0)) ++q;
        if ((num < 0) != (den < 0)) q = -q;
        return q;
    }
};

template <class B, class R, class Reference>
void check(B const &a, char const *op, R const &b, B const &out, Reference ref) {
    std::int64_t peak = 0;
    for (auto const m : out.mantissa) peak = std::max(peak, std::abs(std::int64_t(m)));
    // A zero result must be zero even at the finest legal scale.
    int const e = peak == 0 ? INT16_MIN : out.exponent;
    bool minimal = e == INT16_MIN || peak > unit;
    for (std::size_t i = 0; i < B::width; ++i) {
        exact const value = ref(i);
        auto const expected = value.rounded(e);
        if (expected != out.mantissa[i]) {
            std::cerr << std::setprecision(20) << "N=" << B::width << " lane=" << i
                      << " input " << a.mantissa[i] << "*2^" << a.exponent << ' ' << op << ' ';
            if constexpr (std::is_same_v<B, R>)
                std::cerr << b.mantissa[i] << "*2^" << b.exponent;
            else
                std::cerr << b;
            std::cerr << " expected " << expected << "*2^" << e << " got "
                      << out.mantissa[i] << "*2^" << out.exponent << '\n';
            std::exit(EXIT_FAILURE);
        }
        // A rounded peak of 2^30 alone does not prove the chosen scale
        // was necessary. Test for a carry at the next finer scale.
        if (!minimal && abs(expected) == unit && abs(value.rounded(e - 1)) > INT32_MAX)
            minimal = true;
    }
    if (!minimal || peak > INT32_MAX || (peak == 0 && out.exponent != 0)) {
        std::cerr << "Noncanonical result for " << op << " N=" << B::width
                  << " peak=" << peak << " exponent=" << out.exponent << '\n';
        std::exit(EXIT_FAILURE);
    }
}

template <class B>
void pair_cases(B const &a, B const &b) {
    int const e = std::min(a.exponent, b.exponent);
    auto aligned = [&](std::size_t i, int sign) -> exact {
        cpp_int n = cpp_int(a.mantissa[i]) << (a.exponent - e);
        n += cpp_int(sign * b.mantissa[i]) << (b.exponent - e);
        return {n, 1, e};
    };
    check(a, "+", b, a + b, [&](auto i) { return aligned(i, 1); });
    check(a, "-", b, a - b, [&](auto i) { return aligned(i, -1); });
    check(a, "*", b, a * b, [&](auto i) -> exact {
        return {cpp_int(a.mantissa[i]) * b.mantissa[i], 1, a.exponent + b.exponent};
    });
    if (std::find(b.mantissa.begin(), b.mantissa.end(), 0) == b.mantissa.end())
        check(a, "/", b, a / b, [&](auto i) -> exact {
            return {a.mantissa[i], b.mantissa[i], a.exponent - b.exponent};
        });
}

template <class B, class S>
void scalar_cases(B const &a, S k) {
    int e = 0;
    cpp_int m;
    if constexpr (std::is_integral_v<S>) {
        m = k;
    } else {
        constexpr int digits = std::numeric_limits<S>::digits;
        m = static_cast<std::int64_t>(std::ldexp(std::frexp(k, &e), digits));
        e -= digits;
    }
    check(a, "*", k, a * k, [&](auto i) -> exact {
        return {a.mantissa[i] * m, 1, a.exponent + e};
    });
    if (k != 0)
        check(a, "/", k, a / k, [&](auto i) -> exact {
            return {a.mantissa[i], m, a.exponent - e};
        });
}

template <std::size_t N>
void random_cases() {
    using block = bfp::integer_block<N>;
    std::mt19937_64 gen(1031 + N);
    auto generate = [&] {
        block a;
        for (auto &m : a.mantissa) {
            auto const mag = std::int32_t(gen() % INT32_MAX + 1);
            m = gen() & 1 ? mag : -mag;
        }
        a.mantissa[gen() % N] = unit + std::int32_t(gen() % unit);
        return a;
    };
    for (int gap : {0, 1, 2, 3, 15, 28, 29, 30, 31, 32, 33, 62, 63, 64, 65, 255}) {
        for (int trial = 0; trial < 4; ++trial) {
            auto a = generate(), b = generate();
            a.exponent = -37;
            b.exponent = std::int16_t(-37 + ((trial & 1) ? gap : -gap));
            pair_cases(a, b);
            scalar_cases(a, -int(gen() % INT32_MAX + 1));
            scalar_cases(a, std::ldexp(float(gen() % (1 << 24) + 1), -20));
            scalar_cases(a, -std::ldexp(double(gen() % (1ULL << 53) + 1), -50));
        }
    }
}

template <class Error, class F>
void must_throw(F fn) {
    try {
        fn();
    } catch (Error const &) {
        return;
    }
    throw std::runtime_error("missing integer arithmetic exception");
}

// At these magnitudes a binary64 intermediate can turn a near tie into an
// exact tie. Exercise both the mantissa decision and an exponent carry.
void near_ties() {
    bfp::integer_block<32> a, b;
    a.mantissa.fill(unit);
    b.mantissa.fill(INT32_MAX);
    a.mantissa[15] = -unit;
    pair_cases(a, b); // unit * 2^31 / INT32_MAX is just above unit + 0.5
    a.mantissa.fill(INT32_MAX);
    a.mantissa[2] = INT32_MAX - 2;
    b.mantissa[2] = unit + 1;
    pair_cases(a, b);
    scalar_cases(a, 1.0 + 0x1p-32);
    scalar_cases(a, 1.0 - 0x1p-32);
    scalar_cases(a, UINT32_MAX);
}

void boundaries() {
    using block = bfp::integer_block<7>;
    block a, b;
    a.mantissa = {unit, 1, 3, 5, -1, -3, -5};
    b.mantissa[0] = unit;
    pair_cases(a, b);
    pair_cases(a, a);
    pair_cases(a, block{});
    scalar_cases(a, 0);
    scalar_cases(a, 1.5);
    scalar_cases(a, -1.5f);
    scalar_cases(a, 37);
    scalar_cases(a, INT64_MIN);
    scalar_cases(a, UINT64_MAX);
    scalar_cases(a, std::numeric_limits<float>::denorm_min());
    scalar_cases(a, -std::numeric_limits<float>::max());
    scalar_cases(a, -std::numeric_limits<double>::denorm_min());
    scalar_cases(a, std::numeric_limits<double>::max());
    a.mantissa[0] = INT32_MAX;
    b.exponent = -31;
    pair_cases(a, b); // exactly half a step above INT32_MAX
    b.mantissa[0] = INT32_MAX;
    b.exponent = -32;
    pair_cases(a, b); // just below the carry threshold
    b.mantissa = {0, -unit};
    a.mantissa = {unit};
    pair_cases(a, b); // disjoint nonzero lanes
    must_throw<std::domain_error>([&] { (void)(a / b); });
    must_throw<std::domain_error>([&] { (void)(a / -0.0); });
    must_throw<std::domain_error>([&] { (void)(a * std::numeric_limits<double>::infinity()); });
    must_throw<std::domain_error>([&] { (void)(a / std::numeric_limits<float>::quiet_NaN()); });
    a.mantissa = {unit, 1, 3, 5, -1, -3, -5};
    a.exponent = INT16_MIN;
    scalar_cases(a, 2);
    scalar_cases(a, -0x1p-31);
    pair_cases(a, block{});
    pair_cases(a, a);
    a.mantissa = {1, -3, 5};
    scalar_cases(a, 7);
    b.mantissa.fill(INT32_MAX);
    b.exponent = -30;
    pair_cases(a, b);
    b.exponent = INT16_MAX;
    pair_cases(a, b);
    must_throw<std::overflow_error>([&] { (void)(b * 2); });
    must_throw<std::overflow_error>([&] { (void)(b + b); });
}

// Exercise every reciprocal seed at the bottom, midpoint and top of its bin,
// including small divisors, zeros in the numerator and mixed signs.
void reciprocal_bins() {
    using block = bfp::integer_block<37>;
    block a, b;
    for (int bits = 8; bits <= 31; ++bits) {
        for (int bin = 128; bin < 256; ++bin) {
            int const step = 1 << (bits - 8);
            for (unsigned i = 0; i < block::width; ++i) {
                int const offset = i % 3 == 0 ? 0 : i % 3 == 1 ? step / 2 : step - 1;
                int const divisor = bin * step + offset;
                b.mantissa[i] = i % 2 ? divisor : -divisor;
                auto const m = std::int32_t((i * 73856093u) & INT32_MAX);
                a.mantissa[i] = i % 5 ? m : -m;
            }
            a.mantissa.back() = INT32_MAX;
            b.mantissa.back() = unit;
            check(a, "/", b, a / b, [&](auto i) -> exact {
                return {a.mantissa[i], b.mantissa[i], 0};
            });
        }
    }
}

void extremes() {
    using block = bfp::integer_block<16>;
    static_assert(sizeof(block) == sizeof(bfp::block<16>));
    std::array<float, 16> x{1.0f, -0.25f, 0.125f};
    block a(x);
    a *= 2;
    a /= 2.0f;
    if (a.to_array<float>() != x || (1.0 * a).mantissa != a.mantissa)
        throw std::runtime_error("scale or array conversion");
    block b;
    a.exponent = INT16_MIN;
    a.mantissa = {INT32_MAX, -unit, 1, -1, 3, -5, 0};
    for (int exponent : {29, 30, 31, 32, 33}) {
        b.exponent = std::int16_t(exponent);
        b.mantissa.fill(1);
        b.mantissa.back() = unit;
        pair_cases(a, b);
    }
    for (int exponent : {-96, -64, -33, -31, -1, 0, 1, 31, 64, 96}) {
        scalar_cases(a, std::ldexp(1.0000000000000002, exponent));
        scalar_cases(a, std::ldexp(-1.25, exponent));
    }
    a.mantissa = {1, -3, 5, 0};
    b.exponent = -7;
    pair_cases(a, b);
    scalar_cases(a, UINT64_MAX - 2);
    scalar_cases(a, -1.0);
}

} // namespace

int main() {
    boundaries();
    near_ties();
    extremes();
    reciprocal_bins();
    random_cases<1>();
    random_cases<3>();
    random_cases<7>();
    random_cases<16>();
    random_cases<32>();
    random_cases<37>();
    random_cases<64>();
    random_cases<100>();
    std::cout << "Exact integer BFP tests passed\n";
}
