#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <limits>
#include <random>
#include <stdexcept>
#include <type_traits>

#include <bfp/bfp.hpp>

namespace {

using block32 = bfp::block<32>;
static_assert(std::is_same_v<decltype(block32::mantissa), std::array<std::int32_t, 32>>);
static_assert(std::is_same_v<decltype(block32::exponent), std::int16_t>);
static_assert(sizeof(block32) <= 32 * 4 + 4);

void require(bool ok, char const * what) {
    if (!ok) {
        std::cerr << "Failed " << what << '\n';
        std::exit(EXIT_FAILURE);
    }
}

template<class Error, class F>
void throws(F f, char const * what) {
    try {
        f();
    } catch (Error const &) {
        return;
    }
    require(false, what);
}

template<std::size_t N>
void same(bfp::block<N> const & a, bfp::block<N> const & b, char const * what) {
    require(a.exponent == b.exponent && a.mantissa == b.mantissa, what);
}

template<std::size_t N>
long double value(bfp::block<N> const & x, std::size_t i) {
    return std::ldexp(static_cast<long double>(x.mantissa[i]), x.exponent);
}

// Evaluate the operation on the represented operands in extended precision.
// Measure error in output lattice units so even the largest input stays finite.
template<std::size_t N, class F>
void check(bfp::block<N> const & result, F reference, char const * what) {
    std::int64_t peak = 0;
    for (std::size_t i = 0; i < N; ++i) {
        auto const m = result.mantissa[i];
        peak = std::max(peak, std::abs(std::int64_t(m)));
        auto const expected = std::ldexp(static_cast<long double>(reference(i)), -result.exponent);
        if (!(std::abs(expected - m) <= 0.50001L)) {
            std::cerr.precision(20);
            std::cerr << what << ", N=" << N << ", lane=" << i << ", exponent="
                      << result.exponent << ", expected mantissa " << expected
                      << ", got " << m << '\n';
            std::exit(EXIT_FAILURE);
        }
    }
    if (peak == 0) {
        require(result.exponent == 0, "canonical zero exponent");
        for (std::size_t i = 0; i < N; ++i)
            require(reference(i) == 0, what);
    } else {
        require(peak >= (1LL << 30) && peak < (1LL << 31), "normalized peak");
    }
}

template<class T, std::size_t N>
void unpack(bfp::block<N> const & x) {
    auto const a = x.template to_array<T>();
    auto const b = static_cast<std::array<T, N>>(x);
    std::array<T, N + 2> c{};
    c.front() = c.back() = T(17);
    x.store(c.data() + 1);
    require(c.front() == 17 && c.back() == 17, "store bounds");
    for (std::size_t i = 0; i < N; ++i) {
        T const ref = static_cast<T>(value(x, i));
        require(a[i] == ref && b[i] == ref && c[i + 1] == ref, "unpack");
    }
}

template<std::size_t N, class T>
void scale(bfp::block<N> const & x, T k) {
    auto const a = x * k;
    auto const b = x / k;
    check(a, [&](auto i) { return value(x, i) * k; }, "scalar multiply");
    check(b, [&](auto i) { return value(x, i) / k; }, "scalar divide");
    same(a, k * x, "left scalar multiply");
    auto y = x;
    y *= k;
    same(a, y, "scalar *=");
    y = x;
    y /= k;
    same(b, y, "scalar /=");
}

template<class T, std::size_t N>
void random_cases() {
    using block = bfp::block<N>;
    std::mt19937_64 rng(0xBF032 + N);
    auto generate = [&]() {
        int const e = int(rng() % 201) - 100;
        std::array<T, N> data;
        for (auto & v : data)
            v = std::ldexp(T(int(rng() % 2000001) - 1000000), e - int(rng() % 45));
        block const x(data);
        check(x, [&](auto i) { return data[i]; }, "pack");
        same(x, block::load(data.data()), "load");
        unpack<float>(x);
        unpack<double>(x);
        return x;
    };
    for (int trial = 0; trial < 250; ++trial) {
        auto const x = generate();
        auto const y = generate();
        check(x + y, [&](auto i) { return value(x, i) + value(y, i); }, "add");
        check(x - y, [&](auto i) { return value(x, i) - value(y, i); }, "subtract");
        check(x * y, [&](auto i) { return value(x, i) * value(y, i); }, "multiply");
        auto divisor = y;
        for (auto &m : divisor.mantissa)
            if (m == 0) m = 1;
        auto quotient = x;
        quotient /= divisor;
        check(quotient, [&](auto i) { return value(x, i) / value(divisor, i); }, "divide");
        same(x - x, block{}, "exact cancellation");
        same(x * 0, block{}, "zero scale");
        auto z = x;
        z += y;
        same(z, x + y, "block +=");
        z = x;
        z -= y;
        same(z, x - y, "block -=");
        z = x;
        z *= y;
        same(z, x * y, "block *=");
        scale(x, -int(rng() % 100000 + 1));
        scale(x, float(rng() % 10000 + 1) / 317.0f);
        scale(x, -double(rng() % 100000 + 1) / 103.0);
    }
}

template<class T>
void boundaries() {
    using limits = std::numeric_limits<T>;
    for (T const v : {limits::denorm_min(), limits::min(), limits::max()}) {
        std::array<T, 32> data{};
        data[0] = v;
        data[31] = -v;
        block32 const x(data);
        check(x, [&](auto i) { return data[i]; }, "input limit");
        unpack<T>(x);
    }
    for (T const v : {limits::infinity(), -limits::infinity(), limits::quiet_NaN()}) {
        std::array<T, 32> data{};
        data[5] = v;
        throws<std::domain_error>([&] { (void)block32(data); }, "nonfinite input");
        throws<std::domain_error>([&] { (void)(block32{} * v); }, "nonfinite multiplier");
        throws<std::domain_error>([&] { (void)(block32{} / v); }, "nonfinite divisor");
    }
}

void special_cases() {
    std::array<double, 32> data{};
    block32 const zero{};
    require(zero.exponent == 0 && zero.mantissa == std::array<std::int32_t, 32>{},
            "default zero");
    same(block32(data), zero, "pack zero");
    data = {0x1p30, 0.5, 1.5, 2.5, -0.5, -1.5, -2.5};
    block32 const x(data);
    require(x.exponent == 0 && x.mantissa ==
            std::array<std::int32_t, 32>{1 << 30, 0, 2, 2, 0, -2, -2}, "halfway ties");
    data[0] = -2147483647.5;
    auto const carry = block32(data);
    require(carry.exponent == 1 && carry.mantissa[0] == -(1 << 30), "rounded carry");
    scale(x, std::numeric_limits<std::int64_t>::min());
    scale(x, std::numeric_limits<std::uint64_t>::max());
    for (double const k : {std::numeric_limits<double>::denorm_min(),
                           std::numeric_limits<double>::max()}) {
        same((x / k) * k, x, "extreme divisor round trip");
        same((x * k) / k, x, "extreme multiplier round trip");
    }
    throws<std::domain_error>([&] { (void)(x / 0); }, "integer zero divisor");
    throws<std::domain_error>([&] { (void)(x / zero); }, "zero denominator block");
    throws<std::domain_error>([&] { (void)(x / -0.0); }, "negative zero divisor");
    auto huge = x;
    huge.exponent = std::numeric_limits<std::int16_t>::max();
    auto tiny = x;
    tiny.exponent = std::numeric_limits<std::int16_t>::min();
    same(huge + tiny, huge, "extreme alignment");
    same(tiny + zero, tiny, "zero alignment");
    auto const half = tiny / 2;
    require(half.exponent == tiny.exponent && half.mantissa[0] == (1 << 29),
            "gradual exponent underflow");
    same(tiny * 0x1p-32, zero, "exponent underflow");
    same(huge * 0, zero, "zero at upper limit");
    throws<std::overflow_error>([&] { (void)(huge * 2); }, "exponent overflow");
    auto const out = huge.to_array<double>();
    require(std::isinf(out[0]) && out[1] == 0, "overflow with a zero lane");
    require(tiny.to_array<float>()[0] == 0, "float underflow");
}

template <std::size_t N>
void test_width() {
    random_cases<float, N>();
    random_cases<double, N>();
}

} // namespace

int main() {
    special_cases();
    boundaries<float>();
    boundaries<double>();
    test_width<1>();
    test_width<3>();
    test_width<7>();
    test_width<16>();
    test_width<32>();
    test_width<37>();
    test_width<64>();
    test_width<100>();
    std::cout << "Host BFP tests passed\n";
}
