#include <array>
#include <cstddef>
#include <cstdint>
#include <iostream>
#include <limits>
#include <random>
#include <stdexcept>
#include <type_traits>

#include <bfp/bfp.hpp>

namespace {

template <class A, class B>
void same(A const &a, B const &b) {
    if (a.mantissa != b.mantissa || a.exponent != b.exponent)
        throw std::runtime_error("wrong hybrid representation");
}

template <class B>
B filled(std::int32_t m, std::int16_t e = 0) {
    B result;
    result.mantissa.fill(m);
    result.exponent = e;
    return result;
}

template <class Error, class F>
void must_throw(F f) {
    try {
        f();
    } catch (Error const &) {
        return;
    }
    throw std::runtime_error("missing hybrid exception");
}

// These exact results lie just to one side of a halfway point. Binary64
// intermediates round to the halfway point before quantization.
template <class H>
void near_ties() {
    constexpr int u = 1 << 30;
    auto const a = filled<H>(u);
    auto const b = filled<H>(u + 1, -31);
    auto const c = filled<H>(u + 2);
    auto const m = filled<H>(INT32_MAX);
    same(a + b, filled<H>(u + 1));
    same(c - b, filled<H>(u + 1));
    same(m * c, filled<H>(u + 1, 31));
    same(a / m, filled<H>(u, -31));

    // Scalar multiply uses the binary64 path even when the coefficient is
    // exactly the same value as the block multiplier above.
    same(m * (u + 2), filled<H>(u + 2, 31));
    same(double(u + 2) * m, filled<H>(u + 2, 31));
    same(m * 8388609.0f, filled<H>(u + 128, 24));
    same(a / INT32_MAX, filled<H>(u, -31));
    same(a / double(INT32_MAX), filled<H>(u, -31));
    same(filled<H>(1082130368) / 16777215.0f, filled<H>(1082130432, -24));
}

template <std::size_t N>
void test() {
    using H = bfp::hybrid_block<N>;
    using I = bfp::integer_block<N>;
    using D = bfp::block<N>;
    static_assert(sizeof(H) == sizeof(I) && sizeof(H) == sizeof(D));
    static_assert(std::is_trivially_copyable_v<H>);
    near_ties<H>();

    std::mt19937 rng(9821);
    std::array<double, N> x;
    std::array<float, N> y;
    for (int k = 0; k < 128; ++k) {
        for (std::size_t j = 0; j < N; ++j) {
            x[j] = (int(rng() & 0x7fffffff) - (1 << 30)) * 0x1p-30;
            y[j] = float(int(rng() % 20001) - 10000) + 0.5f;
        }
        H const a(x), b(y);
        D const da(x), db(y);
        I const ia(x), ib(y);
        same(a, da);
        same(b, ib);
        if (a.template to_array<float>() != da.template to_array<float>() ||
            b.template to_array<double>() != db.template to_array<double>())
            throw std::runtime_error("hybrid array conversion");

        H t = a;
        same(t += b, ia + ib);
        t = a;
        same(t -= b, ia - ib);
        t = a;
        same(t *= b, ia * ib);
        t = a;
        same(t /= b, da / db);
        same(a - a, H{});
        auto const check_scale = [&](auto s) {
            H v = a;
            same(v *= s, da * s);
            same(s * a, s * da);
            v = a;
            same(v /= s, da / s);
        };
        check_scale(-1.3123456789);
        check_scale(1.625f);
        check_scale(-37);
        check_scale(UINT64_MAX);
    }

    H const hi = filled<H>(1 << 30, INT16_MAX);
    H const lo = filled<H>(1 << 30, INT16_MIN);
    same(hi + lo, hi);
    same(H{} - lo, filled<H>(-(1 << 30), INT16_MIN));
    same(lo * lo, H{});
    same(lo / hi, H{});
    H bad = hi;
    bad.mantissa.back() = 0;
    must_throw<std::domain_error>([&] { (void)(lo / bad); });
    must_throw<std::domain_error>([&] { (void)(lo / -0.0); });
    must_throw<std::domain_error>([&] { (void)(lo * std::numeric_limits<float>::infinity()); });
    must_throw<std::overflow_error>([&] { (void)(hi + hi); });
    must_throw<std::overflow_error>([&] { (void)(hi * hi); });
    must_throw<std::overflow_error>([&] { (void)(hi / lo); });
    must_throw<std::overflow_error>([&] { (void)(hi * 2); });
}

} // namespace

int main() {
    test<1>();
    test<3>();
    test<7>();
    test<16>();
    test<32>();
    test<37>();
    test<64>();
    test<100>();
    std::cout << "Hybrid BFP tests passed\n";
}
