#include <array>
#include <cstddef>
#include <cstdint>
#include <functional>
#include <iostream>
#include <limits>
#include <random>
#include <stdexcept>
#include <type_traits>

#ifdef BFP_COMPARE_HYBRID
#include <baseline/bfp.hpp>
#endif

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

// The destination can overlap either argument. Test the same block in all
// three roles as well as independently allocated storage.
template <class H, class F, class Ref>
void check_alias(H const &a, H const &b, F apply, Ref reference) {
    H const result = reference(a, b);
    H out;
    std::invoke(apply, out, a, b);
    same(out, result);
    out = a;
    std::invoke(apply, out, out, b);
    same(out, result);
    out = b;
    std::invoke(apply, out, a, out);
    same(out, result);
    out = a;
    std::invoke(apply, out, out, out);
    same(out, reference(a, a));
}

template <class H>
void direct_cases() {
    constexpr auto N = H::width;
    // Move the only large negative lane through every vector and scalar tail.
    std::array<double, N> x;
    std::array<float, N> y;
    for (std::size_t lane = 0; lane < N; ++lane) {
        x.fill(0.25);
        y.fill(0.125f);
        x[lane] = -2.0;
        y[lane] = -0.5f;
        H a, b;
        a.assign(x.data());
        b.assign(y.data());
        if (a.exponent != -29 || b.exponent != -31 ||
            a.mantissa[lane] != -(1 << 30) || b.mantissa[lane] != -(1 << 30))
            throw std::runtime_error("missed negative peak");
        auto const check = [&](auto const &lhs, auto const &rhs) {
            H out;
            same(out.assign_product(a, 1.625f), lhs * 1.625f);
            same(out.assign_quotient(a, -37), lhs / -37);
            same(out.assign_sum(a, b), lhs + rhs);
            same(out.assign_difference(a, b), lhs - rhs);
            same(out.assign_product(a, b), lhs * rhs);
            same(out.assign_quotient(a, b), lhs / rhs);
        };
#ifdef BFP_COMPARE_HYBRID
        using Old = baseline::hybrid_block<N>;
        check(Old(x), Old(y));
#else
        check(a, b);
#endif
        if (lane != N - 1) continue;
        auto const aliases = [](H const &u, H const &v) {
            check_alias(u, v, &H::assign_sum, [](auto const &l, auto const &r) { return l + r; });
            check_alias(u, v, &H::assign_difference, [](auto const &l, auto const &r) { return l - r; });
            check_alias(u, v, [](auto &d, auto const &l, auto const &r) { d.assign_product(l, r); },
                        [](auto const &l, auto const &r) { return l * r; });
            check_alias(u, v, [](auto &d, auto const &l, auto const &r) { d.assign_quotient(l, r); },
                        [](auto const &l, auto const &r) { return l / r; });
        };
        aliases(a, b);
        b.exponent += 48;
        aliases(a, b);
        aliases(b, a);
    }

    H const hi = filled<H>(1 << 30, INT16_MAX);
    H out = hi;
    must_throw<std::overflow_error>([&] { out += out; });
    same(out, hi);
    must_throw<std::overflow_error>([&] { out *= 2; });
    same(out, hi);
    H bad = hi;
    bad.mantissa.back() = 0;
    must_throw<std::domain_error>([&] { out /= bad; });
    same(out, hi);
    must_throw<std::domain_error>([&] { out /= -0.0; });
    same(out, hi);
    x.back() = std::numeric_limits<double>::quiet_NaN();
    must_throw<std::domain_error>([&] { out.assign(x.data()); });
    same(out, hi);
    out *= 0;
    same(out, H{});
}

template <std::size_t N>
void test() {
    using H = bfp::hybrid_block<N>;
    using I = bfp::integer_block<N>;
    using D = bfp::block<N>;
    static_assert(sizeof(H) == sizeof(I) && sizeof(H) == sizeof(D));
    static_assert(std::is_trivially_copyable_v<H>);
    near_ties<H>();
    direct_cases<H>();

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
#ifdef BFP_COMPARE_HYBRID
        baseline::hybrid_block<N> const original_a(x), original_b(y);
        same(a, original_a);
        same(b, original_b);
        H direct;
        same(direct.assign_sum(a, b), original_a + original_b);
        same(direct.assign_difference(a, b), original_a - original_b);
        same(direct.assign_product(a, b), original_a * original_b);
        same(direct.assign_quotient(a, b), original_a / original_b);
#endif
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
#ifdef BFP_COMPARE_HYBRID
            same(direct.assign_product(a, s), original_a * s);
            same(direct.assign_quotient(a, s), original_a / s);
#endif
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
