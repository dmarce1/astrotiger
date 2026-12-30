#include <array>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <iostream>
#include <limits>
#include <new>
#include <random>
#include <stdexcept>

#if defined(__linux__)
#include <sys/mman.h>
#include <unistd.h>
#endif

#include <bfp/bfp.hpp>

namespace {

// An ordinary unmasked load or store beyond the last lane must fault on
// Linux, even if the assembly discards the extra values before returning.
template <class T>
struct at_boundary {
#if defined(__linux__)
    std::size_t const page = std::size_t(sysconf(_SC_PAGESIZE));
    void * const mem = mmap(nullptr, page * 2, PROT_READ | PROT_WRITE,
                            MAP_PRIVATE | MAP_ANONYMOUS, -1, 0);

    T &place() {
        if (mem == MAP_FAILED) throw std::runtime_error("mmap failed");
        auto *end = static_cast<char *>(mem) + page;
        if (page < sizeof(T) || mprotect(end, page, PROT_NONE)) {
            munmap(mem, page * 2);
            throw std::runtime_error("guard page unavailable");
        }
        return *new (end - sizeof(T)) T{};
    }
    T &value = place();
    ~at_boundary() {
        value.~T();
        munmap(mem, page * 2);
    }
#else
    T value{};
#endif
    at_boundary() = default;
    at_boundary(at_boundary const &) = delete;
    at_boundary &operator=(at_boundary const &) = delete;
};

template <class A, class B>
void same(A const &a, B const &b, char const *op) {
    if (a.exponent != b.exponent || a.mantissa != b.mantissa) throw std::runtime_error(op);
}

template <class Error, class B, class F>
void rejected(B &out, F apply) {
    B const before = out;
    try {
        apply();
    } catch (Error const &) {
        same(out, before, "destination changed after exception");
        return;
    }
    throw std::runtime_error("missing exception");
}

template <class A, class H, class S>
void scalar(A const &a, H const &h, S factor) {
    A v = a;
    same(v *= factor, h * factor, "scalar multiply");
    v = a;
    same(v /= factor, h / factor, "scalar divide");
}

template <std::size_t N>
void test() {
#ifdef BFP_TEST_SIMD
    static_assert(bfp::experimental_simd_available);
    using A = bfp::simd_hybrid_block<N>;
#else
    using A = bfp::asm_hybrid_block<N>;
#endif
    using H = bfp::hybrid_block<N>;
    static_assert(sizeof(A) == sizeof(H));
    at_boundary<std::array<double, N>> doubles;
    at_boundary<std::array<float, N>> floats;
    at_boundary<A> left, right, destination;
    auto &x = doubles.value;
    auto &y = floats.value;
    A &a = left.value, &b = right.value, &out = destination.value;
    H h, k;
    auto binary = [&](A &(A::*op)(A const &, A const &), H &(H::*ref)(H const &, H const &),
                      char const *name) {
        H r;
        (r.*ref)(h, k);
        same((out.*op)(a, b), r, name);
        out = a;
        same((out.*op)(out, b), r, "left alias");
        out = b;
        same((out.*op)(a, out), r, "right alias");
        out = a;
        same((out.*op)(out, out), (r.*ref)(h, h), "both inputs aliased");
    };
    auto arithmetic = [&] {
        binary(&A::assign_sum, &H::assign_sum, "block add");
        binary(&A::assign_difference, &H::assign_difference, "block subtract");
        binary(&A::assign_product, &H::assign_product, "block multiply");
        binary(&A::assign_quotient, &H::assign_quotient, "block divide");
        scalar(a, h, -37);
        scalar(a, h, 1.625f);
        scalar(a, h, -1.3123456789);
    };

    std::mt19937 rng(30761);
    constexpr std::array gaps{0, 1, -2, 15, -29, 31, -31, 32, -54};
    for (std::size_t trial = 0; trial < 2 * N + 32; ++trial) {
        for (std::size_t j = 0; j < N; ++j) {
            // Nonzero even after packing so self-division is always defined.
            x[j] = (int(rng() & 0x3fffffff) + 1.5) * 0x1p-30 * (rng() & 1 ? 1 : -1);
            y[j] = (int(rng() % 20001) - 10000 + 0.5f) * 0x1p-14f;
        }
        x[trial % N] = -1.25;
        y[trial % N] = -1.5f;
        same(a.assign(x.data()), h.assign(x.data()), "pack double");
        same(b.assign(y.data()), k.assign(y.data()), "pack float");
        k.exponent += gaps[trial % gaps.size()];
        b.exponent = k.exponent;
        arithmetic();
        a.store(y.data());
        b.store(x.data());
        auto const f = h.template to_array<float>();
        auto const d = k.template to_array<double>();
        if (std::memcmp(f.data(), y.data(), N * sizeof(float)) ||
            std::memcmp(d.data(), x.data(), N * sizeof(double)))
            throw std::runtime_error("unpack");
    }

    // Products (2^30 + 1 or 3) * 1.5 round in opposite directions.
    constexpr int u = 1 << 30;
    a.exponent = h.exponent = 0;
    b.exponent = k.exponent = -30;
    b.mantissa.fill(u + u / 2);
    k.mantissa = b.mantissa;
    for (int sign : {-1, 1}) {
        for (int delta : {1, 3}) {
            a.mantissa.fill(sign * (u + delta));
            h.mantissa = a.mantissa;
            arithmetic();
            out.assign_product(a, b);
            if (out.exponent != 0 || out.mantissa.back() != sign * (u + u / 2 + delta + 1))
                throw std::runtime_error("ties to even");
        }
    }
    // Just below a power of two, the rounded peak carries into a new exponent.
    a.mantissa.fill(INT32_MAX);
    b.mantissa.fill(u);
    a.exponent = b.exponent = 0;
    h.mantissa = a.mantissa;
    k.mantissa = b.mantissa;
    h.exponent = k.exponent = 0;
    b.exponent = k.exponent = -31;
    same(a + b, h + k, "rounded exponent carry");
    a.mantissa.fill(u + 1);
    h.mantissa = a.mantissa;
    b.exponent = k.exponent = 0;
    same(a - b, h - k, "cancellation and left shift");
    a.exponent = h.exponent = INT16_MIN;
    b.exponent = k.exponent = -61;
    a.mantissa.fill(u);
    h.mantissa = a.mantissa;
    same(a * b, h * k, "half of the least representable value");
    a.mantissa.back() = h.mantissa.back() = u + 1;
    same(a * b, h * k, "just above the underflow tie");

    a.exponent = INT16_MAX;
    b.exponent = INT16_MIN;
    out = a;
    rejected<std::overflow_error>(out, [&] { out += out; });
    rejected<std::overflow_error>(out, [&] { out *= out; });
    rejected<std::overflow_error>(out, [&] { out /= b; });
    same(b * b, A{}, "multiply underflow");
    same(b / a, A{}, "divide underflow");
    rejected<std::domain_error>(out, [&] { out /= -0.0; });
    x.back() = std::numeric_limits<double>::quiet_NaN();
    y.back() = std::numeric_limits<float>::infinity();
    rejected<std::domain_error>(out, [&] { out.assign(x.data()); });
    rejected<std::domain_error>(out, [&] { out.assign(y.data()); });
    for (auto &m : b.mantissa) {
        int const saved = m;
        m = 0;
        rejected<std::domain_error>(b, [&] { b.assign_quotient(a, b); });
        m = saved;
    }
}

} // namespace

int main() {
    test<1>();
    test<2>();
    test<3>();
    test<4>();
    test<7>();
    test<8>();
    test<9>();
    test<16>();
    test<32>();
    test<37>();
    test<64>();
    test<100>();
    std::cout << "Hybrid backend comparison tests passed\n";
}
