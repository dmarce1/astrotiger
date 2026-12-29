#pragma once

#include <algorithm>
#include <array>
#include <bit>
#include <cstddef>
#include <cstdint>
#include <stdexcept>

#include <bfp/bfp.hpp>
#include <boost/multiprecision/cpp_int.hpp>
#if defined(__AVX512F__)
#include <immintrin.h>
#endif

namespace fused_dg {
using Block = bfp::integer_block<32>;

struct Weight {
    std::int32_t m;
    std::int16_t e;
};

inline Weight weight(double a) {
    auto const b = bfp::integer_block<1>::load(&a);
    return {b.mantissa[0], b.exponent};
}

// Exact alignment from the least significant product bit. This is also
// the portable implementation and the reference for the vector path.
template <std::size_t N>
[[gnu::noinline]] Block exact(std::array<Block const*, N> const& x, Weight const* w) {
    static_assert(N >= 1 && N <= 4);
    using boost::multiprecision::cpp_int;
    int base = INT32_MAX;
    for (std::size_t i = 0; i < N; ++i) {
        if (w[i].m) {
            base = std::min(base, x[i]->exponent + w[i].e);
        }
    }
    if (base == INT32_MAX) {
        return {};
    }
    std::array<cpp_int, Block::width> values{};
    cpp_int peak = 0;
    for (std::size_t j = 0; j < Block::width; ++j) {
        for (std::size_t i = 0; i < N; ++i) {
            auto const p = std::int64_t(x[i]->mantissa[j]) * w[i].m;
            if (p != 0) {
                values[j] += cpp_int(p) << (x[i]->exponent + w[i].e - base);
            }
        }
        if (abs(values[j]) > peak) {
            peak = abs(values[j]);
        }
    }
    if (!peak) {
        return {};
    }
    int shift = std::max(int(boost::multiprecision::msb(peak)) - 30, INT16_MIN - base);
    // A half-way carry to 2^31 also requires another exponent bit.
    if (shift > 0 && peak >= (cpp_int(0xffffffffu) << (shift - 1))) {
        ++shift;
    }
    if (base + shift > INT16_MAX) {
        throw std::overflow_error("BFP dot overflow");
    }
    Block result;
    bool nonzero = false;
    for (std::size_t j = 0; j < Block::width; ++j) {
        cpp_int const a = abs(values[j]);
        cpp_int m;
        if (shift <= 0) {
            m = a << -shift;
        } else {
            m = a >> shift;
            cpp_int const remainder = a - (m << shift);
            cpp_int const half = cpp_int(1) << (shift - 1);
            if (remainder > half || (remainder == half && bit_test(m, 0))) {
                ++m;
            }
        }
        auto const q = m.convert_to<std::int32_t>();
        result.mantissa[j] = values[j] < 0 ? -q : q;
        nonzero |= q != 0;
    }
    result.exponent = nonzero ? std::int16_t(base + shift) : 0;
    return result;
}

#if defined(__AVX512F__)
// Used only for peaks >= 2^31 and < 2^63.
inline int rightShift(std::uint64_t peak) {
    int const s = std::bit_width(peak) - 31;
    return s + (peak >= (std::uint64_t(0xffffffffu) << (s - 1)));
}
#endif

// One BFP coefficient per input block. Inputs follow bfp's invariant that
// magnitudes never exceed INT32_MAX. The result rounds once, ties to even.
template <std::size_t N>
[[gnu::noinline]] Block fused(std::array<Block const*, N> const& x, Weight const* w) {
    static_assert(N >= 1 && N <= 4);
#if defined(__AVX512F__)
    // Split each aligned product into an arithmetic high part and 32
    // low bits, with bit zero of the high part at base. The leading
    // headroom bit keeps four (2^31-1)^2 products in signed range.
    int base = x[0]->exponent + w[0].e;
    int bottom = base;
    for (std::size_t i = 1; i < N; ++i) {
        int const e = x[i]->exponent + w[i].e;
        base = std::max(base, e);
        bottom = std::min(bottom, e);
    }
    ++base;
    if (base - bottom > 32) [[unlikely]] {
        return exact(x, w);
    }
    __m512i high[4]{}, low[4]{};
    auto const mask = _mm512_set1_epi64(0xffffffffu);
    for (std::size_t i = 0; i < N; ++i) {
        int const d = base - x[i]->exponent - w[i].e;
        auto const scale = _mm512_set1_epi64(w[i].m);
        auto const right = _mm_cvtsi32_si128(d);
        auto const left = _mm_cvtsi32_si128(32 - d);
        for (int k = 0; k < 4; ++k) {
            auto const lanes =
                _mm256_loadu_si256(reinterpret_cast<__m256i const*>(x[i]->mantissa.data() + 8 * k));
            auto const p = _mm512_mul_epi32(_mm512_cvtepi32_epi64(lanes), scale);
            high[k] = _mm512_add_epi64(high[k], _mm512_sra_epi64(p, right));
            auto const bits = _mm512_and_si512(_mm512_sll_epi64(p, left), mask);
            low[k] = _mm512_add_epi64(low[k], bits);
        }
    }
    // The low sum occupies at most 34 bits. Propagate the carry once.
    // For -a+fraction the integer part of the magnitude is a-1.
    auto const zero = _mm512_setzero_si512();
    auto const one = _mm512_set1_epi64(1);
    __mmask8 fraction[4]{};
    __m512i magnitude[4];
    for (int k = 0; k < 4; ++k) {
        high[k] = _mm512_add_epi64(high[k], _mm512_srli_epi64(low[k], 32));
        fraction[k] = _mm512_test_epi64_mask(low[k], mask);
        auto const negative = _mm512_cmplt_epi64_mask(high[k], zero);
        magnitude[k] =
            _mm512_abs_epi64(_mm512_mask_add_epi64(high[k], negative & fraction[k], high[k], one));
    }
    auto const a = _mm512_max_epi64(magnitude[0], magnitude[1]);
    auto const b = _mm512_max_epi64(magnitude[2], magnitude[3]);
    auto const peak = std::uint64_t(_mm512_reduce_max_epi64(_mm512_max_epi64(a, b)));
    // For a positive right shift the carry threshold is an integer in
    // this scale. Cancellation into the low chunk uses the full oracle.
    if (peak < (1ull << 31)) [[unlikely]] {
        if (peak == 0 && !(fraction[0] | fraction[1] | fraction[2] | fraction[3])) {
            return {};
        }
        return exact(x, w);
    }
    int const s = rightShift(peak);
    if (base + s < INT16_MIN || base + s > INT16_MAX) [[unlikely]] {
        return exact(x, w);
    }
    auto const bias = _mm512_set1_epi64((std::int64_t(1) << (s - 1)) - 1);
    auto const shift = _mm_cvtsi32_si128(s);
    auto const parity = _mm512_set1_epi64(std::int64_t(1) << s);
    Block result;
    for (int k = 0; k < 4; ++k) {
        // At a half integer round up if the quotient is odd or if any
        // retained fractional bit places the exact sum above the tie.
        auto const up = fraction[k] | _mm512_test_epi64_mask(high[k], parity);
        auto const biased = _mm512_add_epi64(high[k], bias);
        auto const rounded =
            _mm512_sra_epi64(_mm512_mask_add_epi64(biased, up, biased, one), shift);
        _mm256_storeu_si256(reinterpret_cast<__m256i*>(result.mantissa.data() + 8 * k),
            _mm512_cvtepi64_epi32(rounded));
    }
    result.exponent = std::int16_t(base + s);
    return result;
#else
    return exact(x, w);
#endif
}

}    // namespace fused_dg
