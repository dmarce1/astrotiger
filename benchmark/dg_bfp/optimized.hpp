#pragma once

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <stdexcept>

#if defined(__AVX512F__)
#include <immintrin.h>
#endif

#include "fused.hpp"

namespace fused_dg::optimized {

#if defined(__AVX512F__)
// One group of eight cells. The value is (high + low / 2^32) * 2^base.
// Low can be signed when an odd part is subtracted from an even part.
struct Sum {
    __m512i high, low;
};
using Groups = std::array<Sum, Block::width / 8>;

inline __m512i widen(Block const& x, int k) {
    return _mm512_cvtepi32_epi64(
        _mm256_loadu_si256(reinterpret_cast<__m256i const*>(x.mantissa.data() + 8 * k)));
}

inline Sum split(__m512i p, int d) {
    auto const low = _mm512_sll_epi64(p, _mm_cvtsi32_si128(32 - d));
    return {_mm512_sra_epi64(p, _mm_cvtsi32_si128(d)),
        _mm512_and_si512(low, _mm512_set1_epi64(0xffffffffu))};
}

inline __m512i multiply(__m512i x, Weight w) {
    return _mm512_mul_epi32(x, _mm512_set1_epi64(w.m));
}

inline Sum product(__m512i x, Weight w, int d) {
    return split(multiply(x, w), d);
}

// The largest allowed mantissa is odd. Its upper half tie rounds up, so
// T(s) is the first magnitude that needs a shift larger than s. Both
// thresholds are integral and apply directly to floor(abs(value)).
template <int s, bool conservative = false>
inline bool matchesShift(__m512i peaks) {
    static_assert(s >= 2 && s <= 32);
    constexpr auto upper = std::int64_t(0xffffffffu) << (s - 1);
    auto const enough = _mm512_cmpge_epi64_mask(peaks, _mm512_set1_epi64(upper / 2 + conservative));
    auto const overflow = _mm512_cmpge_epi64_mask(peaks, _mm512_set1_epi64(upper));
    return enough != 0 && overflow == 0;
}

// Make the shift an immediate operand and expose the caller's live vectors
// to the stores. A captured writer can otherwise escape into a separate call.
template <int s, bool whole, bool conservative = false>
[[gnu::always_inline]] inline bool writePredicted(
    Block& out, int base, __m512i peaks, __m512i const (&high)[4], __mmask8 const (&fraction)[4]) {
    if (!matchesShift<s, conservative>(peaks) || base + s < INT16_MIN || base + s > INT16_MAX) {
        return false;
    }
    auto const bias = _mm512_set1_epi64((std::int64_t(1) << (s - 1)) - 1);
    auto const parity = _mm512_set1_epi64(std::int64_t(1) << s);
    auto const one = _mm512_set1_epi64(1);
    for (int k = 0; k < 4; ++k) {
        auto up = _mm512_test_epi64_mask(high[k], parity);
        if constexpr (!whole) {
            up |= fraction[k];
        }
        auto const t = _mm512_add_epi64(high[k], bias);
        auto const q = _mm512_srai_epi64(_mm512_mask_add_epi64(t, up, t, one), s);
        _mm256_storeu_si256(
            reinterpret_cast<__m256i*>(out.mantissa.data() + 8 * k), _mm512_cvtepi64_epi32(q));
    }
    out.exponent = std::int16_t(base + s);
    return true;
}

enum class Peak { corrected, deferred, nonnegative };

[[gnu::always_inline]] inline __m512i peakGroups(__m512i const (&magnitude)[4]) {
    auto const a = _mm512_max_epi64(magnitude[0], magnitude[1]);
    auto const b = _mm512_max_epi64(magnitude[2], magnitude[3]);
    return _mm512_max_epi64(a, b);
}

// Commit exactly once to the caller's block. No output write precedes the
// last check that might require exact alignment or exponent handling.
template <bool whole, bool predict = false, int fixed = 0, Peak mode = Peak::corrected>
[[gnu::always_inline]] inline bool finish(Block& out, Groups const& sum, int base) {
    auto const zero = _mm512_setzero_si512();
    auto const one = _mm512_set1_epi64(1);
    __m512i high[4], magnitude[4];
    __mmask8 fraction[4]{};
    for (int k = 0; k < 4; ++k) {
        high[k] = sum[k].high;
        if constexpr (whole) {
            magnitude[k] = _mm512_abs_epi64(high[k]);
        } else if constexpr (mode == Peak::nonnegative) {
            // The unsigned flux row has no carry. Its low word holds the
            // two residual bits of the endpoint product.
            magnitude[k] = high[k];
            fraction[k] = _mm512_test_epi64_mask(sum[k].low, _mm512_set1_epi64(3));
        } else {
            // An arithmetic shift propagates both carry and borrow. The
            // bottom 32 bits then describe a nonnegative fractional part.
            high[k] = _mm512_add_epi64(high[k], _mm512_srai_epi64(sum[k].low, 32));
            fraction[k] = _mm512_test_epi64_mask(sum[k].low, _mm512_set1_epi64(0xffffffffu));
            if constexpr (mode == Peak::deferred) {
                magnitude[k] = _mm512_abs_epi64(high[k]);
            } else {
                auto const neg = _mm512_cmplt_epi64_mask(high[k], zero);
                magnitude[k] = _mm512_abs_epi64(
                    _mm512_mask_add_epi64(high[k], neg & fraction[k], high[k], one));
            }
        }
    }
    auto peaks = peakGroups(magnitude);
    if constexpr (fixed != 0) {
        // For h = floor(value), A = max |h| overestimates the true
        // floored peak by at most one. Require A > T(s-1) and A < T(s).
        if (writePredicted<fixed, whole, mode == Peak::deferred>(
                out, base, peaks, high, fraction)) {
            return true;
        }
        // The odd analysis row has two common shifts, in adjacent binades.
        if constexpr (fixed == 26) {
            if (writePredicted<25, whole>(out, base, peaks, high, fraction)) {
                return true;
            }
        }
    }
    if constexpr (mode == Peak::deferred) {
        static_assert(!whole && (fixed == 29 || fixed == 32));
        for (int k = 0; k < 4; ++k) {
            auto const neg = _mm512_cmplt_epi64_mask(high[k], zero);
            magnitude[k] =
                _mm512_mask_sub_epi64(magnitude[k], neg & fraction[k], magnitude[k], one);
        }
        peaks = peakGroups(magnitude);
    }
    auto const write = [&](int s) {
        auto const bias = _mm512_set1_epi64((std::int64_t(1) << (s - 1)) - 1);
        auto const parity = _mm512_set1_epi64(std::int64_t(1) << s);
        auto const shift = _mm_cvtsi32_si128(s);
        for (int k = 0; k < 4; ++k) {
            auto const up = fraction[k] | _mm512_test_epi64_mask(high[k], parity);
            auto const biased = _mm512_add_epi64(high[k], bias);
            auto const rounded =
                _mm512_sra_epi64(_mm512_mask_add_epi64(biased, up, biased, one), shift);
            _mm256_storeu_si256(reinterpret_cast<__m256i*>(out.mantissa.data() + 8 * k),
                _mm512_cvtepi64_epi32(rounded));
        }
        out.exponent = std::int16_t(base + s);
    };
    if constexpr (predict) {
        // The dominant constant mode commonly determines the output scale.
        // Check each mirrored result independently, including exponent limits.
        constexpr int guess = whole ? 30 : 29;
        if (matchesShift<guess>(peaks) && base + guess >= INT16_MIN && base + guess <= INT16_MAX) {
            write(guess);
            return true;
        }
    }
    auto const peak = std::uint64_t(_mm512_reduce_max_epi64(peaks));
    if (peak < (1ull << 31)) [[unlikely]] {
        if (peak || (fraction[0] | fraction[1] | fraction[2] | fraction[3])) {
            return false;
        }
        out = {};
        return true;
    }
    int const s = rightShift(peak);
    if (base + s < INT16_MIN || base + s > INT16_MAX) [[unlikely]] {
        return false;
    }
    write(s);
    return true;
}
#endif

// Synthesis at a pair of mirrored Lobatto nodes. The constant weight is 1,
// the linear weight changes sign and the quadratic weight is even. All
// destinations are distinct from each other and from the inputs.
template <bool endpoints, std::size_t N, bool predict = false, bool specialized = false,
    bool defer = false>
[[gnu::noinline]] void pair(Block& minus, Block& plus, std::array<Block const*, N> const& x,
    Weight const* negative, Weight const* positive) {
    static_assert(N == 2 || N == 3);
#if defined(__AVX512F__)
    int const e0 = x[0]->exponent;
    int const e1 = x[1]->exponent + (endpoints ? 0 : positive[1].e);
    int const e2 = N == 3 ? x[2]->exponent + (endpoints ? 0 : positive[2].e) : e1;
    // Endpoints have weights (1, ±1, 1). Up to three 31-bit magnitudes
    // shifted by at most 30 fit exactly in a signed 64-bit lane.
    int const base = endpoints ? std::max({e0, e1, e2}) - 30 : std::max({e0 - 30, e1, e2}) + 1;
    if (e0 >= base && (endpoints ? std::min(e1, e2) >= base : base - std::min(e1, e2) <= 32)) {
        Groups left, right;
        for (int k = 0; k < 4; ++k) {
            auto even = _mm512_sll_epi64(widen(*x[0], k), _mm_cvtsi32_si128(e0 - base));
            auto const linear = widen(*x[1], k);
            if constexpr (endpoints) {
                if constexpr (N == 3) {
                    even = _mm512_add_epi64(
                        even, _mm512_sll_epi64(widen(*x[2], k), _mm_cvtsi32_si128(e2 - base)));
                }
                auto const odd = _mm512_sll_epi64(linear, _mm_cvtsi32_si128(e1 - base));
                left[k].high = _mm512_sub_epi64(even, odd);
                right[k].high = _mm512_add_epi64(even, odd);
            } else {
                auto low = _mm512_setzero_si512();
                if constexpr (N == 3) {
                    auto const q = product(widen(*x[2], k), positive[2], base - e2);
                    even = _mm512_add_epi64(even, q.high);
                    low = q.low;
                }
                auto const odd = product(linear, positive[1], base - e1);
                left[k] = {_mm512_sub_epi64(even, odd.high), _mm512_sub_epi64(low, odd.low)};
                right[k] = {_mm512_add_epi64(even, odd.high), _mm512_add_epi64(low, odd.low)};
            }
        }
        constexpr int fixed = specialized ? (endpoints ? 30 : 29) : 0;
        constexpr auto mode = defer && !endpoints ? Peak::deferred : Peak::corrected;
        if (!finish<endpoints, predict, fixed, mode>(minus, left, base)) [[unlikely]] {
            minus = exact(x, negative);
        }
        if (!finish<endpoints, predict, fixed, mode>(plus, right, base)) [[unlikely]] {
            plus = exact(x, positive);
        }
        return;
    }
#endif
    minus = exact(x, negative);
    plus = exact(x, positive);
}

#if defined(__AVX512F__)
// Combine products before splitting when their scales agree. A sum of
// two products fits since 2 * INT32_MAX^2 < INT64_MAX. Pairing the
// original mantissas instead could require a signed 33-bit operand.
[[gnu::always_inline]] inline void accumulatePair(
    Groups& sum, Block const& a, Block const& b, Weight wa, Weight wb, int da, int db) {
    if (da == db) {
        for (int k = 0; k < 4; ++k) {
            auto const p = _mm512_add_epi64(multiply(widen(a, k), wa), multiply(widen(b, k), wb));
            auto const term = split(p, da);
            sum[k].high = _mm512_add_epi64(sum[k].high, term.high);
            sum[k].low = _mm512_add_epi64(sum[k].low, term.low);
        }
    } else {
        for (int k = 0; k < 4; ++k) {
            auto const x = product(widen(a, k), wa, da);
            auto const y = product(widen(b, k), wb, db);
            sum[k].high = _mm512_add_epi64(sum[k].high, _mm512_add_epi64(x.high, y.high));
            sum[k].low = _mm512_add_epi64(sum[k].low, _mm512_add_epi64(x.low, y.low));
        }
    }
}
#endif

// The projection rows have different scales. Use their individual exponent
// bounds and write each normalized result into its final slot.
template <bool mirrored = false>
[[gnu::noinline]] inline void projectRow(
    Block& out, std::array<Block const*, 4> const& x, Weight const* w) {
#if defined(__AVX512F__)
    int e[4];
    for (int i = 0; i < 4; ++i) {
        e[i] = x[i]->exponent + w[i].e;
    }
    int const base = std::max({e[0], e[1], e[2], e[3]}) + 1;
    if (base - std::min({e[0], e[1], e[2], e[3]}) <= 32) {
        Groups sum{};
        if constexpr (mirrored) {
            accumulatePair(sum, *x[0], *x[3], w[0], w[3], base - e[0], base - e[3]);
            accumulatePair(sum, *x[1], *x[2], w[1], w[2], base - e[1], base - e[2]);
        } else {
            for (int i = 0; i < 4; ++i) {
                for (int k = 0; k < 4; ++k) {
                    auto const p = product(widen(*x[i], k), w[i], base - e[i]);
                    sum[k].high = _mm512_add_epi64(sum[k].high, p.high);
                    sum[k].low = _mm512_add_epi64(sum[k].low, p.low);
                }
            }
        }
        if (finish<false>(out, sum, base)) {
            return;
        }
    }
#endif
    out = exact(x, w);
}

// Quantized magnitudes in (outer, inner) order for the four Lobatto rows.
// volume.hpp verifies the coefficients and signs against the DG matrices.
template <bool derivative, bool odd>
inline constexpr auto weights = [] {
    if constexpr (derivative) {
        if constexpr (odd) {
            return std::array{Weight{1342177280, -30}, Weight{1500599818, -29}};
        } else {
            return std::array{Weight{1073741824, -32}, Weight{1342177280, -30}};
        }
    } else if constexpr (odd) {
        return std::array{Weight{1073741824, -32}, Weight{1200479854, -31}};
    } else {
        return std::array{Weight{1431655765, -34}, Weight{1789569707, -32}};
    }
}();

template <bool derivative, bool odd, bool defer = false>
[[gnu::noinline]] void projectFixed(
    Block& out, std::array<Block const*, 4> const& x, Weight const* w) {
#if defined(__AVX512F__)
    int const e = x[0]->exponent;
    if (e == x[1]->exponent && e == x[2]->exponent && e == x[3]->exponent) {
        constexpr auto coeff = weights<derivative, odd>;
        constexpr int scale = derivative ? (odd ? -28 : -2) : (odd ? -30 : -32);
        constexpr int shift = derivative ? 0 : (odd ? 26 : 32);
        Groups sum;
        for (int k = 0; k < 4; ++k) {
            auto const a = widen(*x[0], k);
            auto const b = widen(*x[1], k);
            auto const c = widen(*x[2], k);
            auto const d = widen(*x[3], k);
            if constexpr (odd) {
                // Both quantized outer weights are divisible by four and
                // both inner weights by two. Never narrow a 33-bit difference.
                static_assert(coeff[0].e == scale - 2 && coeff[1].e == scale - 1);
                static_assert(coeff[0].m / 4 == (derivative ? 5 << 26 : 1 << 28) &&
                    coeff[0].m % 4 == 0 && coeff[1].m % 2 == 0);
                constexpr Weight inner{coeff[1].m / 2, scale};
                auto const q = _mm512_sub_epi64(multiply(c, inner), multiply(b, inner));
                auto p = _mm512_sub_epi64(d, a);
                if constexpr (derivative) {
                    p = _mm512_add_epi64(p, _mm512_slli_epi64(p, 2));
                }
                sum[k].high = _mm512_add_epi64(q, _mm512_slli_epi64(p, derivative ? 26 : 28));
            } else if constexpr (derivative) {
                static_assert(coeff[0].m == 1 << 30 && coeff[0].e == scale - 30 &&
                    coeff[1].m == 5 << 28 && coeff[1].e == scale - 28);
                auto const p = _mm512_add_epi64(a, d);
                auto const q = _mm512_add_epi64(b, c);
                sum[k].high = _mm512_add_epi64(p, _mm512_add_epi64(q, _mm512_slli_epi64(q, 2)));
            } else {
                // H = floor(A/4) + B. Keep the two residual bits of A for
                // ties and negative peaks. |H| <= 2^63 - 3*2^30, including
                // negative inputs, leaving room for the shift-32 bias.
                static_assert(coeff[0].e == scale - 2 && coeff[1].e == scale);
                auto const outer = _mm512_add_epi64(multiply(a, coeff[0]), multiply(d, coeff[0]));
                auto const inner = _mm512_add_epi64(multiply(b, coeff[1]), multiply(c, coeff[1]));
                auto const p = split(outer, 2);
                sum[k] = {_mm512_add_epi64(p.high, inner), p.low};
            }
        }
        constexpr auto mode = defer && !derivative && !odd ? Peak::deferred : Peak::corrected;
        if (finish < derivative || odd, false, shift, mode > (out, sum, e + scale)) {
            return;
        }
        out = exact(x, w);
        return;
    }
#endif
    projectRow<true>(out, x, w);
}

// Only the first analysis line, immediately after squareHalf. Each
// mantissa is in [0, INT32_MAX], so the pair sums fit uint32_t and
// differences fit int32_t. Keep both rows' normalization independent.
[[gnu::noinline]] inline void projectFlux(Block& even, Block& odd,
    std::array<Block const*, 4> const& x, Weight const* wEven, Weight const* wOdd) {
#if defined(__AVX512F__)
    int const e = x[0]->exponent;
    if (e == x[1]->exponent && e == x[2]->exponent && e == x[3]->exponent) {
        constexpr auto a = weights<false, false>;
        constexpr auto b = weights<false, true>;
        static_assert(a[0].e == -34 && a[1].e == -32);
        static_assert(b[0].m == 1 << 30 && b[0].e == -32 && b[1].m % 2 == 0 && b[1].e == -31);
        Groups evenSum, oddSum;
        for (int k = 0; k < 4; ++k) {
            auto const left = widen(*x[0], k);
            auto const right = widen(*x[3], k);
            auto const lo = widen(*x[1], k);
            auto const hi = widen(*x[2], k);
            auto const p =
                _mm512_mul_epu32(_mm512_add_epi32(left, right), _mm512_set1_epi64(a[0].m));
            auto const q = _mm512_mul_epu32(_mm512_add_epi32(lo, hi), _mm512_set1_epi64(a[1].m));
            evenSum[k] = {_mm512_add_epi64(_mm512_srli_epi64(p, 2), q), p};
            auto const u = _mm512_slli_epi64(_mm512_sub_epi64(right, left), 28);
            auto const v =
                _mm512_mul_epi32(_mm512_sub_epi32(hi, lo), _mm512_set1_epi64(b[1].m / 2));
            oddSum[k].high = _mm512_add_epi64(u, v);
        }
        if (!finish<false, false, 32, Peak::nonnegative>(even, evenSum, e - 32)) [[unlikely]] {
            even = exact(x, wEven);
        }
        if (!finish<true, false, 26>(odd, oddSum, e - 30)) [[unlikely]] {
            odd = exact(x, wOdd);
        }
        return;
    }
#endif
    projectRow<true>(even, x, wEven);
    projectRow<true>(odd, x, wOdd);
}

[[gnu::always_inline]] inline void genericFlux(Block& x) {
    x.assign_product(x, x);
    if (x.exponent == INT16_MIN) {
        throw std::underflow_error("BFP flux");
    }
    if (x.exponent != 0 ||
        std::any_of(x.mantissa.begin(), x.mantissa.end(), [](auto v) { return v != 0; })) {
        --x.exponent;
    }
}

inline void squareHalf(Block& x) {
#if defined(__AVX512F__)
    auto const a = _mm512_abs_epi32(_mm512_loadu_si512(x.mantissa.data()));
    auto const b = _mm512_abs_epi32(_mm512_loadu_si512(x.mantissa.data() + 16));
    auto const peaks = _mm512_max_epi32(a, b);
    // The smallest m with m^2 >= (2^32 - 1) * 2^29. A normalized
    // nonzero block needs exactly 30 or 31 bits of right shift.
    constexpr std::int64_t cutoff = 1518500250;
    constexpr std::int64_t limit = std::int64_t(0xffffffffu) << 29;
    static_assert((cutoff - 1) * (cutoff - 1) < limit && cutoff * cutoff >= limit);
    int const s = 30 + (_mm512_cmpge_epi32_mask(peaks, _mm512_set1_epi32(cutoff)) != 0);
    int const e = 2 * int(x.exponent) + s;
    if (_mm512_cmpge_epi32_mask(peaks, _mm512_set1_epi32(1 << 30)) && e > INT16_MIN &&
        e <= INT16_MAX) {
        // A shift-30 tie would have 29 trailing zero bits, impossible
        // for a square. A shift-31 tie has an odd square times 2^30.
        // Odd squares are 1 mod 4, so its truncated quotient is even.
        auto const bias = _mm512_set1_epi64((std::int64_t(1) << (s - 1)) - 1);
        auto const count = _mm_cvtsi32_si128(s);
        for (int k = 0; k < 4; ++k) {
            auto const m = widen(x, k);
            auto const square = _mm512_mul_epi32(m, m);
            auto const q = _mm512_srl_epi64(_mm512_add_epi64(square, bias), count);
            _mm256_storeu_si256(
                reinterpret_cast<__m256i*>(x.mantissa.data() + 8 * k), _mm512_cvtepi64_epi32(q));
        }
        x.exponent = std::int16_t(e - 1);
        return;
    }
#endif
    genericFlux(x);
}

}    // namespace fused_dg::optimized
