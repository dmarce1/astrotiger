#pragma once

#include <algorithm>
#include <array>
#include <cstdint>
#include <cstring>
#include <stdexcept>
#include <type_traits>

#if defined(__AVX512F__) && defined(__AVX512VL__) && !defined(BFP_SCALAR)
#include <immintrin.h>
#define BFP_WIDE_SIMD
#endif

#include "detail.hpp"

namespace bfp::detail {

// CPU policy for integer_block. Only the scalar setup and rare exact fallback
// require 128 bits. A normalized input never contains INT32_MIN.
struct integer_math {
    using i32 = std::int32_t;
    using i64 = std::int64_t;
    using u32 = std::uint32_t;
    using u64 = std::uint64_t;
    using u128 = __uint128_t;

    static u64 magnitude(i64 x) { return x < 0 ? -u64(x) : u64(x); }

    static int log2i(u64 n) { return 63 - __builtin_clzll(n); }

    static int log2wide(u128 n) {
        return n >> 64 ? 64 + log2i(u64(n >> 64)) : log2i(u64(n));
    }

    // Nonzero peak. Promote a half-way carry into the next binade.
    static int shift(u64 peak) {
        int const s = log2i(peak) - 30;
        return s + (s > 0 && ((peak + (u64(1) << (s - 1))) >> s) >= (u64(1) << 31));
    }

    static int limit(int s, int base) {
        if (base + s > INT16_MAX) throw std::overflow_error("bfp exponent overflow");
        return std::max(s, INT16_MIN - base);
    }

    // Arithmetic right shift, rounded to nearest with ties to even.
    static i32 round_signed(i64 x, int s) {
        if (s <= 0) return i32(x * (i64(1) << -s));
        i64 const bias = (i64(1) << (s - 1)) - 1;
        return i32((x + bias + ((x >> s) & 1)) >> s);
    }

#ifdef BFP_WIDE_SIMD
    template <std::size_t N>
    static __mmask8 mask(std::size_t i) {
        if constexpr (N % 8 == 0) return 0xff;
        return i + 8 <= N ? 0xff : (1u << (N % 8)) - 1;
    }

    static __m512i load(i32 const *p, __mmask8 k) {
        return _mm512_cvtepi32_epi64(_mm256_maskz_loadu_epi32(k, p));
    }

    static __m256i rounded(__m512i x, int s) {
        if (s <= 0) {
            return _mm512_cvtepi64_epi32(_mm512_sll_epi64(x, _mm_cvtsi32_si128(-s)));
        }
        auto const count = _mm_cvtsi32_si128(s);
        auto const odd = _mm512_and_si512(_mm512_sra_epi64(x, count), _mm512_set1_epi64(1));
        auto const bias = _mm512_set1_epi64((i64(1) << (s - 1)) - 1);
        x = _mm512_add_epi64(x, _mm512_add_epi64(bias, odd));
        return _mm512_cvtepi64_epi32(_mm512_sra_epi64(x, count));
    }
#endif

    template <class B>
    static B finish(i64 const *v, u64 peak, int base) {
        if (!peak) return {};
        int const s = limit(shift(peak), base);
        if (s >= 63 || (base + s == INT16_MIN && s > 0 && peak <= (u64(1) << (s - 1))))
            return {};
        B out(typename B::uninitialized{});
        out.exponent = std::int16_t(base + s);
        constexpr auto N = B::width;
#ifdef BFP_WIDE_SIMD
        if constexpr (N >= 4) {
            for (std::size_t i = 0; i < N; i += 8) {
                auto const k = mask<N>(i);
                auto const x = _mm512_maskz_loadu_epi64(k, v + i);
                _mm256_mask_storeu_epi32(out.mantissa.data() + i, k, rounded(x, s));
            }
            return out;
        }
#endif
        for (std::size_t i = 0; i < N; ++i) out.mantissa[i] = round_signed(v[i], s);
        return out;
    }

    // Align exactly at the smaller exponent. For gaps below 32, the
    // aligned sum and the full signed 32x32 product both fit in 63 bits.
    template <bool Multiply, bool Subtract, class B>
    static B wide(B const &a, B const &b, int base, int sa, int sb) {
        constexpr auto N = B::width;
        alignas(64) std::array<i64, N> v;
#ifdef BFP_WIDE_SIMD
        if constexpr (N >= 4) {
            auto hi = _mm512_setzero_si512();
            for (std::size_t i = 0; i < N; i += 8) {
                auto const k = mask<N>(i);
                auto x = load(a.mantissa.data() + i, k);
                auto y = load(b.mantissa.data() + i, k);
                __m512i z;
                if constexpr (Multiply) {
                    z = _mm512_mul_epi32(x, y);
                } else {
                    x = _mm512_sll_epi64(x, _mm_cvtsi32_si128(sa));
                    y = _mm512_sll_epi64(y, _mm_cvtsi32_si128(sb));
                    z = Subtract ? _mm512_sub_epi64(x, y) : _mm512_add_epi64(x, y);
                }
                hi = _mm512_max_epu64(hi, _mm512_abs_epi64(z));
                _mm512_mask_storeu_epi64(v.data() + i, k, z);
            }
            return finish<B>(v.data(), _mm512_reduce_max_epu64(hi), base);
        }
#endif
        u64 peak = 0;
        for (std::size_t i = 0; i < N; ++i) {
            i64 const x = a.mantissa[i], y = b.mantissa[i];
            if constexpr (Multiply) v[i] = x * y;
            else v[i] = x * (i64(1) << sa) + (Subtract ? -y : y) * (i64(1) << sb);
            peak = std::max(peak, magnitude(v[i]));
        }
        return finish<B>(v.data(), peak, base);
    }

    template <bool Subtract, class B>
    static B combine(B const &a, B const &b) {
        int const ea = a.exponent, eb = b.exponent;
        int const base = std::min(ea, eb);
        if (std::max(ea, eb) - base >= 32) {
            // A normalized smaller operand contributes strictly less than half a unit.
            // Canonical zero is the exception: exponent zero with all lanes zero.
            bool take_b = ea < eb;
            if (std::max(ea, eb) == 0 &&
                !int_peak<B::width>((take_b ? b : a).mantissa.data())) take_b = !take_b;
            if (!take_b) return a;
            B out = b;
            if constexpr (Subtract) {
                for (auto &m : out.mantissa) m = -m;
            }
            return out;
        }
        return wide<false, Subtract>(a, b, base, ea - base, eb - base);
    }

#if defined(BFP_WIDE_SIMD) && defined(__AVX512CD__)
    // A normalized unsigned divisor D has bit 31 set. Seed 2^63/D
    // at the midpoint of each high-byte bin, with relative error < 1/256.
    inline static constexpr auto seeds = [] {
        std::array<u32, 128> table{};
        for (unsigned i = 0; i < 128; ++i)
            table[i] = u32((u64(1) << 40) / (257 + 2 * i));
        return table;
    }();

    static __m512i reciprocal(__m512i d) {
        auto const index = _mm512_sub_epi64(_mm512_srli_epi64(d, 24), _mm512_set1_epi64(128));
        auto r = _mm512_cvtepu32_epi64(_mm512_i64gather_epi32(index, seeds.data(), 4));
        // Round both fixed-point multiplies down. Relative error after a
        // step is at most previous_error^2 + 2.01 * 2^-31. After two steps the
        // scaled quotient is low by less than three units (q < 2^31).
        for (int i = 0; i < 2; ++i) {
            auto const dr = _mm512_mul_epu32(d, r);
            auto const f = _mm512_srli_epi64(_mm512_sub_epi64(_mm512_setzero_si512(), dr), 32);
            r = _mm512_srli_epi64(_mm512_mul_epu32(r, f), 31);
        }
        return r;
    }

    template <class B>
    static bool vector_divide(B const &a, B const &b, B &out) {
        constexpr auto N = B::width;
        auto const zero = _mm512_setzero_si512();
        auto const one = _mm512_set1_epi64(1);
        auto maximum = _mm512_set1_epi32(-32);
        // floor(log2(x/y)) via leading zeros and one aligned comparison.
        for (std::size_t i = 0; i < N; i += 16) {
            __mmask16 const k = i + 16 <= N ? 0xffff : (1u << (N % 16)) - 1;
            auto const x = _mm512_abs_epi32(_mm512_maskz_loadu_epi32(k, a.mantissa.data() + i));
            auto const y = _mm512_abs_epi32(_mm512_maskz_loadu_epi32(k, b.mantissa.data() + i));
            auto const lx = _mm512_lzcnt_epi32(x);
            auto const ly = _mm512_lzcnt_epi32(y);
            auto const lt = _mm512_cmplt_epu32_mask(_mm512_sllv_epi32(x, lx),
                                                     _mm512_sllv_epi32(y, ly));
            auto const gap = _mm512_sub_epi32(ly, lx);
            auto const e = _mm512_mask_sub_epi32(gap, lt, gap, _mm512_set1_epi32(1));
            maximum = _mm512_mask_max_epi32(maximum, k, maximum, e);
        }
        int const s = 30 - _mm512_reduce_max_epi32(maximum);
        if (s > 31) {
            out = {};
            return true;
        }
        int const base = a.exponent - b.exponent;
        if (base - s < INT16_MIN) return false;
        if (base - s > INT16_MAX) throw std::overflow_error("bfp exponent overflow");
        out.exponent = std::int16_t(base - s);
        __mmask8 carry = 0;
        for (std::size_t i = 0; i < N; i += 8) {
            auto const k = mask<N>(i);
            auto const ax = load(a.mantissa.data() + i, k);
            auto const by = load(b.mantissa.data() + i, k);
            auto const x = _mm512_abs_epi64(ax);
            auto const y = _mm512_mask_mov_epi64(one, k, _mm512_abs_epi64(by));
            auto const lz = _mm512_sub_epi64(_mm512_lzcnt_epi64(y), _mm512_set1_epi64(32));
            auto const r = reciprocal(_mm512_sllv_epi64(y, lz));
            auto const right = _mm512_sub_epi64(_mm512_set1_epi64(63 - s), lz);
            auto q = _mm512_srlv_epi64(_mm512_mul_epu32(x, r), right);
            auto rem = _mm512_sub_epi64(_mm512_sll_epi64(x, _mm_cvtsi32_si128(s)),
                                        _mm512_mul_epu32(q, y));
            // Recover the exact quotient with two masked corrections.
            auto const twice = _mm512_add_epi64(y, y);
            auto const ge2 = _mm512_cmpge_epu64_mask(rem, twice);
            rem = _mm512_mask_sub_epi64(rem, ge2, rem, twice);
            q = _mm512_mask_add_epi64(q, ge2, q, _mm512_set1_epi64(2));
            auto const ge1 = _mm512_cmpge_epu64_mask(rem, y);
            rem = _mm512_mask_sub_epi64(rem, ge1, rem, y);
            q = _mm512_mask_add_epi64(q, ge1, q, one);
            auto const test = _mm512_add_epi64(_mm512_add_epi64(rem, rem), _mm512_and_si512(q, one));
            q = _mm512_mask_add_epi64(q, _mm512_cmpgt_epu64_mask(test, y), q, one);
            carry |= _mm512_cmpgt_epu64_mask(q, _mm512_set1_epi64(INT32_MAX));
            auto const neg = _mm512_cmpgt_epi64_mask(zero, _mm512_xor_si512(ax, by));
            auto const z = _mm512_mask_sub_epi64(q, neg, zero, q);
            _mm256_mask_storeu_epi32(out.mantissa.data() + i, k, _mm512_cvtepi64_epi32(z));
        }
        return !carry;
    }
#endif

    template <bool Divide, class B>
    static B product(B const &a, B const &b) {
        if constexpr (!Divide) return wide<true, false>(a, b, a.exponent + b.exponent, 0, 0);
        constexpr auto N = B::width;
        unsigned zero = 0;
        for (auto const m : b.mantissa) zero |= m == 0;
        if (zero) throw std::domain_error("zero bfp denominator");
#if defined(BFP_WIDE_SIMD) && defined(__AVX512CD__)
        if constexpr (N >= 4) {
            B out(typename B::uninitialized{});
            if (a.exponent != INT16_MIN && vector_divide(a, b, out)) return out;
        }
#endif

        // Each denominator differs. Use unsigned integer DIV for the quotient
        // and remainder, then vectorize the shared shift, rounding and signs.
        int extra = 0;
        if (a.exponent == INT16_MIN) {
            auto const hi = int_peak<N>(a.mantissa.data());
            if (!hi) return {};
            extra = 30 - log2i(hi);
        }
        alignas(64) std::array<u64, N> v;
        u64 peak = 0;
        for (std::size_t i = 0; i < N; ++i) {
            u64 const x = magnitude(a.mantissa[i]) << (33 + extra);
            u64 const y = magnitude(b.mantissa[i]);
            // The normalized peak ratio exceeds 1/2, so at least two bits
            // are discarded. Preserve a sticky bit below the rounding bit.
            v[i] = (x / y) | u64(x % y != 0);
            peak = std::max(peak, v[i]);
        }
        if (!peak) return {};
        int const base = a.exponent - b.exponent - 33 - extra;
        int const s = limit(shift(peak), base);
        if (s > 64 || peak <= (u64(1) << (s - 1))) return {};
        B out(typename B::uninitialized{});
        out.exponent = std::int16_t(base + s);
        u64 const bias = (u64(1) << (s - 1)) - 1;
#ifdef BFP_WIDE_SIMD
        if constexpr (N >= 4) {
            auto const count = _mm_cvtsi32_si128(s);
            for (std::size_t i = 0; i < N; i += 8) {
                auto const k = mask<N>(i);
                auto const x = _mm512_maskz_loadu_epi64(k, v.data() + i);
                auto const part = _mm512_srl_epi64(x, count);
                auto const rem = _mm512_and_si512(x, _mm512_set1_epi64((bias << 1) + 1));
                auto const odd = _mm512_and_si512(part, _mm512_set1_epi64(1));
                auto const up = _mm512_cmpgt_epu64_mask(_mm512_add_epi64(rem, odd),
                                                        _mm512_set1_epi64(bias + 1));
                auto const q = _mm512_mask_add_epi64(part, up, part, _mm512_set1_epi64(1));
                auto const m = _mm512_cvtepi64_epi32(q);
                auto const signs = _mm256_xor_si256(
                    _mm256_maskz_loadu_epi32(k, a.mantissa.data() + i),
                    _mm256_maskz_loadu_epi32(k, b.mantissa.data() + i));
                auto const neg = _mm256_cmpgt_epi32_mask(_mm256_setzero_si256(), signs);
                _mm256_mask_storeu_epi32(out.mantissa.data() + i, k,
                    _mm256_mask_sub_epi32(m, neg, _mm256_setzero_si256(), m));
            }
            return out;
        }
#endif
        for (std::size_t i = 0; i < N; ++i) {
            u64 const q = s == 64 ? 0 : v[i] >> s;
            u64 const rem = v[i] & ((bias << 1) + 1);
            i32 const m = i32(q + (rem + (q & 1) > bias + 1));
            out.mantissa[i] = (a.mantissa[i] ^ b.mantissa[i]) < 0 ? -m : m;
        }
        return out;
    }

    struct factor {
        u64 m;
        int e;
        bool negative;
    };

    template <class S>
    static factor split(S x) {
        factor f;
        if constexpr (std::is_integral_v<S>) {
            static_assert(sizeof(S) <= 8);
            bool const neg = x < 0;
            f = {neg ? -u64(x) : u64(x), 0, neg};
        } else {
            using U = std::conditional_t<sizeof(S) == 4, u32, u64>;
            U bits;
            std::memcpy(&bits, &x, sizeof(bits));
            constexpr int frac = sizeof(S) == 4 ? 23 : 52;
            constexpr int max_exp = sizeof(S) == 4 ? 255 : 2047;
            int const e = int(bits >> frac) & max_exp;
            if (e == max_exp) throw std::domain_error("invalid bfp scalar");
            u64 const hidden = u64(1) << frac;
            f = {(bits & (hidden - 1)) | (e ? hidden : 0),
                 std::max(1, e) - max_exp / 2 - frac, bool(bits >> (8 * sizeof(S) - 1))};
        }
        if (f.m) {
            int const trailing = __builtin_ctzll(f.m);
            f.m >>= trailing;
            f.e += trailing;
        }
        return f;
    }

    // Exact fallback for a scalar ratio n/d times 2^base. The largest
    // numerator before rescaling has at most 31 + 64 significant bits.
    template <class B>
    static B exact(B const &a, u32 hi, u64 n, u64 d, int base, bool neg) {
        u128 const peak = u128(hi) * n;
        int k = log2wide(peak) - log2i(d);
        if (k < 0 ? (peak << -k) < d : peak < (u128(d) << k)) --k;
        int s = limit(k - 30, base);
        if (s > log2wide(peak) + 1) return {};
        auto round = [&](u128 p) {
            u128 const num = s < 0 ? p << -s : p;
            u128 const den = s < 0 ? d : u128(d) << s;
            u128 const q = num / den, r = num % den;
            return u64(q + (r * 2 > den || (r * 2 == den && (q & 1))));
        };
        u64 const top = round(peak);
        if (!top) return {};
        if (top > INT32_MAX) s = limit(s + 1, base);
        B out(typename B::uninitialized{});
        out.exponent = std::int16_t(base + s);
        for (std::size_t i = 0; i < B::width; ++i) {
            i32 const m = i32(round(u128(magnitude(a.mantissa[i])) * n));
            out.mantissa[i] = ((a.mantissa[i] < 0) != neg) ? -m : m;
        }
        return out;
    }

    // A small odd multiplier fits directly in a packed 32x32 -> 64 multiply.
    template <class B>
    [[gnu::always_inline]] static B small(B const &a, u32 hi, i32 multiplier, int base) {
        u64 const peak = hi * magnitude(multiplier);
        int const s = limit(shift(peak), base);
        if (s >= 63 || (base + s == INT16_MIN && s > 0 && peak <= (u64(1) << (s - 1))))
            return {};
        B out(typename B::uninitialized{});
        out.exponent = std::int16_t(base + s);
        constexpr auto N = B::width;
#ifdef BFP_WIDE_SIMD
        if constexpr (N >= 4) {
            auto const c = _mm512_set1_epi32(multiplier);
            for (std::size_t i = 0; i < N; i += 8) {
                auto const k = mask<N>(i);
                auto const x = load(a.mantissa.data() + i, k);
                auto const p = _mm512_mul_epi32(x, c);
                _mm256_mask_storeu_epi32(out.mantissa.data() + i, k, rounded(p, s));
            }
            return out;
        }
#endif
        for (std::size_t i = 0; i < N; ++i)
            out.mantissa[i] = round_signed(i64(a.mantissa[i]) * multiplier, s);
        return out;
    }

    // A normalized 64-bit fixed-point coefficient (or reciprocal) is
    // rounded down. Dropping the low product word loses <1 unit, and the
    // reciprocal approximation contributes <1/2 unit since |x| < 2^31.
    // Only two residues can straddle a tie. Resolve these exactly.
    template <class B>
    static B large(B const &a, u32 hi, u64 n, u64 d, int base, bool neg, int bits, u64 c) {
        int const e = base + 32 - bits;
        auto const middle = [c](u64 m) { return m * (c >> 32) + ((m * u32(c)) >> 32); };
        auto const fallback = [&] { return exact(a, hi, n, d, base, neg); };
        int const s = limit(shift(middle(hi)), e);
        if (s < 2 || s > 62) return fallback();
        u64 const half = u64(1) << (s - 1);
        u64 const low = half * 2 - 1;

        B out(typename B::uninitialized{});
        out.exponent = std::int16_t(e + s);
        constexpr auto N = B::width;
#ifdef BFP_WIDE_SIMD
        if constexpr (N >= 4) {
            auto const high_word = _mm512_set1_epi64(c >> 32);
            auto const low_word = _mm512_set1_epi64(u32(c));
            auto const count = _mm_cvtsi32_si128(s);
            __mmask8 uncertain = 0;
            for (std::size_t i = 0; i < N; i += 8) {
                auto const k = mask<N>(i);
                auto const x = load(a.mantissa.data() + i, k);
                auto const m = _mm512_abs_epi64(x);
                auto const p = _mm512_add_epi64(_mm512_mul_epu32(m, high_word),
                    _mm512_srli_epi64(_mm512_mul_epu32(m, low_word), 32));
                auto const v = _mm512_add_epi64(p, _mm512_set1_epi64(half));
                auto const r = _mm512_and_si512(v, _mm512_set1_epi64(low));
                uncertain |= _mm512_cmpeq_epi64_mask(r, _mm512_setzero_si512()) |
                             _mm512_cmpeq_epi64_mask(r, _mm512_set1_epi64(low));
                auto const q = _mm512_srl_epi64(v, count);
                auto const sign = _mm512_cmpgt_epi64_mask(_mm512_setzero_si512(), x);
                auto const z = _mm512_mask_sub_epi64(q, neg ? ~sign : sign, _mm512_setzero_si512(), q);
                _mm256_mask_storeu_epi32(out.mantissa.data() + i, k, _mm512_cvtepi64_epi32(z));
            }
            if (uncertain || (e + s == INT16_MIN && middle(hi) <= half)) return fallback();
            return out;
        }
#endif
        if (e + s == INT16_MIN && middle(hi) <= half) return fallback();
        for (std::size_t i = 0; i < N; ++i) {
            i32 const m = a.mantissa[i];
            u64 const v = middle(magnitude(m)) + half;
            if ((v & low) == 0 || (v & low) == low) return fallback();
            i32 const q = i32(v >> s);
            out.mantissa[i] = ((m < 0) != neg) ? -q : q;
        }
        return out;
    }

    template <bool Divide, class B, class S>
    [[gnu::always_inline]] static B scale(B const &a, S x) {
        auto const f = split(x);
        if (!f.m) {
            if constexpr (Divide) throw std::domain_error("zero bfp divisor");
            return {};
        }
        u32 const hi = int_peak<B::width>(a.mantissa.data());
        if (!hi) return {};
        int const base = a.exponent + (Divide ? -f.e : f.e);
        if (f.m == 1 && base >= INT16_MIN && base <= INT16_MAX && hi >= (1u << 30)) {
            B out = a;
            out.exponent = std::int16_t(base);
            if (f.negative) for (auto &m : out.mantissa) m = -m;
            return out;
        }
        if (f.m == 1 || (!Divide && f.m <= INT32_MAX))
            return small(a, hi, f.negative ? -i32(f.m) : i32(f.m), base);
        // Keep the coefficient calculation visible to the caller so the
        // compiler can hoist it when a whole stream shares one scalar.
        int const bits = Divide ? 64 + log2i(f.m) : 63 - log2i(f.m);
        u64 const c = Divide ? u64((u128(1) << bits) / f.m) : f.m << bits;
        return large(a, hi, Divide ? 1 : f.m, Divide ? f.m : 1, base, f.negative, bits, c);
    }
};

} // namespace bfp::detail

#ifdef BFP_WIDE_SIMD
#undef BFP_WIDE_SIMD
#endif
