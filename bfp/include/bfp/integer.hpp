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
    // Each widened mantissa occupies one 64-bit lane. Loads and stores of
    // 32-bit mantissas use the same lane mask on a half-width register.
#ifdef BFP_AVX512VL256
#define BFP_VEC(op, ...) _mm256_##op(__VA_ARGS__)
#define BFP_HALF(op, ...) _mm_##op(__VA_ARGS__)
    using vec = __m256i;
    using half_vec = __m128i;

    static vec splat(i64 x) { return _mm256_set1_epi64x(x); }
    static vec bit_and(vec x, vec y) { return _mm256_and_si256(x, y); }

    static u64 max_u64(vec v) {
        auto x = _mm_max_epu64(_mm256_castsi256_si128(v), _mm256_extracti128_si256(v, 1));
        x = _mm_max_epu64(x, _mm_srli_si128(x, 8));
        return u64(_mm_cvtsi128_si64(x));
    }

    static int max_i32(vec v) {
        // The maximum exponent may be negative, so permute without inserting zeros.
        auto x = _mm_max_epi32(_mm256_castsi256_si128(v), _mm256_extracti128_si256(v, 1));
        x = _mm_max_epi32(x, _mm_shuffle_epi32(x, _MM_SHUFFLE(1, 0, 3, 2)));
        x = _mm_max_epi32(x, _mm_shuffle_epi32(x, _MM_SHUFFLE(2, 3, 0, 1)));
        return _mm_cvtsi128_si32(x);
    }
#else
#define BFP_VEC(op, ...) _mm512_##op(__VA_ARGS__)
#define BFP_HALF(op, ...) _mm256_##op(__VA_ARGS__)
    using vec = __m512i;
    using half_vec = __m256i;

    static vec splat(i64 x) { return _mm512_set1_epi64(x); }
    static vec bit_and(vec x, vec y) { return _mm512_and_si512(x, y); }
    static u64 max_u64(vec v) { return _mm512_reduce_max_epu64(v); }
    static int max_i32(vec v) { return _mm512_reduce_max_epi32(v); }
#endif
    static constexpr std::size_t lanes = sizeof(vec) / sizeof(i64);

    template <std::size_t N, std::size_t L = lanes>
    static std::conditional_t<L == 16, __mmask16, __mmask8> mask(std::size_t i) {
        constexpr auto full = (1u << L) - 1;
        if constexpr (N % L == 0) return full;
        return i + L <= N ? full : (1u << (N % L)) - 1;
    }

    static vec load(i32 const *p, __mmask8 k) {
        return BFP_VEC(cvtepi32_epi64, BFP_HALF(maskz_loadu_epi32, k, p));
    }

    static half_vec rounded(vec x, int s) {
        if (s <= 0) {
            return BFP_VEC(cvtepi64_epi32, BFP_VEC(sll_epi64, x, _mm_cvtsi32_si128(-s)));
        }
        auto const count = _mm_cvtsi32_si128(s);
        auto const odd = bit_and(BFP_VEC(sra_epi64, x, count), splat(1));
        auto const bias = splat((i64(1) << (s - 1)) - 1);
        x = BFP_VEC(add_epi64, x, BFP_VEC(add_epi64, bias, odd));
        return BFP_VEC(cvtepi64_epi32, BFP_VEC(sra_epi64, x, count));
    }
#endif

    template <class B>
    static B &finish(B &out, i64 const *v, u64 peak, int base) {
        if (!peak) return out.clear();
        int const s = limit(shift(peak), base);
        if (s >= 63 || (base + s == INT16_MIN && s > 0 && peak <= (u64(1) << (s - 1))))
            return out.clear();
        out.exponent = std::int16_t(base + s);
        constexpr auto N = B::width;
#ifdef BFP_WIDE_SIMD
        if constexpr (N >= 4) {
            for (std::size_t i = 0; i < N; i += lanes) {
                auto const k = mask<N>(i);
                auto const x = BFP_VEC(maskz_loadu_epi64, k, v + i);
                BFP_HALF(mask_storeu_epi32, out.mantissa.data() + i, k, rounded(x, s));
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
#if defined(BFP_WIDE_SIMD) && !defined(BFP_AVX512VL256)
    [[gnu::always_inline]]
#endif
    static B &wide(B &out, B const &a, B const &b, int base, int sa, int sb) {
        constexpr auto N = B::width;
        if constexpr (B::wide_vectors) {
            int const e = B::vectors::template wide<Multiply, Subtract, N>(out.mantissa.data(),
                a.mantissa.data(), b.mantissa.data(), base, sa, sb);
            if (e > INT16_MAX) throw std::overflow_error("bfp exponent overflow");
            if (e < INT16_MIN) return out.clear();
            out.exponent = std::int16_t(e);
            return out;
        }
        alignas(64) std::array<i64, N> v;
#ifdef BFP_WIDE_SIMD
        if constexpr (N >= 4) {
            auto const compute = [&](std::size_t j) {
                auto const i = j * lanes;
                auto const k = mask<N>(i);
                auto x = load(a.mantissa.data() + i, k);
                auto y = load(b.mantissa.data() + i, k);
                vec z;
                if constexpr (Multiply) {
                    z = BFP_VEC(mul_epi32, x, y);
                } else {
                    x = BFP_VEC(sll_epi64, x, _mm_cvtsi32_si128(sa));
                    y = BFP_VEC(sll_epi64, y, _mm_cvtsi32_si128(sb));
                    z = Subtract ? BFP_VEC(sub_epi64, x, y) : BFP_VEC(add_epi64, x, y);
                }
                BFP_VEC(mask_storeu_epi64, v.data() + i, k, z);
                return BFP_VEC(abs_epi64, z);
            };
            auto const hi = reduce_vectors<(N + lanes - 1) / lanes>(
                compute, [](vec x, vec y) { return BFP_VEC(max_epu64, x, y); });
            return finish(out, v.data(), max_u64(hi), base);
        }
#endif
        u64 peak = 0;
        std::size_t i = 0;
#if defined(__AVX2__) && !defined(BFP_WIDE_SIMD) && !defined(BFP_SCALAR)
        if constexpr (N >= 4) {
            auto const compute = [&](std::size_t j) {
                auto const offset = j * 4;
                auto const x = _mm256_cvtepi32_epi64(_mm_loadu_si128(
                    reinterpret_cast<__m128i const *>(a.mantissa.data() + offset)));
                auto const y = _mm256_cvtepi32_epi64(_mm_loadu_si128(
                    reinterpret_cast<__m128i const *>(b.mantissa.data() + offset)));
                __m256i z;
                if constexpr (Multiply) z = _mm256_mul_epi32(x, y);
                else {
                    auto const u = _mm256_sll_epi64(x, _mm_cvtsi32_si128(sa));
                    auto const w = _mm256_sll_epi64(y, _mm_cvtsi32_si128(sb));
                    z = Subtract ? _mm256_sub_epi64(u, w) : _mm256_add_epi64(u, w);
                }
                _mm256_store_si256(reinterpret_cast<__m256i *>(v.data() + offset), z);
                auto const sign = _mm256_cmpgt_epi64(_mm256_setzero_si256(), z);
                return _mm256_sub_epi64(_mm256_xor_si256(z, sign), sign);
            };
            peak = horizontal_magnitude(reduce_vectors<N / 4>(compute, max_magnitude));
            i = N / 4 * 4;
        }
#endif
        for (; i < N; ++i) {
            i64 const x = a.mantissa[i], y = b.mantissa[i];
            if constexpr (Multiply) v[i] = x * y;
            else v[i] = x * (i64(1) << sa) + (Subtract ? -y : y) * (i64(1) << sb);
            peak = std::max(peak, magnitude(v[i]));
        }
        return finish(out, v.data(), peak, base);
    }

    template <bool Subtract, class B>
    static B &combine(B &out, B const &a, B const &b) {
        int const ea = a.exponent, eb = b.exponent;
        int const base = std::min(ea, eb);
        if (std::max(ea, eb) - base >= 32) {
            // A normalized smaller operand contributes strictly less than half a unit.
            // Canonical zero is the exception: exponent zero with all lanes zero.
            bool take_b = ea < eb;
            if (std::max(ea, eb) == 0 &&
                !int_peak<B::width>((take_b ? b : a).mantissa.data())) take_b = !take_b;
            if (!take_b) return out = a;
            out = b;
            if constexpr (Subtract) {
                for (auto &m : out.mantissa) m = -m;
            }
            return out;
        }
        return wide<false, Subtract>(out, a, b, base, ea - base, eb - base);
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

    static half_vec gather_seeds(vec index) {
#ifdef BFP_AVX512VL256
        return _mm256_mmask_i64gather_epi32(_mm_setzero_si128(), 0x0f, index, seeds.data(), 4);
#else
        return _mm512_i64gather_epi32(index, seeds.data(), 4);
#endif
    }

    static vec reciprocal(vec d) {
        auto const index = BFP_VEC(sub_epi64, BFP_VEC(srli_epi64, d, 24), splat(128));
        auto r = BFP_VEC(cvtepu32_epi64, gather_seeds(index));
        // Round both fixed-point multiplies down. Relative error after a
        // step is at most previous_error^2 + 2.01 * 2^-31. After two steps the
        // scaled quotient is low by less than three units (q < 2^31).
        for (int i = 0; i < 2; ++i) {
            auto const dr = BFP_VEC(mul_epu32, d, r);
            auto const f = BFP_VEC(srli_epi64, BFP_VEC(sub_epi64, splat(0), dr), 32);
            r = BFP_VEC(srli_epi64, BFP_VEC(mul_epu32, r, f), 31);
        }
        return r;
    }

    template <class B>
    static bool vector_divide(B const &a, B const &b, B &out) {
        constexpr auto N = B::width;
        auto const zero = splat(0);
        auto const one = splat(1);
        auto maximum = BFP_VEC(set1_epi32, -32);
        // floor(log2(x/y)) via leading zeros and one aligned comparison.
        for (std::size_t i = 0; i < N; i += 2 * lanes) {
            auto const k = mask<N, 2 * lanes>(i);
            auto const x = BFP_VEC(abs_epi32, BFP_VEC(maskz_loadu_epi32, k, a.mantissa.data() + i));
            auto const y = BFP_VEC(abs_epi32, BFP_VEC(maskz_loadu_epi32, k, b.mantissa.data() + i));
            auto const lx = BFP_VEC(lzcnt_epi32, x);
            auto const ly = BFP_VEC(lzcnt_epi32, y);
            auto const lt = BFP_VEC(cmplt_epu32_mask, BFP_VEC(sllv_epi32, x, lx),
                                                      BFP_VEC(sllv_epi32, y, ly));
            auto const gap = BFP_VEC(sub_epi32, ly, lx);
            auto const e = BFP_VEC(mask_sub_epi32, gap, lt, gap, BFP_VEC(set1_epi32, 1));
            maximum = BFP_VEC(mask_max_epi32, maximum, k, maximum, e);
        }
        int const s = 30 - max_i32(maximum);
        if (s > 31) {
            out = {};
            return true;
        }
        int const base = a.exponent - b.exponent;
        if (base - s < INT16_MIN) return false;
        if (base - s > INT16_MAX) throw std::overflow_error("bfp exponent overflow");
        out.exponent = std::int16_t(base - s);
        __mmask8 carry = 0;
        for (std::size_t i = 0; i < N; i += lanes) {
            auto const k = mask<N>(i);
            auto const ax = load(a.mantissa.data() + i, k);
            auto const by = load(b.mantissa.data() + i, k);
            auto const x = BFP_VEC(abs_epi64, ax);
            auto const y = BFP_VEC(mask_mov_epi64, one, k, BFP_VEC(abs_epi64, by));
            auto const lz = BFP_VEC(sub_epi64, BFP_VEC(lzcnt_epi64, y), splat(32));
            auto const r = reciprocal(BFP_VEC(sllv_epi64, y, lz));
            auto const right = BFP_VEC(sub_epi64, splat(63 - s), lz);
            auto q = BFP_VEC(srlv_epi64, BFP_VEC(mul_epu32, x, r), right);
            auto rem = BFP_VEC(sub_epi64, BFP_VEC(sll_epi64, x, _mm_cvtsi32_si128(s)),
                                          BFP_VEC(mul_epu32, q, y));
            // Recover the exact quotient with two masked corrections.
            auto const twice = BFP_VEC(add_epi64, y, y);
            auto const ge2 = BFP_VEC(cmpge_epu64_mask, rem, twice);
            rem = BFP_VEC(mask_sub_epi64, rem, ge2, rem, twice);
            q = BFP_VEC(mask_add_epi64, q, ge2, q, splat(2));
            auto const ge1 = BFP_VEC(cmpge_epu64_mask, rem, y);
            rem = BFP_VEC(mask_sub_epi64, rem, ge1, rem, y);
            q = BFP_VEC(mask_add_epi64, q, ge1, q, one);
            auto const test = BFP_VEC(add_epi64, BFP_VEC(add_epi64, rem, rem), bit_and(q, one));
            q = BFP_VEC(mask_add_epi64, q, BFP_VEC(cmpgt_epu64_mask, test, y), q, one);
            carry |= BFP_VEC(cmpgt_epu64_mask, q, splat(INT32_MAX));
            auto const neg = BFP_VEC(cmpgt_epi64_mask, zero, BFP_VEC(xor_epi64, ax, by));
            auto const z = BFP_VEC(mask_sub_epi64, q, neg, zero, q);
            BFP_HALF(mask_storeu_epi32, out.mantissa.data() + i, k, BFP_VEC(cvtepi64_epi32, z));
        }
        return !carry;
    }
#endif

    template <class B>
    static B divide(B const &a, B const &b) {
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
            for (std::size_t i = 0; i < N; i += lanes) {
                auto const k = mask<N>(i);
                auto const x = BFP_VEC(maskz_loadu_epi64, k, v.data() + i);
                auto const part = BFP_VEC(srl_epi64, x, count);
                auto const rem = bit_and(x, splat((bias << 1) + 1));
                auto const odd = bit_and(part, splat(1));
                auto const up = BFP_VEC(cmpgt_epu64_mask, BFP_VEC(add_epi64, rem, odd),
                                                          splat(bias + 1));
                auto const q = BFP_VEC(mask_add_epi64, part, up, part, splat(1));
                auto const m = BFP_VEC(cvtepi64_epi32, q);
                auto const signs = BFP_HALF(xor_epi32,
                    BFP_HALF(maskz_loadu_epi32, k, a.mantissa.data() + i),
                    BFP_HALF(maskz_loadu_epi32, k, b.mantissa.data() + i));
                auto const neg = BFP_HALF(cmpgt_epi32_mask, BFP_HALF(set1_epi32, 0), signs);
                BFP_HALF(mask_storeu_epi32, out.mantissa.data() + i, k,
                    BFP_HALF(mask_sub_epi32, m, neg, BFP_HALF(set1_epi32, 0), m));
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
            auto const c = BFP_VEC(set1_epi32, multiplier);
            for (std::size_t i = 0; i < N; i += lanes) {
                auto const k = mask<N>(i);
                auto const x = load(a.mantissa.data() + i, k);
                auto const p = BFP_VEC(mul_epi32, x, c);
                BFP_HALF(mask_storeu_epi32, out.mantissa.data() + i, k, rounded(p, s));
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
            auto const high_word = splat(c >> 32);
            auto const low_word = splat(u32(c));
            auto const count = _mm_cvtsi32_si128(s);
            __mmask8 uncertain = 0;
            for (std::size_t i = 0; i < N; i += lanes) {
                auto const k = mask<N>(i);
                auto const x = load(a.mantissa.data() + i, k);
                auto const m = BFP_VEC(abs_epi64, x);
                auto const p = BFP_VEC(add_epi64, BFP_VEC(mul_epu32, m, high_word),
                    BFP_VEC(srli_epi64, BFP_VEC(mul_epu32, m, low_word), 32));
                auto const v = BFP_VEC(add_epi64, p, splat(half));
                auto const r = bit_and(v, splat(low));
                uncertain |= BFP_VEC(cmpeq_epi64_mask, r, splat(0)) |
                             BFP_VEC(cmpeq_epi64_mask, r, splat(low));
                auto const q = BFP_VEC(srl_epi64, v, count);
                auto const sign = BFP_VEC(cmpgt_epi64_mask, splat(0), x);
                auto const z = BFP_VEC(mask_sub_epi64, q, neg ? ~sign : sign, splat(0), q);
                BFP_HALF(mask_storeu_epi32, out.mantissa.data() + i, k, BFP_VEC(cvtepi64_epi32, z));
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
#undef BFP_VEC
#undef BFP_HALF
#undef BFP_WIDE_SIMD
#endif
