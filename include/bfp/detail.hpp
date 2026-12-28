#pragma once

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <limits>
#include <type_traits>

#if (defined(__AVX2__) || defined(__AVX512F__)) && !defined(BFP_SCALAR)
#include <immintrin.h>
#endif

#if defined(BFP_AVX512VL256) && (!defined(__AVX512F__) || !defined(__AVX512VL__) || defined(BFP_SCALAR))
#error "BFP_AVX512VL256 requires an AVX-512F+VL target with SIMD enabled"
#endif

namespace bfp::detail {

static_assert(sizeof(double) == 8 && std::numeric_limits<double>::is_iec559);

inline std::uint64_t magnitude_bits(double x) noexcept {
    std::uint64_t bits;
    std::memcpy(&bits, &x, sizeof(bits));
    return bits & 0x7fffffffffffffffULL;
}

inline double from_bits(std::uint64_t bits) noexcept {
    double x;
    std::memcpy(&x, &bits, sizeof(x));
    return x;
}

// The power is a normal binary64 number. Callers check the limits once per block.
inline double power(int e) noexcept {
    return from_bits(static_cast<std::uint64_t>(e + 1023) << 52);
}

// Nonzero finite peak. Leave one sign bit and handle a carry from rounding
// 2^31 - 0.5 to 2^31 before converting to signed integers.
inline int shift(double peak) noexcept {
    auto bits = magnitude_bits(peak);
    int biased = static_cast<int>(bits >> 52);
    if (biased == 0) {
        bits = magnitude_bits(peak * 0x1p54);
        biased = static_cast<int>(bits >> 52) - 54;
    }
    constexpr auto fraction = (1ULL << 52) - 1;
    return biased - 1023 - 30 + ((bits & fraction) >= (1ULL << 52) - (1ULL << 21));
}

// Each vector is evaluated once. Split long dependency chains into four
// partial maxima, then reduce those in a balanced tree.
template <std::size_t Count, class Load, class Max>
[[gnu::always_inline]] inline auto reduce_vectors(Load load, Max maximum) {
    static_assert(Count != 0);
    auto a = load(0);
    if constexpr (Count == 1) return a;
    else if constexpr (Count < 4) {
        auto const b = load(1);
        if constexpr (Count == 2) return maximum(a, b);
        else return maximum(maximum(a, b), load(2));
    } else {
        auto b = load(1);
        auto c = load(2);
        auto d = load(3);
        for (std::size_t i = 4; i < Count / 4 * 4; i += 4) {
            a = maximum(a, load(i));
            b = maximum(b, load(i + 1));
            c = maximum(c, load(i + 2));
            d = maximum(d, load(i + 3));
        }
        constexpr auto tail = Count / 4 * 4;
        if constexpr (Count % 4 >= 1) a = maximum(a, load(tail));
        if constexpr (Count % 4 >= 2) b = maximum(b, load(tail + 1));
        if constexpr (Count % 4 >= 3) c = maximum(c, load(tail + 2));
        return maximum(maximum(a, b), maximum(c, d));
    }
}

#if defined(__AVX2__) && !defined(BFP_SCALAR) && (!defined(__AVX512VL__) || defined(BFP_AVX512VL256))
// Magnitudes and sign-cleared binary64 encodings always fit in a signed 64-bit lane.
inline __m256i max_magnitude(__m256i x, __m256i y) noexcept {
#ifdef BFP_AVX512VL256
    return _mm256_max_epu64(x, y);
#else
    return _mm256_blendv_epi8(y, x, _mm256_cmpgt_epi64(x, y));
#endif
}

inline std::uint64_t horizontal_magnitude(__m256i x) noexcept {
    x = max_magnitude(x, _mm256_permute4x64_epi64(x, 0x4e));
    x = max_magnitude(x, _mm256_permute4x64_epi64(x, 0xb1));
    return static_cast<std::uint64_t>(_mm_cvtsi128_si64(_mm256_castsi256_si128(x)));
}
#endif

template <std::size_t N, class T>
inline auto peak_bits(T const *p) noexcept {
    // Magnitude bits order NaNs above infinity. Unsigned integer maxima
    // preserve nonfinite input detection regardless of reduction order.
    using U = std::conditional_t<sizeof(T) == 4, std::uint32_t, std::uint64_t>;
    constexpr bool integer = std::is_same_v<T, std::int32_t>;
    U hi = 0;
    std::size_t i = 0;
#if defined(__AVX512F__) && !defined(BFP_SCALAR) && !defined(BFP_AVX512VL256)
    constexpr auto lanes = 64 / sizeof(T);
    if constexpr (N >= lanes) {
        auto const load = [p](std::size_t k) {
            auto const x = _mm512_loadu_si512(p + k * lanes);
            if constexpr (integer) return _mm512_abs_epi32(x);
            else if constexpr (sizeof(T) == 4) return _mm512_and_si512(x, _mm512_set1_epi32(INT32_MAX));
            else return _mm512_and_si512(x, _mm512_set1_epi64(INT64_MAX));
        };
        if constexpr (sizeof(T) == 4) {
            auto const v = reduce_vectors<N / lanes>(
                load, [](__m512i a, __m512i b) { return _mm512_max_epu32(a, b); });
            hi = _mm512_reduce_max_epu32(v);
        } else {
            auto const v = reduce_vectors<N / lanes>(
                load, [](__m512i a, __m512i b) { return _mm512_max_epu64(a, b); });
            hi = _mm512_reduce_max_epu64(v);
        }
        i = N / lanes * lanes;
    }
#elif defined(__AVX2__) && !defined(BFP_SCALAR)
    constexpr auto lanes = 32 / sizeof(T);
    if constexpr (N >= lanes) {
        auto const load = [p](std::size_t k) {
            auto const x = _mm256_loadu_si256(reinterpret_cast<__m256i const *>(p + k * lanes));
            if constexpr (integer) return _mm256_abs_epi32(x);
            else if constexpr (sizeof(T) == 4) return _mm256_and_si256(x, _mm256_set1_epi32(INT32_MAX));
            else return _mm256_and_si256(x, _mm256_set1_epi64x(INT64_MAX));
        };
        if constexpr (sizeof(T) == 4) {
            auto const v = reduce_vectors<N / lanes>(
                load, [](__m256i a, __m256i b) { return _mm256_max_epu32(a, b); });
            auto m = _mm_max_epu32(_mm256_castsi256_si128(v), _mm256_extracti128_si256(v, 1));
            m = _mm_max_epu32(m, _mm_srli_si128(m, 8));
            m = _mm_max_epu32(m, _mm_srli_si128(m, 4));
            hi = static_cast<U>(_mm_cvtsi128_si32(m));
        } else {
            hi = horizontal_magnitude(reduce_vectors<N / lanes>(load, max_magnitude));
        }
        i = N / lanes * lanes;
    }
#endif
    for (; i < N; ++i) {
        U u;
        std::memcpy(&u, p + i, sizeof(u));
        if constexpr (integer) u = p[i] < 0 ? U(0) - u : u;
        else u &= std::numeric_limits<U>::max() >> 1;
        hi = std::max(hi, u);
    }
    return hi;
}

template <std::size_t N, class T>
inline double peak(T const *p) noexcept {
    auto const hi = peak_bits<N>(p);
    T value;
    std::memcpy(&value, &hi, sizeof(value));
    return value;
}

template <std::size_t N>
inline std::uint32_t int_peak(std::int32_t const *p) noexcept {
    return peak_bits<N>(p);
}

template <std::size_t N, class T>
inline void quantize(T const *p, std::int32_t *q, double factor) noexcept {
    std::size_t i = 0;
#if defined(__AVX512F__) && !defined(BFP_SCALAR) && !defined(BFP_AVX512VL256)
    auto const scale = _mm512_set1_pd(factor);
    for (; i < N / 8 * 8; i += 8) {
        __m512d x;
        if constexpr (std::is_same_v<T, double>) {
            x = _mm512_loadu_pd(p + i);
        } else if constexpr (std::is_same_v<T, float>) {
            x = _mm512_cvtps_pd(_mm256_loadu_ps(p + i));
        } else {
            x = _mm512_cvtepi32_pd(_mm256_loadu_si256(reinterpret_cast<__m256i const *>(p + i)));
        }
        _mm256_storeu_si256(reinterpret_cast<__m256i *>(q + i),
                           _mm512_cvtpd_epi32(_mm512_mul_pd(x, scale)));
    }
#if defined(__AVX512VL__)
    if constexpr (N % 8 >= 4) {
        constexpr __mmask8 mask = (1u << (N % 8)) - 1;
        __m512d x;
        if constexpr (std::is_same_v<T, double>) {
            x = _mm512_maskz_loadu_pd(mask, p + i);
        } else if constexpr (std::is_same_v<T, float>) {
            x = _mm512_cvtps_pd(_mm256_maskz_loadu_ps(mask, p + i));
        } else {
            x = _mm512_cvtepi32_pd(_mm256_maskz_loadu_epi32(mask, p + i));
        }
        _mm256_mask_storeu_epi32(q + i, mask, _mm512_cvtpd_epi32(_mm512_mul_pd(x, scale)));
        return;
    }
#endif
#elif defined(__AVX2__) && !defined(BFP_SCALAR)
    auto const scale = _mm256_set1_pd(factor);
    for (; i < N / 4 * 4; i += 4) {
        __m256d x;
        if constexpr (std::is_same_v<T, double>) {
            x = _mm256_loadu_pd(p + i);
        } else if constexpr (std::is_same_v<T, float>) {
            x = _mm256_cvtps_pd(_mm_loadu_ps(p + i));
        } else {
            x = _mm256_cvtepi32_pd(_mm_loadu_si128(reinterpret_cast<__m128i const *>(p + i)));
        }
        _mm_storeu_si128(reinterpret_cast<__m128i *>(q + i),
                         _mm256_cvtpd_epi32(_mm256_mul_pd(x, scale)));
    }
#if defined(BFP_AVX512VL256) && defined(__AVX512VL__)
    if constexpr (N % 4) {
        constexpr __mmask8 mask = (1u << (N % 4)) - 1;
        __m256d x;
        if constexpr (std::is_same_v<T, double>) {
            x = _mm256_maskz_loadu_pd(mask, p + i);
        } else if constexpr (std::is_same_v<T, float>) {
            x = _mm256_cvtps_pd(_mm_maskz_loadu_ps(mask, p + i));
        } else {
            x = _mm256_cvtepi32_pd(_mm_maskz_loadu_epi32(mask, p + i));
        }
        _mm_mask_storeu_epi32(q + i, mask, _mm256_cvtpd_epi32(_mm256_mul_pd(x, scale)));
        return;
    }
#endif
#endif
    for (; i < N; ++i) {
        q[i] = static_cast<std::int32_t>(std::nearbyint(p[i] * factor));
    }
}

} // namespace bfp::detail
