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

template <std::size_t N, class T>
inline double peak(T const *p) noexcept {
    // Magnitude bits order NaNs above infinity, so validation needs no extra pass.
    using U = std::conditional_t<sizeof(T) == 4, std::uint32_t, std::uint64_t>;
    U hi = 0;
    for (std::size_t i = 0; i < N; ++i) {
        U u;
        std::memcpy(&u, p + i, sizeof(u));
        hi = std::max(hi, U(u & (std::numeric_limits<U>::max() >> 1)));
    }
    T value;
    std::memcpy(&value, &hi, sizeof(value));
    return value;
}

template <std::size_t N>
inline std::uint32_t int_peak(std::int32_t const *p) noexcept {
    std::uint32_t hi = 0;
    std::size_t i = 0;
#if defined(__AVX512F__) && !defined(BFP_SCALAR) && !defined(BFP_AVX512VL256)
    if constexpr (N >= 16) {
        auto v = _mm512_setzero_si512();
        for (; i < N / 16 * 16; i += 16) {
            v = _mm512_max_epu32(v, _mm512_abs_epi32(_mm512_loadu_si512(p + i)));
        }
        hi = _mm512_reduce_max_epu32(v);
    }
#elif defined(__AVX2__) && !defined(BFP_SCALAR)
    if constexpr (N >= 8) {
        auto v = _mm256_setzero_si256();
        for (; i < N / 8 * 8; i += 8) {
            auto const x = _mm256_loadu_si256(reinterpret_cast<__m256i const *>(p + i));
            v = _mm256_max_epu32(v, _mm256_abs_epi32(x));
        }
        auto m = _mm_max_epu32(_mm256_castsi256_si128(v), _mm256_extracti128_si256(v, 1));
        m = _mm_max_epu32(m, _mm_srli_si128(m, 8));
        m = _mm_max_epu32(m, _mm_srli_si128(m, 4));
        hi = static_cast<std::uint32_t>(_mm_cvtsi128_si32(m));
    }
#endif
    for (; i < N; ++i) {
        auto const u = static_cast<std::uint32_t>(p[i]);
        hi = std::max(hi, p[i] < 0 ? 0u - u : u);
    }
    return hi;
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
