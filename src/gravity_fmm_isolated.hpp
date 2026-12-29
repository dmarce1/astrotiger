#pragma once

#include <cstdint>

#include "gravity_fmm_kernels.hpp"

namespace gravity::detail::fmm_kernel {

#if defined(__AVX512F__) || defined(__AVX2__)
// Change from consecutive coefficients per interaction to consecutive
// interactions per coefficient. The same transpose undoes the change.
// Each stage exchanges one bit of the row and column indices.
inline void transposePacket(Lane (&v)[lanes]) {
    for (int j = 0; j < lanes; j += 2) {
        Lane const a = v[j], b = v[j + 1];
#if defined(__AVX512F__)
        v[j] = _mm512_unpacklo_pd(a, b);
        v[j + 1] = _mm512_unpackhi_pd(a, b);
#else
        v[j] = _mm256_unpacklo_pd(a, b);
        v[j + 1] = _mm256_unpackhi_pd(a, b);
#endif
    }
    for (int j = 0; j < lanes; j += 4) {
        for (int k = j; k < j + 2; ++k) {
            Lane const a = v[k], b = v[k + 2];
#if defined(__AVX512F__)
            v[k] = __builtin_shufflevector(a, b, 0, 1, 8, 9, 4, 5, 12, 13);
            v[k + 2] = __builtin_shufflevector(a, b, 2, 3, 10, 11, 6, 7, 14, 15);
#else
            v[k] = _mm256_permute2f128_pd(a, b, 0x20);
            v[k + 2] = _mm256_permute2f128_pd(a, b, 0x31);
#endif
        }
    }
#if defined(__AVX512F__)
    for (int k = 0; k < 4; ++k) {
        Lane const a = v[k], b = v[k + 4];
        v[k] = _mm512_shuffle_f64x2(a, b, 0x44);
        v[k + 4] = _mm512_shuffle_f64x2(a, b, 0xee);
    }
#endif
}

inline Lane parityLane(std::int8_t const* sign) {
    // Widen through int32 so a byte-to-double conversion stays vectorized.
    __m128i bytes = _mm_setzero_si128();
    __builtin_memcpy(&bytes, sign, lanes);
#if defined(__AVX512F__)
    return _mm512_cvtepi32_pd(_mm256_cvtepi8_epi32(bytes));
#else
    return _mm256_cvtepi32_pd(_mm_cvtepi8_epi32(bytes));
#endif
}

// A full isolated packet can include multiple contributions to the same
// target. Keep their lane order and round each translation independently.
// Only the packing and unpacking use the coefficient direction of SIMD.
template <class Pair, class Workspace>
void isolatedPacket(int n, Pair const* pairs, Workspace& w, auto const& contract) {
    int const end = n - n % lanes;
    for (int i = 0; i < end; i += lanes) {
        Lane v[lanes];
        for (int k = 0; k < lanes; ++k) {
            Lane input;
            __builtin_memcpy(&input, pairs[k].input->data() + i, sizeof(input));
            v[k] = input * parityLane(pairs[k].sign->data() + i);
        }
        transposePacket(v);
        for (int k = 0; k < lanes; ++k)
            w.source[i + k] = v[k];
    }
    for (int i = end; i < n; ++i)
        for (int k = 0; k < lanes; ++k)
            w.source[i][k] = (*pairs[k].sign)[i] * (*pairs[k].input)[i];
    for (int i = 0; i < n; ++i)
        w.part[i] = Lane{};
    contract();
    for (int i = 0; i < end; i += lanes) {
        Lane v[lanes];
        for (int k = 0; k < lanes; ++k)
            v[k] = w.part[i + k];
        transposePacket(v);
        for (int k = 0; k < lanes; ++k) {
            double* dst = pairs[k].output->data() + i;
            Lane result;
            __builtin_memcpy(&result, dst, sizeof(result));
            result += v[k] * parityLane(pairs[k].sign->data() + i);
            __builtin_memcpy(dst, &result, sizeof(result));
        }
    }
    for (int i = end; i < n; ++i)
        for (int k = 0; k < lanes; ++k)
            (*pairs[k].output)[i] += w.part[i][k] * (*pairs[k].sign)[i];
}
#endif

}    // namespace gravity::detail::fmm_kernel
