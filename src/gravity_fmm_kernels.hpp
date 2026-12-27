#pragma once

#include <array>
#include <cmath>
#include <cstddef>
#include <type_traits>
#include <utility>

#if defined(__AVX512F__) || defined(__AVX2__)
#include <immintrin.h>
#endif

namespace gravity::detail::fmm_kernel {

// Each source contributes to several contiguous rows of targets. Store only
// the base pointer of its shifted stencil, never a dense leaf-pair matrix.
struct Source {
    double mass;
    double const* weights;
};

#if defined(__AVX512F__) || defined(__AVX2__)
#if defined(__AVX512F__)
inline constexpr int lanes = 8;
#else
inline constexpr int lanes = 4;
#endif
using Lane = double __attribute__((vector_size(lanes * sizeof(double))));

inline Lane accumulate(Lane v, double g, Lane l) {
#if defined(__AVX512F__)
    return _mm512_fmadd_pd(v, _mm512_set1_pd(g), l);
#elif defined(__FMA__)
    return _mm256_fmadd_pd(v, _mm256_set1_pd(g), l);
#else
    return v * g + l;
#endif
}

// Share one generated kernel per retained degree across all tree degrees.
// The rank-ordered basis and the Green array have identical prefixes, but
// the flattened pair table (starts and sums) must use the retained degree.
template <class Basis>
struct Rows {
    template <int First, int J, std::size_t... K>
    [[gnu::always_inline]] static inline void column(
        double const* g, Lane const* m, Lane* l, std::index_sequence<K...>) {
        auto const v = m[J];
        ((l[First + K] = accumulate(v, g[Basis::sums[Basis::starts[First + K] + J]],
              l[First + K])), ...);
    }

    template <int First, int J>
    static consteval int outputs() {
        int n = 0;
        while (n < lanes && First + n < Basis::size &&
            J < Basis::starts[First + n + 1] - Basis::starts[First + n])
            ++n;
        return n;
    }

    template <int First, std::size_t... J>
    [[gnu::noinline]] static void rows(double const* __restrict__ g, Lane const* __restrict__ m,
        Lane* __restrict__ l, std::index_sequence<J...>) {
        (column<First, J>(g, m, l, std::make_index_sequence<outputs<First, J>()>{}), ...);
    }

    template <int First = 0>
    static void apply(double const* g, Lane const* m, Lane* l) {
        rows<First>(g, m, l,
            std::make_index_sequence<Basis::starts[First + 1] - Basis::starts[First]>{});
        if constexpr (First + lanes < Basis::size)
            apply<First + lanes>(g, m, l);
    }
};

// A 4-cell row has four adjacent weights. Keep it in a YMM register even
// on AVX-512 since the next row starts pitch elements away.
template <int B, std::size_t... R>
inline void tile(double* __restrict__ values, Source const* sources, int size, int pitch,
    std::index_sequence<R...>, int plane = 0) {
    using Row = decltype([] {
#if defined(__AVX512F__)
        if constexpr (B == 8)
            return _mm512_setzero_pd();
        else
#endif
            return _mm256_setzero_pd();
    }());
    Row acc[sizeof...(R)];
    (__builtin_memcpy(&acc[R], values + B * R, sizeof(Row)), ...);
    for (int a = 0; a < size; ++a) {
        auto const& src = sources[a];
        auto const add = [&](auto r) {
            Row w;
            auto const* p = src.weights + plane + ((r / B) * pitch + r % B) * pitch;
            __builtin_memcpy(&w, p, sizeof(Row));
            if constexpr (B == 4) {
#if defined(__FMA__)
                acc[r] = _mm256_fmadd_pd(_mm256_set1_pd(src.mass), w, acc[r]);
#else
                acc[r] += src.mass * w;
#endif
            }
#if defined(__AVX512F__)
            else
                acc[r] = _mm512_fmadd_pd(_mm512_set1_pd(src.mass), w, acc[r]);
#endif
        };
        (add(std::integral_constant<std::size_t, R>{}), ...);
    }
    (__builtin_memcpy(values + B * R, &acc[R], sizeof(Row)), ...);
}
#endif

template <int D, int B>
void direct(double* values, Source const* sources, int size, int pitch,
    std::array<int, 3> const& begin, std::array<int, 3> const& end) {
    int const first = begin[D - 1], last = end[D - 1];
    if constexpr (D == 3) {
#if defined(__AVX512F__) || defined(__AVX2__)
        if constexpr (B == 4 || (B == 8 && lanes == 8)) {
            if (first == 0 && last == B && begin[1] == 0 && end[1] == B) {
                if constexpr (B == 4 && lanes == 8) {
                    if (begin[0] == 0 && end[0] == B) {
                        tile<B>(values, sources, size, pitch, std::make_index_sequence<B * B>{});
                        return;
                    }
                }
                for (int i = begin[0]; i < end[0]; ++i)
                    tile<B>(values + i * B * B, sources, size, pitch,
                        std::make_index_sequence<B>{}, i * pitch * pitch);
                return;
            }
        }
#endif
    }
    // Partial ghost rows, narrow leaves, 2D and scalar machines.
    for (int a = 0; a < size; ++a) {
        auto const& src = sources[a];
        for (int i = begin[0]; i < end[0]; ++i)
            for (int j = D == 3 ? begin[1] : 0; j < (D == 3 ? end[1] : 1); ++j) {
                auto const* w = src.weights + (D == 3 ? i * pitch + j : i) * pitch;
                double* dst = values + (D == 3 ? i * B + j : i) * B;
                for (int k = first; k < last; ++k)
                    dst[k] = std::fma(src.mass, w[k], dst[k]);
            }
    }
}

}    // namespace gravity::detail::fmm_kernel
