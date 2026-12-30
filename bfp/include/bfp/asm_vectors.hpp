#pragma once

#include <array>
#include <cstddef>
#include <cstdint>
#include <type_traits>
#include <utility>

#include <immintrin.h>

#include "asm_wide.hpp"
#include "detail.hpp"

namespace bfp::detail {

struct asm_hybrid_math : asm_integer {
    // Expose the exact memory ranges read and written, including masked tails.
    template <std::size_t Count, class T>
    [[gnu::always_inline]] static auto &span(T *p) noexcept {
        return *reinterpret_cast<T (*)[Count]>(p);
    }

    template <std::size_t Count>
    static constexpr std::uint16_t low_mask = (1u << Count) - 1;

    // Yk excludes k0, which would turn off masking.
#define BFP_ASM_READ(op, lanes, dst)                                                     \
        do {                                                                                 \
            if constexpr (Count == lanes)                                                    \
                asm(op " %1, %0" : "=v"(dst) : "m"(span<Count>(p)));                         \
            else                                                                             \
                asm(op " %1, %0%{%2%}%{z%}" : "=v"(dst)                                     \
                    : "m"(span<Count>(p)), "Yk"(low_mask<Count>));                           \
        } while (false)

    template <std::size_t Count, class T>
    [[gnu::always_inline]] static __m512i magnitudes(T const *p) noexcept {
        __m512i v;
        // For floats, shift away the sign and undo the shift after reducing.
        // NaN encodings still sort above infinity.
        if constexpr (std::is_same_v<T, std::int32_t>) BFP_ASM_READ("vpabsd", 16, v);
        else if constexpr (sizeof(T) == 4) BFP_ASM_READ("vpslld $1,", 16, v);
        else BFP_ASM_READ("vpsllq $1,", 8, v);
        return v;
    }

    template <std::size_t Count, class T>
    [[gnu::always_inline]] static __m512d as_double(T const *p) noexcept {
        __m512d v;
        if constexpr (std::is_same_v<T, double>) BFP_ASM_READ("vmovupd", 8, v);
        else if constexpr (std::is_same_v<T, float>) BFP_ASM_READ("vcvtps2pd", 8, v);
        else BFP_ASM_READ("vcvtdq2pd", 8, v);
        return v;
    }

    template <std::size_t Count>
    [[gnu::always_inline]] static __m512 as_float(std::int32_t const *p) noexcept {
        __m512 v;
        BFP_ASM_READ("vcvtdq2ps", 16, v);
        return v;
    }

#undef BFP_ASM_READ

    template <std::size_t Count, class T, class V>
    [[gnu::always_inline]] static void write(T *p, V v) noexcept {
        if constexpr (Count * sizeof(T) == sizeof(V))
            asm("vmovdqu32 %1, %0" : "=m"(span<Count>(p)) : "v"(v));
        else if constexpr (sizeof(T) == 4)
            asm("vmovdqu32 %1, %0%{%2%}" : "=m"(span<Count>(p)) : "v"(v), "Yk"(low_mask<Count>));
        else
            asm("vmovdqu64 %1, %0%{%2%}" : "=m"(span<Count>(p)) : "v"(v), "Yk"(low_mask<Count>));
    }

    template <std::size_t N, class T>
    [[gnu::always_inline]] static __m512i reduced(T const *p) noexcept {
        constexpr std::size_t lanes = 64 / sizeof(T);
        auto const maximum = [](__m512i a, __m512i b) {
            if constexpr (sizeof(T) == 4) asm("vpmaxud %1, %0, %0" : "+v"(a) : "v"(b));
            else asm("vpmaxuq %1, %0, %0" : "+v"(a) : "v"(b));
            return a;
        };
        __m512i v;
        if constexpr (N < lanes) {
            v = magnitudes<N>(p);
        } else {
            auto const load = [p](std::size_t i) { return magnitudes<lanes>(p + lanes * i); };
            v = reduce_vectors<N / lanes>(load, maximum);
            if constexpr (N % lanes)
                v = maximum(v, magnitudes<N % lanes>(p + (N - N % lanes)));
        }
        __m512i h;
        if constexpr (N > lanes / 2) {
            asm("vextracti64x4 $1, %1, %t0" : "=v"(h) : "v"(v));
            v = maximum(v, h);
        }
        if constexpr (N > lanes / 4) {
            asm("vextracti32x4 $1, %t1, %x0" : "=v"(h) : "v"(v));
            v = maximum(v, h);
        }
        if constexpr (N > 8 / sizeof(T)) {
            asm("vpshufd $0x4e, %x1, %x0" : "=v"(h) : "v"(v));
            v = maximum(v, h);
        }
        if constexpr (sizeof(T) == 4 && N > 1) {
            asm("vpshufd $0xb1, %x1, %x0" : "=v"(h) : "v"(v));
            v = maximum(v, h);
        }
        return v;
    }

    template <std::size_t N, class T>
    [[gnu::always_inline]] static double peak(T const *p) noexcept {
        auto const hi = reduced<N>(p);
        T value;
        if constexpr (sizeof(T) == 4) asm("vpsrld $1, %x1, %0" : "=v"(value) : "v"(hi));
        else asm("vpsrlq $1, %x1, %0" : "=v"(value) : "v"(hi));
        return value;
    }

    template <std::size_t N>
    [[gnu::always_inline]] static std::uint32_t int_peak(std::int32_t const *p) noexcept {
        std::uint32_t hi;
        asm("vmovd %x1, %0" : "=r"(hi) : "v"(reduced<N>(p)));
        return hi;
    }

    template <std::size_t N, std::size_t Lanes, class F, std::size_t... I>
    [[gnu::always_inline]] static void chunks(F const &fn, std::index_sequence<I...>) noexcept {
        (fn(I * Lanes, std::integral_constant<std::size_t, Lanes>{}), ...);
        if constexpr (N % Lanes)
            fn(N - N % Lanes, std::integral_constant<std::size_t, N % Lanes>{});
    }

    template <std::size_t N, class T>
    [[gnu::always_inline]] static void quantize(T const *p, std::int32_t *out, double factor) noexcept {
        __m512d scale;
        asm("vbroadcastsd %1, %0" : "=v"(scale) : "v"(factor));
        chunks<N, 8>([&](std::size_t i, auto count) __attribute__((always_inline)) {
            auto const x = as_double<count.value>(p + i);
            __m512d product;
            __m256i result;
            asm("vmulpd %2, %1, %0" : "=v"(product) : "v"(x), "v"(scale));
            asm("vcvtpd2dq %1, %0" : "=v"(result) : "v"(product));
            write<count.value>(out + i, result);
        }, std::make_index_sequence<N / 8>{});
    }

    template <std::size_t N, class T>
    [[gnu::always_inline]] static void unpack(std::int32_t const *p, T *out, T factor) noexcept {
        constexpr auto lanes = 64 / sizeof(T);
        if constexpr (sizeof(T) == 4) {
            __m512 scale;
            asm("vbroadcastss %1, %0" : "=v"(scale) : "v"(factor));
            chunks<N, lanes>([&](std::size_t i, auto count) __attribute__((always_inline)) {
                auto x = as_float<count.value>(p + i);
                asm("vmulps %1, %0, %0" : "+v"(x) : "v"(scale));
                write<count.value>(out + i, x);
            }, std::make_index_sequence<N / lanes>{});
        } else {
            __m512d scale;
            asm("vbroadcastsd %1, %0" : "=v"(scale) : "v"(factor));
            chunks<N, lanes>([&](std::size_t i, auto count) __attribute__((always_inline)) {
                auto x = as_double<count.value>(p + i);
                asm("vmulpd %1, %0, %0" : "+v"(x) : "v"(scale));
                write<count.value>(out + i, x);
            }, std::make_index_sequence<N / lanes>{});
        }
    }

    // Pack immediately rereads these quotients. A full final store allows
    // store forwarding. The extra zero lanes never reach the public block.
    template <std::size_t N>
    using quotient_buffer = std::array<double, (N + 7) / 8 * 8>;

    template <std::size_t N>
    [[gnu::always_inline]] static bool quotients(std::int32_t const *a, std::int32_t const *b,
                                                 quotient_buffer<N> &out) noexcept {
        unsigned valid = 0xff;
        chunks<N, 8>([&](std::size_t i, auto count) __attribute__((always_inline)) {
            auto const x = as_double<count.value>(a + i);
            auto const y = as_double<count.value>(b + i);
            // Exact integer-to-double conversion gives all-zero bits for zero.
            // Mask the divide itself to avoid exceptions even in inactive lanes.
            std::uint8_t nonzero;
            asm("vptestmq %1, %1, %0" : "=Yk"(nonzero) : "v"(y));
            __m512d result;
            asm("vdivpd %2, %1, %0%{%3%}%{z%}" : "=v"(result) : "v"(x), "v"(y), "Yk"(nonzero));
            valid &= nonzero | ~unsigned(low_mask<count.value>);
            write<8>(out.data() + i, result);
        }, std::make_index_sequence<N / 8>{});
        return valid == 0xff;
    }
};

} // namespace bfp::detail
