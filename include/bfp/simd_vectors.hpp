#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>

#include <experimental/simd>

#include "integer.hpp"

namespace bfp::detail {

namespace sx = std::experimental;

// Use each target's native vector width and leave a scalar remainder.
// Unaligned element loads work with the original block layout.
struct simd_hybrid_math {
    using i32 = std::int32_t;
    using i64 = std::int64_t;
    using u32 = std::uint32_t;
    using u64 = std::uint64_t;

    template <std::size_t N, class T>
    static double peak(T const *p) {
        using V = sx::native_simd<T>;
        V high(T(0));
        constexpr auto end = N - N % V::size();
        for (std::size_t i = 0; i < end; i += V::size()) {
            V const x(p + i, sx::element_aligned);
            if (!sx::all_of(sx::isfinite(x))) return std::numeric_limits<double>::infinity();
            high = sx::max(high, sx::abs(x));
        }
        T top = sx::hmax(high);
        for (std::size_t i = end; i < N; ++i) {
            if (!std::isfinite(p[i])) return std::numeric_limits<double>::infinity();
            top = std::max(top, std::abs(p[i]));
        }
        return top;
    }

    template <std::size_t N>
    static u32 int_peak(i32 const *p) {
        using V = sx::native_simd<u32>;
        V high(0u);
        constexpr auto end = N - N % V::size();
        for (std::size_t i = 0; i < end; i += V::size()) {
            V const x(p + i, sx::element_aligned);
            V const sign = V(0u) - (x >> 31);
            high = sx::max(high, (x ^ sign) - sign);
        }
        u32 top = sx::hmax(high);
        for (std::size_t i = end; i < N; ++i) top = std::max(top, p[i] < 0 ? 0u - u32(p[i]) : u32(p[i]));
        return top;
    }

    template <std::size_t N, class T>
    static void quantize(T const *p, i32 *out, double factor) {
        using V = sx::native_simd<double>;
        constexpr auto end = N - N % V::size();
        for (std::size_t i = 0; i < end; i += V::size()) {
            V const x(p + i, sx::element_aligned);
            sx::static_simd_cast<i32>(sx::nearbyint(x * factor)).copy_to(out + i, sx::element_aligned);
        }
        for (std::size_t i = end; i < N; ++i) out[i] = i32(std::nearbyint(double(p[i]) * factor));
    }

    template <std::size_t N, class T>
    static void unpack(i32 const *p, T *out, T factor) noexcept {
        using V = sx::native_simd<T>;
        constexpr auto end = N - N % V::size();
        for (std::size_t i = 0; i < end; i += V::size()) {
            V const x(p + i, sx::element_aligned);
            (x * factor).copy_to(out + i, sx::element_aligned);
        }
        for (std::size_t i = end; i < N; ++i) out[i] = T(p[i]) * factor;
    }

    template <std::size_t N>
    using quotient_buffer = std::array<double, N>;

    template <std::size_t N>
    static bool quotients(i32 const *a, i32 const *b, quotient_buffer<N> &out) {
        using V = sx::native_simd<double>;
        constexpr auto end = N - N % V::size();
        for (std::size_t i = 0; i < end; i += V::size()) {
            V const y(b + i, sx::element_aligned);
            if (sx::any_of(y == 0.0)) return false;
            V const x(a + i, sx::element_aligned);
            (x / y).copy_to(out.data() + i, sx::element_aligned);
        }
        for (std::size_t i = end; i < N; ++i) {
            if (!b[i]) return false;
            out[i] = double(a[i]) / b[i];
        }
        return true;
    }

    template <bool Multiply, bool Subtract, std::size_t N>
    static int wide(i32 *out, i32 const *a, i32 const *b, int base, int sa, int sb) {
        using V = sx::native_simd<i64>;
        std::array<i64, N> tmp;
        auto const combine = [=](auto x, auto y) {
            if constexpr (Multiply) return x * y;
            x *= i64(1) << sa;
            y *= i64(1) << sb;
            if constexpr (Subtract) return x - y;
            else return x + y;
        };
        V high(i64(0));
        constexpr auto end = N - N % V::size();
        for (std::size_t i = 0; i < end; i += V::size()) {
            V const z = combine(V(a + i, sx::element_aligned), V(b + i, sx::element_aligned));
            high = sx::max(high, sx::abs(z));
            z.copy_to(tmp.data() + i, sx::element_aligned);
        }
        u64 top = sx::hmax(high);
        for (std::size_t i = end; i < N; ++i) {
            tmp[i] = combine(i64(a[i]), i64(b[i]));
            top = std::max(top, integer_math::magnitude(tmp[i]));
        }
        if (!top) return INT16_MIN - 1;
        int const s = integer_math::limit(integer_math::shift(top), base);
        if (s >= 63 || (s > 0 && top <= (u64(1) << (s - 1)))) return INT16_MIN - 1;
        for (std::size_t i = 0; i < end; i += V::size()) {
            V x(tmp.data() + i, sx::element_aligned);
            if (s <= 0) x *= i64(1) << -s;
            else {
                i64 const bias = (i64(1) << (s - 1)) - 1;
                x = (x + bias + ((x >> s) & i64(1))) >> s;
            }
            sx::static_simd_cast<i32>(x).copy_to(out + i, sx::element_aligned);
        }
        for (std::size_t i = end; i < N; ++i) out[i] = i32(integer_math::round_signed(tmp[i], s));
        return base + s;
    }
};

} // namespace bfp::detail
