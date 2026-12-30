#pragma once

#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <stdexcept>
#include <type_traits>

#include "detail.hpp"
#if defined(__SIZEOF_INT128__) && !defined(__CUDACC__)
#include "integer.hpp"
#endif

#if defined(__x86_64__) && defined(__GNUC__) && defined(__SIZEOF_INT128__) && !defined(__CUDACC__) && \
    defined(__AVX512F__) && defined(__AVX512VL__) && defined(__AVX512DQ__) && defined(__AVX512BW__) && \
    !defined(BFP_SCALAR) && !defined(BFP_AVX512VL256)
#include "asm_vectors.hpp"
// Keep per-block setup and constant scalar factors visible at assembly call sites.
#define BFP_ASM_INLINE [[gnu::always_inline]]
namespace bfp { inline constexpr bool avx512_asm_available = true; }
#else
#define BFP_ASM_INLINE
namespace bfp { inline constexpr bool avx512_asm_available = false; }
#endif

#if defined(BFP_EXPERIMENTAL_SIMD) && defined(__SIZEOF_INT128__) && !defined(__CUDACC__) && \
    !defined(BFP_SCALAR) && __has_include(<experimental/simd>)
#include "simd_vectors.hpp"
namespace bfp { inline constexpr bool experimental_simd_available = true; }
#else
namespace bfp { inline constexpr bool experimental_simd_available = false; }
#endif

namespace bfp {

namespace detail {
struct integer_math;
struct hybrid_math {};
struct asm_hybrid_math;
struct simd_hybrid_math;
} // namespace detail

template <class T>
inline constexpr bool real = std::is_same_v<T, float> || std::is_same_v<T, double>;

template <class T>
using scalar = std::enable_if_t<real<T> || std::is_integral_v<T>, int>;

// A lane represents mantissa[i] * 2^exponent. No cached scale or headroom.
template <std::size_t N = 32, class Backend = void>
struct block {
private:
    // The void policy uses binary64 intermediates. No runtime tag or conversion.
    using vectors = Backend;
    static constexpr bool assembly = std::is_same_v<Backend, detail::asm_hybrid_math>;
    static constexpr bool portable = std::is_same_v<Backend, detail::simd_hybrid_math>;
    static constexpr bool hybrid = assembly || portable || std::is_same_v<Backend, detail::hybrid_math>;
    // Avoid a masked ZMM and horizontal reduction for a single lane. For
    // two or three lanes keep float conversions and scaling on the fast path.
    static constexpr bool custom = portable || (assembly && N > 1);
    static constexpr bool wide_vectors = portable || (assembly && N >= 4);
    using block_math = std::conditional_t<hybrid, detail::integer_math, Backend>;
    using scale_math = std::conditional_t<hybrid, void, Backend>;
    friend block_math;

public:
    static_assert(N > 0, "a block needs at least one mantissa");
    static constexpr std::size_t width = N;
    std::array<std::int32_t, N> mantissa;
    std::int16_t exponent;

    constexpr block() noexcept : mantissa{}, exponent(0) {}

    template <class T>
    explicit block(std::array<T, N> const &a) { assign(a.data()); }

    // All checks that can throw precede the first destination write.
    template <class T>
    block &assign(T const *p) {
        static_assert(real<T>);
        return pack(*this, p, 0);
    }

    template <class T>
    static block load(T const *p) {
        block out(uninitialized{});
        out.assign(p);
        return out;
    }

    template <class T>
    BFP_ASM_INLINE void store(T *out) const noexcept {
        static_assert(real<T>);
        if constexpr (std::is_same_v<T, float>) {
            if (exponent >= -126 && exponent <= 96) {
                auto const f = static_cast<float>(detail::power(exponent));
                if constexpr (custom) return vectors::template unpack<N>(mantissa.data(), out, f);
                for (std::size_t i = 0; i < N; ++i) {
                    out[i] = static_cast<float>(mantissa[i]) * f;
                }
                return;
            }
        }
        if (exponent >= -1022 && exponent <= 993) {
            double const f = detail::power(exponent);
            if constexpr (wide_vectors && std::is_same_v<T, double>)
                return vectors::template unpack<N>(mantissa.data(), out, f);
            for (std::size_t i = 0; i < N; ++i) {
                out[i] = static_cast<T>(mantissa[i] * f);
            }
        } else {
            for (std::size_t i = 0; i < N; ++i) {
                out[i] = static_cast<T>(std::ldexp(double(mantissa[i]), exponent));
            }
        }
    }

    template <class T>
    std::array<T, N> to_array() const noexcept {
        std::array<T, N> a;
        store(a.data());
        return a;
    }

    template <class T, std::enable_if_t<real<T>, int> = 0>
    explicit operator std::array<T, N>() const noexcept {
        return to_array<T>();
    }

    // Direct destinations may be either input, including both at once.
    block &assign_sum(block const &a, block const &b) { return a.combine<false>(*this, b); }
    block &assign_difference(block const &a, block const &b) { return a.combine<true>(*this, b); }
    BFP_ASM_INLINE block &assign_product(block const &a, block const &b) {
        return a.product<false>(*this, b);
    }
    BFP_ASM_INLINE block &assign_quotient(block const &a, block const &b) {
        return a.product<true>(*this, b);
    }

    template <class S, scalar<S> = 0>
    BFP_ASM_INLINE block &assign_product(block const &a, S x) {
        if constexpr (std::is_void_v<scale_math>) return a.scale<false>(*this, static_cast<double>(x));
        else return *this = scale_math::template scale<false>(a, x);
    }

    template <class S, scalar<S> = 0>
    BFP_ASM_INLINE block &assign_quotient(block const &a, S x) {
        if constexpr (std::is_void_v<scale_math>) return a.scale<true>(*this, static_cast<double>(x));
        else return *this = scale_math::template scale<true>(a, x);
    }

    template <class S, scalar<S> = 0>
    block operator*(S x) const {
        block out(uninitialized{});
        out.assign_product(*this, x);
        return out;
    }

    template <class S, scalar<S> = 0>
    block operator/(S x) const {
        block out(uninitialized{});
        out.assign_quotient(*this, x);
        return out;
    }

    template <class S, scalar<S> = 0>
    friend block operator*(S x, block const &a) { return a * x; }

    template <class S, scalar<S> = 0>
    block &operator*=(S x) { return assign_product(*this, x); }

    template <class S, scalar<S> = 0>
    block &operator/=(S x) { return assign_quotient(*this, x); }

    block operator+(block const &b) const {
        block out(uninitialized{});
        out.assign_sum(*this, b);
        return out;
    }
    block operator-(block const &b) const {
        block out(uninitialized{});
        out.assign_difference(*this, b);
        return out;
    }
    block operator*(block const &b) const {
        block out(uninitialized{});
        out.assign_product(*this, b);
        return out;
    }
    block operator/(block const &b) const {
        block out(uninitialized{});
        out.assign_quotient(*this, b);
        return out;
    }

    block &operator+=(block const &b) { return assign_sum(*this, b); }
    block &operator-=(block const &b) { return assign_difference(*this, b); }
    block &operator*=(block const &b) { return assign_product(*this, b); }
    block &operator/=(block const &b) { return assign_quotient(*this, b); }

private:
    struct uninitialized {};
    explicit block(uninitialized) noexcept {}

    block &clear() noexcept {
        mantissa.fill(0);
        exponent = 0;
        return *this;
    }

    static int checked_shift(double peak, int base) {
        int const s = detail::shift(peak);
        if (base + s > INT16_MAX) {
            throw std::overflow_error("bfp exponent overflow");
        }
        return std::max(s, INT16_MIN - base);
    }

    template <class T>
    static block &pack(block &out, T const *p, int base) {
        constexpr bool vector_pack = std::is_same_v<T, double> ? wide_vectors : custom;
        double const peak = [p] {
            if constexpr (vector_pack) return vectors::template peak<N>(p);
            else return detail::peak<N>(p);
        }();
        if (!std::isfinite(peak)) {
            throw std::domain_error("nonfinite bfp input");
        }
        if (peak == 0) {
            return out.clear();
        }
        int const s = checked_shift(peak, base);
        if (base + s == INT16_MIN && std::ldexp(peak, -s) <= 0.5) {
            return out.clear();
        }
        out.exponent = static_cast<std::int16_t>(base + s);
        if (s >= -1023 && s <= 1022) {
            if constexpr (vector_pack) vectors::template quantize<N>(p, out.mantissa.data(), detail::power(-s));
            else detail::quantize<N>(p, out.mantissa.data(), detail::power(-s));
        } else {
            for (std::size_t i = 0; i < N; ++i) {
                double const x = std::ldexp(double(p[i]), -s);
                out.mantissa[i] = static_cast<std::int32_t>(std::nearbyint(x));
            }
        }
        return out;
    }

    template <bool Divide>
    BFP_ASM_INLINE block &scale(block &out, double x) const {
        if (!std::isfinite(x) || (Divide && x == 0)) {
            throw std::domain_error("invalid bfp scalar");
        }
        if (x == 0) {
            return out.clear();
        }
        int e = int(detail::magnitude_bits(x) >> 52) - 1022;
        double const fraction = e <= -1022 || e > 1022 ? std::frexp(x, &e) : x * detail::power(-e);
        int const base = exponent + (Divide ? -e : e);
        double const f = Divide ? 1.0 / fraction : fraction;
        auto const magnitude = [this] {
            if constexpr (custom) return vectors::template int_peak<N>(mantissa.data());
            else return detail::int_peak<N>(mantissa.data());
        }();
        double const peak = magnitude * std::abs(f);
        if (peak == 0) {
            return out.clear();
        }
        int const s = checked_shift(peak, base);
        if (s > 32 || (base + s == INT16_MIN && peak <= detail::power(s - 1))) {
            return out.clear();
        }
        out.exponent = static_cast<std::int16_t>(base + s);
        double const factor = f * detail::power(-s);
        if constexpr (custom) vectors::template quantize<N>(mantissa.data(), out.mantissa.data(), factor);
        else detail::quantize<N>(mantissa.data(), out.mantissa.data(), factor);
        return out;
    }

    template <bool Subtract>
    block &combine(block &out, block const &b) const {
        if constexpr (!std::is_void_v<block_math>) {
            return block_math::template combine<Subtract>(out, *this, b);
        }
        // The canonical zero must not dictate the scale of a tiny nonzero block.
        int const ea = exponent;
        int const eb = b.exponent;
        if (ea == 0 && eb < 0 && detail::int_peak<N>(mantissa.data()) == 0) {
            if constexpr (Subtract) return out.assign_product(b, -1);
            else return out = b;
        }
        if (eb == 0 && ea < 0 && detail::int_peak<N>(b.mantissa.data()) == 0) {
            return out = *this;
        }
        int const base = std::max(ea, eb);
        double const fa = ea < base - 64 ? 0 : detail::power(ea - base);
        double const fb = eb < base - 64 ? 0 : detail::power(eb - base);
        std::array<double, N> tmp;
        for (std::size_t i = 0; i < N; ++i) {
            double const v = b.mantissa[i] * fb;
            tmp[i] = mantissa[i] * fa + (Subtract ? -v : v);
        }
        return pack(out, tmp.data(), base);
    }

    template <bool Divide>
    BFP_ASM_INLINE block &product(block &out, block const &b) const {
        using math = std::conditional_t<Divide, scale_math, block_math>;
        if constexpr (!std::is_void_v<math>) {
            if constexpr (Divide) return out = math::divide(*this, b);
            else return math::template wide<true, false>(out, *this, b, exponent + b.exponent, 0, 0);
        }
        if constexpr (Divide && wide_vectors) {
            typename vectors::template quotient_buffer<N> tmp;
            if (!vectors::template quotients<N>(mantissa.data(), b.mantissa.data(), tmp))
                throw std::domain_error("zero bfp denominator");
            return pack(out, tmp.data(), exponent - b.exponent);
        }
        std::array<double, N> tmp;
        if constexpr (Divide) {
            unsigned zero = 0;
            for (auto const m : b.mantissa) {
                zero |= (m == 0);
            }
            if (zero) {
                throw std::domain_error("zero bfp denominator");
            }
        }
        for (std::size_t i = 0; i < N; ++i) {
            double const x = mantissa[i];
            if constexpr (Divide) {
                tmp[i] = x / b.mantissa[i];
            } else {
                tmp[i] = x * b.mantissa[i];
            }
        }
        return pack(out, tmp.data(), exponent + (Divide ? -b.exponent : b.exponent));
    }
};

#if defined(__SIZEOF_INT128__) && !defined(__CUDACC__)
template <std::size_t N = 32>
using integer_block = block<N, detail::integer_math>;

template <std::size_t N = 32>
using hybrid_block = block<N, detail::hybrid_math>;

template <std::size_t N = 32>
using simd_hybrid_block = std::conditional_t<experimental_simd_available,
    block<N, detail::simd_hybrid_math>, hybrid_block<N>>;
#else
// Platforms without an unsigned 128-bit type retain the binary64 policy.
template <std::size_t N = 32>
using simd_hybrid_block = block<N>;
#endif

// One ZMM per eight widened lanes. Keep the C++ path for larger blocks.
template <std::size_t N = 32>
using asm_hybrid_block = std::conditional_t<avx512_asm_available && N <= 128,
    block<N, detail::asm_hybrid_math>, simd_hybrid_block<N>>;

} // namespace bfp

#undef BFP_ASM_INLINE
