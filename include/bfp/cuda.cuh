#pragma once

#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <type_traits>

#include <cuda_runtime.h>

#include "bfp.hpp"

namespace bfp::gpu {

// Non-owning device storage. Lane i of block b lives at mantissa[b*N+i].
template <std::size_t N>
struct view {
    static_assert(N > 0);
    std::int32_t *mantissa;
    std::int16_t *exponent;
};

enum error : unsigned { domain = 1, overflow = 2 };

namespace detail {

enum class op { pack, scale, add, sub, mul, div };
inline constexpr unsigned threads = 256;

template <std::size_t N>
inline constexpr unsigned group = N <= 1 ? 1 : N <= 2 ? 2 : N <= 4 ? 4 :
                                  N <= 8 ? 8 : N <= 16 ? 16 : 32;

template <unsigned W>
__device__ inline int maximum(int x) {
    if constexpr (W == 1) return x;
    unsigned const mask = (0xffffffffu >> (32 - W)) << (threadIdx.x % 32 / W * W);
#if __CUDA_ARCH__ >= 800
    return __reduce_max_sync(mask, x);
#else
    for (unsigned d = W / 2; d; d >>= 1) {
        x = max(x, __shfl_xor_sync(mask, x, d, W));
    }
    return x;
#endif
}

__device__ inline double power(int e) {
    return __hiloint2double((e + 1023) << 20, 0);
}

constexpr int invalid = 2000;
constexpr int zero = -2000;

// Reduce the required shifts, so a 32-bit warp maximum suffices even for doubles.
__device__ inline int shift(double x) {
    if (x == 0) return zero;
    if (!isfinite(x)) return invalid;
    int correction = 0;
    if (fabs(x) < 0x1p-1022) {
        x *= 0x1p54;
        correction = 54;
    }
    auto const bits = static_cast<unsigned long long>(__double_as_longlong(x));
    int const biased = int((bits >> 52) & 2047);
    auto const fraction = bits & ((1ULL << 52) - 1);
    return biased - 1053 - correction + (fraction >= (1ULL << 52) - (1ULL << 21));
}

template <op O, std::size_t N, class T>
__device__ inline double lane(T const *raw, view<N> a, view<N> b, std::size_t i,
                              double fa, double fb) {
    if constexpr (O == op::pack) return raw[i];
    double const x = a.mantissa[i];
    if constexpr (O == op::scale) return x * fa;
    double const y = b.mantissa[i];
    if constexpr (O == op::mul) return x * y;
    if constexpr (O == op::div) return x / y;
    if constexpr (O == op::sub) return x * fa - y * fb;
    return x * fa + y * fb;
}

template <op O, std::size_t N, class T>
__global__ void encode(T const *raw, view<N> a, view<N> b, view<N> out,
                       std::size_t count, unsigned *status, double fa, int base) {
    constexpr unsigned W = group<N>;
    auto const row = (std::size_t(blockIdx.x) * threads + threadIdx.x) / W;
    if (row >= count) return;
    unsigned const tid = threadIdx.x % W;
    std::size_t const start = row * N;
    double fb = 1;
    if constexpr (O == op::scale) {
        base += a.exponent[row];
    } else if constexpr (O == op::mul || O == op::div) {
        base = a.exponent[row] + (O == op::div ? -b.exponent[row] : b.exponent[row]);
    } else if constexpr (O == op::add || O == op::sub) {
        int ea = a.exponent[row], eb = b.exponent[row];
        if ((ea == 0 && eb < 0) || (eb == 0 && ea < 0)) {
            auto const p = ea == 0 ? a.mantissa : b.mantissa;
            int nonzero = 0;
            for (std::size_t i = tid; i < N; i += W) nonzero |= p[start + i] != 0;
            if (!maximum<W>(nonzero)) ea = eb = min(ea, eb);
        }
        base = max(ea, eb);
        fa = ea < base - 64 ? 0 : power(ea - base);
        fb = eb < base - 64 ? 0 : power(eb - base);
    }

    // Bound register storage independently of N. Recompute only on very wide blocks.
    constexpr std::size_t rounds = 1 + (N - 1) / W;
    constexpr bool cache = rounds <= 4;
    double v[cache ? rounds : 1];
    int needed = zero;
    for (std::size_t i = tid; i < N; i += W) {
        double const x = lane<O>(raw, a, b, start + i, fa, fb);
        if constexpr (cache) v[i / W] = x;
        needed = max(needed, shift(x));
    }
    needed = maximum<W>(needed);
    bool const bad = needed == invalid;
    bool const over = needed != zero && base + needed > INT16_MAX;
    bool const clear = bad || over || needed == zero;
    if (tid == 0 && (bad || over)) {
        atomicOr(status, unsigned(bad ? domain : overflow));
    }
    int const s = clear ? 0 : max(needed, INT16_MIN - base);
    bool const fast = s >= -1023 && s <= 1022;
    double const f = fast ? power(-s) : 1;
    int any = 0;
    for (std::size_t i = tid; i < N; i += W) {
        double const x = cache ? v[i / W] : lane<O>(raw, a, b, start + i, fa, fb);
        int const m = clear ? 0 : __double2int_rn(fast ? x * f : ldexp(x, -s));
        out.mantissa[start + i] = m;
        any |= m != 0;
    }
    int e = clear ? 0 : base + s;
    if (e == INT16_MIN && !maximum<W>(any)) e = 0;
    if (tid == 0) out.exponent[row] = static_cast<std::int16_t>(e);
}

template <std::size_t N, class T>
__global__ void decode(view<N> a, T *out, std::size_t n) {
    auto const i = std::size_t(blockIdx.x) * threads + threadIdx.x;
    if (i >= n) return;
    int const e = a.exponent[i / N];
    double const x = a.mantissa[i];
    out[i] = static_cast<T>(e >= -1022 && e <= 993 ? x * power(e) : ldexp(x, e));
}

template <op O, std::size_t N, class T = double>
cudaError_t launch(view<N> out, std::size_t count, unsigned *status, cudaStream_t stream,
                   view<N> a = {}, view<N> b = {}, T const *raw = nullptr, double f = 1, int e = 0) {
    if (count == 0) return cudaSuccess;
    constexpr unsigned rows = threads / group<N>;
    auto const grid = 1 + (count - 1) / rows;
    if (grid > INT32_MAX || !status) return cudaErrorInvalidValue;
    encode<O><<<static_cast<unsigned>(grid), threads, 0, stream>>>
        (raw, a, b, out, count, status, f, e);
    return cudaGetLastError();
}

template <bool Divide, std::size_t N>
cudaError_t scale(view<N> a, double k, view<N> out, std::size_t count,
                  unsigned *status, cudaStream_t stream) {
    int e = 0;
    double f = std::numeric_limits<double>::quiet_NaN();
    if (std::isfinite(k) && (!Divide || k != 0)) {
        f = std::frexp(k, &e);
        if constexpr (Divide) {
            f = 1.0 / f;
            e = -e;
        }
    }
    return launch<op::scale, N, double>(out, count, status, stream, a, {}, nullptr, f, e);
}

} // namespace detail

template <std::size_t N, class T>
cudaError_t pack(T const *input, view<N> out, std::size_t count, unsigned *status,
                 cudaStream_t stream = nullptr) {
    static_assert(real<T>);
    return detail::launch<detail::op::pack, N, T>(out, count, status, stream, {}, {}, input);
}

template <std::size_t N, class T>
cudaError_t unpack(view<N> a, T *out, std::size_t count, cudaStream_t stream = nullptr) {
    static_assert(real<T>);
    if (count == 0) return cudaSuccess;
    if (count > SIZE_MAX / N) return cudaErrorInvalidValue;
    auto const grid = 1 + (count * N - 1) / detail::threads;
    if (grid > INT32_MAX) return cudaErrorInvalidValue;
    detail::decode<<<static_cast<unsigned>(grid), detail::threads, 0, stream>>>(a, out, count * N);
    return cudaGetLastError();
}

template <std::size_t N, class S, scalar<S> = 0>
cudaError_t multiply(view<N> a, S k, view<N> out, std::size_t count, unsigned *status,
                     cudaStream_t stream = nullptr) {
    return detail::scale<false>(a, static_cast<double>(k), out, count, status, stream);
}

template <std::size_t N, class S, scalar<S> = 0>
cudaError_t divide(view<N> a, S k, view<N> out, std::size_t count, unsigned *status,
                   cudaStream_t stream = nullptr) {
    return detail::scale<true>(a, static_cast<double>(k), out, count, status, stream);
}

template <std::size_t N>
cudaError_t add(view<N> a, view<N> b, view<N> out, std::size_t count,
                    unsigned *status, cudaStream_t stream = nullptr) {
    return detail::launch<detail::op::add>(out, count, status, stream, a, b);
}

template <std::size_t N>
cudaError_t subtract(view<N> a, view<N> b, view<N> out, std::size_t count,
                    unsigned *status, cudaStream_t stream = nullptr) {
    return detail::launch<detail::op::sub>(out, count, status, stream, a, b);
}

template <std::size_t N>
cudaError_t multiply(view<N> a, view<N> b, view<N> out, std::size_t count,
                    unsigned *status, cudaStream_t stream = nullptr) {
    return detail::launch<detail::op::mul>(out, count, status, stream, a, b);
}

template <std::size_t N>
cudaError_t divide(view<N> a, view<N> b, view<N> out, std::size_t count,
                    unsigned *status, cudaStream_t stream = nullptr) {
    return detail::launch<detail::op::div>(out, count, status, stream, a, b);
}

} // namespace bfp::gpu
