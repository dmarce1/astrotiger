#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <functional>
#include <iomanip>
#include <iostream>
#include <random>
#include <stdexcept>
#include <type_traits>

#include <bfp/bfp.hpp>

#include "buffer.hpp"

namespace formats {

enum op {
    pack_f32, pack_f64, unpack_f32, unpack_f64, mul_f64, div_f64, mul_f32, div_f32,
    mul_i32, div_i32, add_block, sub_block, mul_block, div_block
};

inline constexpr char const *names[] = {
    "pack_f32", "pack_f64", "unpack_f32", "unpack_f64", "mul_f64", "div_f64", "mul_f32",
    "div_f32", "mul_i32", "div_i32", "add_block", "sub_block", "mul_block", "div_block"
};

// Positive and negative dyadic inputs with at most 20 significant bits.
// Both input arrays are exactly representable by every tested format.
struct inputs {
    cpu_bench::buffer<float> x, y;
    cpu_bench::buffer<double> dx, dy;

    explicit inputs(std::size_t n) : x(n), y(n), dx(n), dy(n) {
        cpu_bench::check_alignment(x, y, dx, dy);
        std::mt19937 gen(20261227);
        auto sample = [&] {
            auto const u = gen();
            float const a = float((u & 0x7ffffu) + 0x80000u) * 0x1p-20f;
            return (u & 0x80000u) ? a : -a;
        };
        for (std::size_t i = 0; i < n; ++i) {
            dx[i] = x[i] = sample();
            dy[i] = y[i] = sample() * 0.125f;
        }
    }
};

template <class T>
struct native {
    T const *a;
    T const *b;
    T *out;
    float const *f;
    double const *d;
    float *to_f;
    double *to_d;
};

template <op O>
#ifdef __CUDACC__
__host__ __device__
#endif
constexpr auto factor() {
    static_assert(O >= mul_f64 && O <= div_i32);
    if constexpr (O == mul_f64 || O == div_f64) return -1.3123456789;
    else if constexpr (O == mul_f32 || O == div_f32) return 1.625f;
    else return -37;
}

// Keep ordinary C++ arithmetic promotions, e.g. float * double evaluates in double.
template <op O, class T>
#ifdef __CUDACC__
__host__ __device__
#endif
inline auto arithmetic(T const &x, T const &y) {
    if constexpr (O == mul_f64 || O == mul_f32 || O == mul_i32) return x * factor<O>();
    if constexpr (O == div_f64 || O == div_f32 || O == div_i32) return x / factor<O>();
    if constexpr (O == add_block) return x + y;
    if constexpr (O == sub_block) return x - y;
    if constexpr (O == mul_block) return x * y;
    if constexpr (O == div_block) return x / y;
    if constexpr (O <= unpack_f64) return x;
}

template <op O, class T>
#ifdef __CUDACC__
__host__ __device__
#endif
inline void element(native<T> p, std::size_t i) {
    if constexpr (O == pack_f32) p.out[i] = static_cast<T>(p.f[i]);
    else if constexpr (O == pack_f64) p.out[i] = static_cast<T>(p.d[i]);
    else if constexpr (O == unpack_f32) p.to_f[i] = static_cast<float>(p.a[i]);
    else if constexpr (O == unpack_f64) p.to_d[i] = static_cast<double>(p.a[i]);
    else p.out[i] = static_cast<T>(arithmetic<O>(p.a[i], O >= add_block ? p.b[i] : T{}));
}

// One warmup and nine interleaved samples. Rotate which format goes first.
using sample = std::function<double()>;
inline void measure(std::size_t width, op id, sample fp32, sample fp64, sample bfp32) {
    sample const *run[] = {&fp32, &fp64, &bfp32};
    std::array<double, 9> times[3];
    for (auto f : run) (*f)();
    for (int r = 0; r < 9; ++r) {
        for (int j = 0; j < 3; ++j) {
            int const k = (j + r) % 3;
            times[k][r] = (*run[k])();
        }
    }
    std::cout << width << ',' << names[id];
    for (auto &t : times) {
        std::sort(t.begin(), t.end());
        std::cout << ',' << t[4];
    }
    std::cout << '\n';
}

template <op O>
void check_result(inputs const &src, std::size_t i, double x, double d, double b) {
    auto const ref = arithmetic<O>(static_cast<long double>(src.x[i]),
                                   static_cast<long double>(src.y[i]));
    auto const mag = std::max(1.0L, std::abs(ref));
    auto const ok = [&](double result, long double tol) {
        return std::abs(result - ref) <= tol * mag;
    };
    if (!ok(x, 1e-7L) || !ok(d, 1e-15L) || !ok(b, 1e-9L)) {
        std::cerr << names[O] << " failed at " << i << " FP32 " << x << " FP64 " << d
                  << " BFP " << b << " expected " << ref << '\n';
        throw std::runtime_error("output check");
    }
}

template <class Runner>
void operations(Runner &runner) {
    runner.template run<pack_f32>();
    runner.template run<pack_f64>();
    runner.template run<unpack_f32>();
    runner.template run<unpack_f64>();
    runner.template run<mul_f64>();
    runner.template run<div_f64>();
    runner.template run<mul_f32>();
    runner.template run<div_f32>();
    runner.template run<mul_i32>();
    runner.template run<div_i32>();
    runner.template run<add_block>();
    runner.template run<sub_block>();
    runner.template run<mul_block>();
    runner.template run<div_block>();
}

inline void header() {
    std::cout << "width,operation,float_ns_per_value,double_ns_per_value,bfp_ns_per_value\n"
              << std::fixed << std::setprecision(8);
}
} // namespace formats
