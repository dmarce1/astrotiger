#pragma once

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <type_traits>

#include "buffer.hpp"
#include "cpu_timer.hpp"
#include "formats.hpp"

namespace formats {

template <op O>
using unpack_type = std::conditional_t<O == unpack_f32, float, double>;

template <class T, bool Direct = false, bool Unroll = false>
struct field {
    inputs const &src;
    cpu_bench::buffer<T> a, b, out;

    explicit field(inputs const &data) : src(data) {
        if constexpr (std::is_floating_point_v<T>) {
            a.assign(src.x.begin(), src.x.end());
            b.assign(src.y.begin(), src.y.end());
        } else {
            a.resize(src.x.size() / T::width);
            b.resize(a.size());
            for (std::size_t i = 0; i < a.size(); ++i) {
                a[i] = T::load(src.dx.data() + i * T::width);
                b[i] = T::load(src.dy.data() + i * T::width);
            }
        }
        out.resize(a.size());
        cpu_bench::check_alignment(a, b, out);
    }

    double value(std::size_t i) const {
        if constexpr (std::is_floating_point_v<T>) return out[i];
        else {
            auto const &x = out[i / T::width];
            return std::ldexp(double(x.mantissa[i % T::width]), x.exponent);
        }
    }

    template <op O>
    auto source() const {
        if constexpr (O == pack_f32) return src.x.data();
        else return src.dx.data();
    }

    // The benchmark and perf stat entry points use the same loop.
    template <op O>
#ifdef BFP_COMPARE_UNPACK
    // Keep warmup and timing on the same loop in all three columns.
    [[gnu::noinline]]
#endif
    void passes(std::size_t count, unpack_type<O> *unpacked = nullptr) {
        auto const n = a.size();
        for (std::size_t pass = 0; pass < count; ++pass) {
            std::size_t i = 0;
            if constexpr (Unroll) {
                static_assert(O == unpack_f64 && !std::is_floating_point_v<T>);
                for (; i + 1 < n; i += 2) {
                    a[i].store(unpacked + i * T::width);
                    a[i + 1].store(unpacked + (i + 1) * T::width);
                }
            }
            // The original loop also handles a lone remaining block.
            for (; i < n; ++i) {
                if constexpr (O == pack_f32 || O == pack_f64) {
                    auto const *p = source<O>();
                    if constexpr (std::is_floating_point_v<T>) out[i] = static_cast<T>(p[i]);
                    else if constexpr (Direct) out[i].assign(p + i * T::width);
                    else out[i] = T::load(p + i * T::width);
                } else if constexpr (O == unpack_f32 || O == unpack_f64) {
                    if constexpr (std::is_floating_point_v<T>) unpacked[i] = static_cast<unpack_type<O>>(a[i]);
                    else a[i].store(unpacked + i * T::width);
                } else if constexpr (Direct) {
                    if constexpr (O == add_block) out[i].assign_sum(a[i], b[i]);
                    if constexpr (O == sub_block) out[i].assign_difference(a[i], b[i]);
                    if constexpr (O == mul_block) out[i].assign_product(a[i], b[i]);
                    if constexpr (O == div_block) out[i].assign_quotient(a[i], b[i]);
                    if constexpr (O == mul_f64 || O == mul_f32 || O == mul_i32)
                        out[i].assign_product(a[i], factor<O>());
                    if constexpr (O == div_f64 || O == div_f32 || O == div_i32)
                        out[i].assign_quotient(a[i], factor<O>());
                } else {
                    out[i] = static_cast<T>(arithmetic<O>(a[i], b[i]));
                }
            }
#if defined(__GNUC__) || defined(__clang__)
            asm volatile("" ::: "memory");
#else
            std::atomic_signal_fence(std::memory_order_seq_cst);
#endif
        }
    }

    template <op O>
    sample timer(std::size_t n, unpack_type<O> *unpacked) {
        return [this, n, unpacked, count = std::size_t(0)]() mutable {
            auto duration = [&](std::size_t k) {
                using clock = std::chrono::steady_clock;
                auto const start = clock::now();
                passes<O>(k, unpacked);
                return std::chrono::duration<double, std::nano>(clock::now() - start).count();
            };
            if (!count) {
                count = 1;
                double t = duration(count);
                while (t < 400000) {
                    count *= 2;
                    t = duration(count);
                }
                count = std::max<std::size_t>(1, std::size_t(2000000 * count / t));
            }
            return cpu_bench::warmed_sample_ns(duration, count) / (count * double(n));
        };
    }
};

} // namespace formats
