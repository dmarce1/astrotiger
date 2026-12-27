#include <algorithm>
#include <atomic>
#include <chrono>
#include <cstddef>

#include "buffer.hpp"
#include "cpu_timer.hpp"
#include "formats.hpp"

namespace formats {

template <class F>
sample timed(std::size_t n, F fn) {
    return [=, passes = std::size_t(0)]() mutable {
        using clock = std::chrono::steady_clock;
        auto elapsed = [&](std::size_t count) {
            auto const begin = clock::now();
            for (std::size_t i = 0; i < count; ++i) {
                fn();
                // Keep all destination writes observable across complete batches.
#if defined(__GNUC__) || defined(__clang__)
                asm volatile("" ::: "memory");
#else
                std::atomic_signal_fence(std::memory_order_seq_cst);
#endif
            }
            return std::chrono::duration<double, std::nano>(clock::now() - begin).count();
        };
        if (passes == 0) {
            passes = 1;
            double t = elapsed(passes);
            while (t < 500000.0) {
                passes *= 2;
                t = elapsed(passes);
            }
            passes = std::max<std::size_t>(1, std::size_t(3000000.0 * passes / t));
        }
        return cpu_bench::warmed_sample_ns(elapsed, passes) / (double(n) * passes);
    };
}

template <op O, class T>
sample plain(native<T> p, std::size_t n) {
    return timed(n, [=] {
        for (std::size_t i = 0; i < n; ++i) element<O>(p, i);
    });
}

template <std::size_t N>
struct cpu {
    using block = bfp::block<N>;
    static constexpr std::size_t count = cpu_bench::target_values / N;
    static constexpr std::size_t n = count * N;
    inputs src{n};
    cpu_bench::buffer<block> a, b, out;
    cpu_bench::buffer<float> f, df, bf;
    cpu_bench::buffer<double> d, fd, bd;

    cpu() : a(count), b(count), out(count), f(n), df(n), bf(n), d(n), fd(n), bd(n) {
        cpu_bench::check_alignment(a, b, out, f, df, bf, d, fd, bd);
        for (std::size_t j = 0; j < count; ++j) {
            a[j] = block::load(src.dx.data() + j * N);
            b[j] = block::load(src.dy.data() + j * N);
        }
    }

    template <op O>
    void run() {
        native<float> const x{src.x.data(), src.y.data(), f.data(), src.x.data(),
                              src.dx.data(), f.data(), fd.data()};
        native<double> const y{src.dx.data(), src.dy.data(), d.data(), src.x.data(),
                               src.dx.data(), df.data(), d.data()};
        auto blocked = timed(n, [this] {
            for (std::size_t j = 0; j < count; ++j) {
                if constexpr (O == pack_f32) out[j] = block::load(src.x.data() + j * N);
                else if constexpr (O == pack_f64) out[j] = block::load(src.dx.data() + j * N);
                else if constexpr (O == unpack_f32) a[j].store(bf.data() + j * N);
                else if constexpr (O == unpack_f64) a[j].store(bd.data() + j * N);
                else out[j] = arithmetic<O>(a[j], b[j]);
            }
        });
        measure(N, O, plain<O>(x, n), plain<O>(y, n), blocked);
        for (std::size_t i = 0; i < n; ++i) {
            double const value = O == unpack_f32 ? bf[i] : O == unpack_f64 ? bd[i] :
                std::ldexp(double(out[i / N].mantissa[i % N]), out[i / N].exponent);
            check_result<O>(src, i, O == unpack_f64 ? fd[i] : f[i],
                            O == unpack_f32 ? df[i] : d[i], value);
        }
    }
};

template <std::size_t N>
void test() {
    cpu<N> runner;
    operations(runner);
}
} // namespace formats

int main() {
    formats::header();
    formats::test<1>();
    formats::test<3>();
    formats::test<7>();
    formats::test<16>();
    formats::test<32>();
    formats::test<37>();
    formats::test<64>();
    formats::test<100>();
}
