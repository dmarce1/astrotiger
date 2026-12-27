#include <algorithm>
#include <array>
#include <atomic>
#include <chrono>
#include <cstddef>
#include <iomanip>
#include <iostream>
#include <random>

#include <bfp/bfp.hpp>
#include "buffer.hpp"
#include "cpu_timer.hpp"

namespace {

// Escape every complete output batch, without timing a per-block barrier.
inline void consume(void const * data) {
#if defined(__GNUC__) || defined(__clang__)
    asm volatile("" : : "r"(data) : "memory");
#else
    static void const * volatile sink;
    sink = data;
    std::atomic_signal_fence(std::memory_order_seq_cst);
#endif
}

template<class F>
void measure(std::size_t width, std::size_t count, char const * name, void const * out, F kernel) {
    using clock = std::chrono::steady_clock;
    auto time_passes = [&](std::size_t passes) {
        auto const start = clock::now();
        for (std::size_t r = 0; r < passes; ++r) {
            for (std::size_t i = 0; i < count; ++i)
                kernel(i);
            consume(out);
        }
        return std::chrono::duration<double, std::nano>(clock::now() - start).count();
    };

    // Calibrate outside the reported samples.
    std::size_t passes = 1;
    double elapsed = time_passes(passes);
    while (elapsed < 500000.0) {
        passes *= 2;
        elapsed = time_passes(passes);
    }
    passes = std::max<std::size_t>(1, std::size_t(passes * 4000000.0 / elapsed));
    std::array<double, 7> samples;
    for (auto & ns : samples)
        ns = cpu_bench::warmed_sample_ns(time_passes, passes) / (double(passes) * count * width);
    std::sort(samples.begin(), samples.end());
    std::cout << width << ',' << name << ',' << samples[samples.size() / 2] << '\n';
}

template<std::size_t N>
void run() {
    using block = bfp::block<N>;
    constexpr std::size_t count = cpu_bench::target_values / N;
    cpu_bench::buffer<double> doubles(count * N);
    cpu_bench::buffer<float> floats(count * N);
    cpu_bench::buffer<block> a(count), b(count), out(count);
    cpu_bench::check_alignment(doubles, floats, a, b, out);
    std::mt19937_64 rng(20261227 + N);
    std::uniform_real_distribution<double> dist(-1.0, 1.0);
    for (std::size_t i = 0; i < count; ++i) {
        std::array<double, N> y;
        for (std::size_t j = 0; j < N; ++j) {
            doubles[i * N + j] = dist(rng);
            floats[i * N + j] = static_cast<float>(doubles[i * N + j]);
            y[j] = dist(rng) * 0.125;
        }
        a[i] = block::load(doubles.data() + i * N);
        b[i] = block(y);
    }

    measure(N, count, "pack_f32", out.data(), [&](auto i) {
        out[i] = block::load(floats.data() + i * N);
    });
    measure(N, count, "pack_f64", out.data(), [&](auto i) {
        out[i] = block::load(doubles.data() + i * N);
    });
    measure(N, count, "unpack_f32", floats.data(), [&](auto i) {
        a[i].store(floats.data() + i * N);
    });
    measure(N, count, "unpack_f64", doubles.data(), [&](auto i) {
        a[i].store(doubles.data() + i * N);
    });
    // One runtime scalar per stream. Avoid the power-of-two fast path.
    auto scalar = [&](auto k, char const * mul, char const * div) {
        measure(N, count, mul, out.data(), [&](auto i) { out[i] = a[i] * k; });
        measure(N, count, div, out.data(), [&](auto i) { out[i] = a[i] / k; });
    };
    scalar(1.5 + dist(rng) * 0.25, "mul_f64", "div_f64");
    scalar(float(1.5 + dist(rng) * 0.25), "mul_f32", "div_f32");
    scalar(3 + 2 * int(rng() % 31), "mul_i32", "div_i32");
    measure(N, count, "add_block", out.data(), [&](auto i) { out[i] = a[i] + b[i]; });
    measure(N, count, "sub_block", out.data(), [&](auto i) { out[i] = a[i] - b[i]; });
    measure(N, count, "mul_block", out.data(), [&](auto i) { out[i] = a[i] * b[i]; });
    measure(N, count, "div_block", out.data(), [&](auto i) { out[i] = a[i] / b[i]; });
}

} // namespace

int main() {
    std::cout << "width,operation,ns_per_value\n" << std::fixed << std::setprecision(6);
    run<1>();
    run<3>();
    run<7>();
    run<16>();
    run<32>();
    run<37>();
    run<64>();
    run<100>();
}
