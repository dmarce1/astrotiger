#include <algorithm>
#include <array>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <string_view>
#include <type_traits>
#include <vector>

#include "formats.hpp"

namespace formats {

template <class T>
struct field {
    std::vector<T> a, b, out;

    explicit field(inputs const &src) {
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
    }

    double value(std::size_t i) const {
        if constexpr (std::is_floating_point_v<T>) return out[i];
        else {
            auto const &x = out[i / T::width];
            return std::ldexp(double(x.mantissa[i % T::width]), x.exponent);
        }
    }

    // The benchmark and perf stat entry points use the same loop.
    template <op O>
    void passes(std::size_t count) {
        auto const n = a.size();
        for (std::size_t pass = 0; pass < count; ++pass) {
            for (std::size_t i = 0; i < n; ++i)
                out[i] = static_cast<T>(arithmetic<O>(a[i], b[i]));
#if defined(__GNUC__) || defined(__clang__)
            asm volatile("" ::: "memory");
#else
            std::atomic_signal_fence(std::memory_order_seq_cst);
#endif
        }
    }

    template <op O>
    sample timer(std::size_t n) {
        return [this, n, count = std::size_t(0)]() mutable {
            auto duration = [&](std::size_t k) {
                using clock = std::chrono::steady_clock;
                auto const start = clock::now();
                passes<O>(k);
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
            return duration(count) / (count * double(n));
        };
    }
};

template <std::size_t N>
struct suite {
    static constexpr auto n = (4096 / N) * N;
    inputs src{n};
    field<float> f{src};
    field<double> d{src};
    field<bfp::block<N>> old{src};
    field<bfp::integer_block<N>> integer{src};

    template <op O>
    void run() {
        if constexpr (O >= mul_f64) {
            std::array<sample, 4> timers{f.template timer<O>(n), d.template timer<O>(n),
                old.template timer<O>(n), integer.template timer<O>(n)};
            std::array<double, 8> samples[4];
            for (auto &time : timers) time();
            for (int r = 0; r < 8; ++r) {
                for (int j = 0; j < 4; ++j) {
                    int const k = (r + j) % 4;
                    samples[k][r] = timers[k]();
                }
            }
            for (std::size_t i = 0; i < n; ++i) {
                check_result<O>(src, i, f.value(i), d.value(i), old.value(i));
                check_result<O>(src, i, f.value(i), d.value(i), integer.value(i));
            }
            std::cout << N << ',' << names[O];
            for (auto &t : samples) {
                std::sort(t.begin(), t.end());
                std::cout << ',' << (t[3] + t[4]) / 2;
            }
            std::cout << '\n';
        }
    }
};

template <class T>
void profile(std::string_view name) {
    inputs src(4096);
    field<T> target(src);
    constexpr std::size_t repeat = 4096;
    if (name == "mul_f64") target.template passes<mul_f64>(repeat);
    else if (name == "div_f64") target.template passes<div_f64>(repeat);
    else if (name == "mul_f32") target.template passes<mul_f32>(repeat);
    else if (name == "div_f32") target.template passes<div_f32>(repeat);
    else if (name == "mul_i32") target.template passes<mul_i32>(repeat);
    else if (name == "div_i32") target.template passes<div_i32>(repeat);
    else if (name == "add_block") target.template passes<add_block>(repeat);
    else if (name == "sub_block") target.template passes<sub_block>(repeat);
    else if (name == "mul_block") target.template passes<mul_block>(repeat);
    else if (name == "div_block") target.template passes<div_block>(repeat);
    else throw std::invalid_argument("unknown operation");
    std::cout << target.value(0) << '\n';
}

template <std::size_t N>
void measure_width() {
    suite<N> s;
    operations(s);
}

} // namespace formats

int main(int argc, char **argv) {
    if (argc == 4 && std::string_view(argv[1]) == "--profile") {
        std::string_view const mode = argv[2];
        if (mode == "float") formats::profile<float>(argv[3]);
        else if (mode == "double") formats::profile<double>(argv[3]);
        else if (mode == "old") formats::profile<bfp::block<64>>(argv[3]);
        else if (mode == "integer") formats::profile<bfp::integer_block<64>>(argv[3]);
        else throw std::invalid_argument("unknown mode");
        return 0;
    }
    if (argc != 1) return 1;
    std::cout << "width,operation,float_ns,double_ns,bfp_ns,integer_ns\n"
              << std::fixed << std::setprecision(8);
    formats::measure_width<1>();
    formats::measure_width<3>();
    formats::measure_width<7>();
    formats::measure_width<16>();
    formats::measure_width<32>();
    formats::measure_width<37>();
    formats::measure_width<64>();
    formats::measure_width<100>();
}
