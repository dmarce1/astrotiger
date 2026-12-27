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

#include "buffer.hpp"
#include "cpu_timer.hpp"
#include "formats.hpp"

namespace formats {

template <op O>
using unpack_type = std::conditional_t<O == unpack_f32, float, double>;

template <class T>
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
    void passes(std::size_t count, unpack_type<O> *unpacked = nullptr) {
        auto const n = a.size();
        for (std::size_t pass = 0; pass < count; ++pass) {
            for (std::size_t i = 0; i < n; ++i) {
                if constexpr (O == pack_f32 || O == pack_f64) {
                    auto const *p = source<O>();
                    if constexpr (std::is_floating_point_v<T>) out[i] = static_cast<T>(p[i]);
                    else out[i] = T::load(p + i * T::width);
                } else if constexpr (O == unpack_f32 || O == unpack_f64) {
                    if constexpr (std::is_floating_point_v<T>) unpacked[i] = static_cast<unpack_type<O>>(a[i]);
                    else a[i].store(unpacked + i * T::width);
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

template <std::size_t N>
struct suite {
    static constexpr auto n = (cpu_bench::target_values / N) * N;
    static constexpr int formats = 5;
    inputs src{n};
    field<float> f{src};
    field<double> d{src};
    field<bfp::block<N>> old{src};
    field<bfp::integer_block<N>> integer{src};
    field<bfp::hybrid_block<N>> hybrid{src};

    template <op O>
    static auto destinations() {
        std::array<cpu_bench::buffer<unpack_type<O>>, formats> dst;
        if constexpr (O == unpack_f32 || O == unpack_f64) {
            for (auto &v : dst) {
                v.resize(n);
                cpu_bench::check_alignment(v);
            }
        }
        return dst;
    }

    template <op O>
    void run() {
        constexpr int rounds = 2 * formats;
        constexpr bool unpack = O == unpack_f32 || O == unpack_f64;
        auto dst = destinations<O>();
        std::array<sample, formats> timers{
            f.template timer<O>(n, dst[0].data()), d.template timer<O>(n, dst[1].data()),
            old.template timer<O>(n, dst[2].data()), integer.template timer<O>(n, dst[3].data()),
            hybrid.template timer<O>(n, dst[4].data())};
        std::array<double, rounds> samples[formats];
        // Rotate the starting format and run each rotation in both directions.
        for (int r = 0; r < rounds; ++r) {
            for (int j = 0; j < formats; ++j) {
                int const k = (r < formats ? r + j : r - j) % formats;
                samples[k][r] = timers[k]();
            }
        }
        for (std::size_t i = 0; i < n; ++i) {
            auto const read = [&](auto const &field, int k) {
                if constexpr (unpack) return double(dst[k][i]);
                else return field.value(i);
            };
            auto const x = read(f, 0);
            auto const y = read(d, 1);
            check_result<O>(src, i, x, y, read(old, 2));
            check_result<O>(src, i, x, y, read(integer, 3));
            check_result<O>(src, i, x, y, read(hybrid, 4));
        }
        std::cout << N << ',' << names[O];
        for (auto &t : samples) {
            std::sort(t.begin(), t.end());
            std::cout << ',' << (t[formats - 1] + t[formats]) / 2;
        }
        std::cout << '\n';
    }
};

template <class T>
void profile(std::string_view name) {
    inputs src(cpu_bench::target_values);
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
void measure_width(bool check_layout) {
    suite<N> s;
    if (check_layout) {
        s.template destinations<unpack_f32>();
        s.template destinations<unpack_f64>();
    } else {
        operations(s);
    }
}

} // namespace formats

int main(int argc, char **argv) {
    if (argc == 4 && std::string_view(argv[1]) == "--profile") {
        std::string_view const mode = argv[2];
        if (mode == "float") formats::profile<float>(argv[3]);
        else if (mode == "double") formats::profile<double>(argv[3]);
        else if (mode == "old") formats::profile<bfp::block<64>>(argv[3]);
        else if (mode == "integer") formats::profile<bfp::integer_block<64>>(argv[3]);
        else if (mode == "hybrid") formats::profile<bfp::hybrid_block<64>>(argv[3]);
        else throw std::invalid_argument("unknown mode");
        return 0;
    }
    bool const check_layout = argc == 2 && std::string_view(argv[1]) == "--check-layout";
    if (argc != 1 && !check_layout) return 1;
    if (!check_layout)
        std::cout << "width,operation,float_ns,double_ns,bfp_ns,integer_ns,hybrid_ns\n"
                  << std::fixed << std::setprecision(8);
    formats::measure_width<1>(check_layout);
    formats::measure_width<3>(check_layout);
    formats::measure_width<7>(check_layout);
    formats::measure_width<16>(check_layout);
    formats::measure_width<32>(check_layout);
    formats::measure_width<37>(check_layout);
    formats::measure_width<64>(check_layout);
    formats::measure_width<100>(check_layout);
}
