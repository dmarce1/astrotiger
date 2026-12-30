#include <algorithm>
#include <array>
#include <cstddef>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <string_view>

#ifdef BFP_COMPARE_HYBRID
#include <baseline/bfp.hpp>
#endif

#include "cpu_field.hpp"

namespace formats {

#ifdef BFP_COMPARE_ASM
static_assert(bfp::avx512_asm_available, "The assembly benchmark requires full-width x86-64 AVX-512");
#endif

template <std::size_t N>
struct suite {
    static constexpr auto n = (cpu_bench::target_values / N) * N;
    inputs src{n};
    field<float> f{src};
    field<double> d{src};
#ifdef BFP_COMPARE_ASM
    static constexpr int formats = 4;
    field<bfp::hybrid_block<N>, true> old{src};
    field<bfp::asm_hybrid_block<N>, true> hybrid{src};
#elif defined(BFP_COMPARE_HYBRID)
    static constexpr int formats = 4;
    field<baseline::hybrid_block<N>> old{src};
    field<bfp::hybrid_block<N>, true> hybrid{src};
#else
    static constexpr int formats = 5;
    field<bfp::block<N>> old{src};
    field<bfp::integer_block<N>> integer{src};
    field<bfp::hybrid_block<N>, true> hybrid{src};
#endif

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
            old.template timer<O>(n, dst[2].data()),
#if !defined(BFP_COMPARE_HYBRID) && !defined(BFP_COMPARE_ASM)
            integer.template timer<O>(n, dst[3].data()),
#endif
            hybrid.template timer<O>(n, dst.back().data())};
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
#if !defined(BFP_COMPARE_HYBRID) && !defined(BFP_COMPARE_ASM)
            check_result<O>(src, i, x, y, read(integer, 3));
#endif
            check_result<O>(src, i, x, y, read(hybrid, formats - 1));
        }
#if defined(BFP_COMPARE_HYBRID) || defined(BFP_COMPARE_ASM)
        if constexpr (unpack) {
            if (dst[2] != dst.back()) throw std::runtime_error("hybrid unpack mismatch");
        } else {
            for (std::size_t i = 0; i < hybrid.out.size(); ++i) {
                if (old.out[i].exponent != hybrid.out[i].exponent ||
                    old.out[i].mantissa != hybrid.out[i].mantissa)
                    throw std::runtime_error("hybrid representation mismatch");
            }
        }
#endif
        std::cout << N << ',' << names[O];
        for (auto &t : samples) {
            std::sort(t.begin(), t.end());
            std::cout << ',' << (t[formats - 1] + t[formats]) / 2;
        }
        std::cout << '\n';
    }
};

template <class T, bool Direct = false>
void profile(std::string_view name) {
    inputs src(cpu_bench::target_values);
    field<T, Direct> target(src);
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
#ifdef BFP_COMPARE_ASM
        else if (mode == "intrinsics") formats::profile<bfp::hybrid_block<64>, true>(argv[3]);
        else if (mode == "assembly") formats::profile<bfp::asm_hybrid_block<64>, true>(argv[3]);
#elif defined(BFP_COMPARE_HYBRID)
        else if (mode == "baseline") formats::profile<baseline::hybrid_block<64>>(argv[3]);
#else
        else if (mode == "old") formats::profile<bfp::block<64>>(argv[3]);
        else if (mode == "integer") formats::profile<bfp::integer_block<64>>(argv[3]);
#endif
        else if (mode == "hybrid") formats::profile<bfp::hybrid_block<64>, true>(argv[3]);
        else throw std::invalid_argument("unknown mode");
        return 0;
    }
    bool const check_layout = argc == 2 && std::string_view(argv[1]) == "--check-layout";
    if (argc != 1 && !check_layout) return 1;
    if (!check_layout) {
#ifdef BFP_COMPARE_ASM
        std::cout << "width,operation,float_ns,double_ns,intrinsics_ns,assembly_ns\n";
#elif defined(BFP_COMPARE_HYBRID)
        std::cout << "width,operation,float_ns,double_ns,baseline_ns,hybrid_ns\n";
#else
        std::cout << "width,operation,float_ns,double_ns,bfp_ns,integer_ns,hybrid_ns\n";
#endif
        std::cout << std::fixed << std::setprecision(8);
    }
    formats::measure_width<1>(check_layout);
    formats::measure_width<3>(check_layout);
    formats::measure_width<7>(check_layout);
    formats::measure_width<16>(check_layout);
    formats::measure_width<32>(check_layout);
    formats::measure_width<37>(check_layout);
    formats::measure_width<64>(check_layout);
    formats::measure_width<100>(check_layout);
}
