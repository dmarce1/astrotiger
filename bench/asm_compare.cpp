#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <string_view>

#include <original/bfp.hpp>

#include "cpu_field.hpp"

namespace formats {

static_assert(original::avx512_asm_available && bfp::avx512_asm_available,
              "Three-way comparison requires full-width AVX-512 assembly");

constexpr int variants = 3;
constexpr int rounds = 2 * variants;

// All six permutations per case. The next invocation starts one column later.
constexpr int column(int rotation, int round, int position) {
    int const step = round < variants ? position : variants - position;
    return (rotation + round + step) % variants;
}

constexpr bool balanced() {
    for (int start = 0; start < variants; ++start) {
        int seen[variants][variants]{};
        for (int r = 0; r < rounds; ++r) {
            int const a = column(start, r, 0);
            int const b = column(start, r, 1);
            int const c = column(start, r, 2);
            if (a == b || a == c || b == c || ++seen[a][b] != 1) return false;
        }
        if (column(start, 0, 0) != start) return false;
    }
    return true;
}
static_assert(balanced());

template <std::size_t N>
struct comparison {
    static constexpr auto n = cpu_bench::target_values / N * N;
    int rotation;
    inputs src{n};
    field<original::hybrid_block<N>, true> intrinsics{src};
    field<original::asm_hybrid_block<N>, true> assembly{src};
    field<bfp::asm_hybrid_block<N>, true> optimized{src};

    template <op O>
    void run() {
        constexpr bool unpack = O == unpack_f32 || O == unpack_f64;
        std::array<cpu_bench::buffer<unpack_type<O>>, variants> dst;
        if constexpr (unpack) {
            for (auto &v : dst) v.resize(n);
            cpu_bench::check_alignment(dst[0], dst[1], dst[2]);
        }

        std::array<std::array<double, rounds>, variants> samples;
        if (rotation < 0) {
            intrinsics.template passes<O>(1, dst[0].data());
            assembly.template passes<O>(1, dst[1].data());
            optimized.template passes<O>(1, dst[2].data());
        } else {
            std::array<sample, variants> timers{
                intrinsics.template timer<O>(n, dst[0].data()),
                assembly.template timer<O>(n, dst[1].data()),
                optimized.template timer<O>(n, dst[2].data())};
            for (int r = 0; r < rounds; ++r) {
                for (int j = 0; j < variants; ++j) {
                    int const k = column(rotation, r, j);
                    samples[k][r] = timers[k]();
                }
            }
        }

        // Exact agreement first, then check the common value against long double.
        if constexpr (unpack) {
            if (dst[0] != dst[1] || dst[0] != dst[2]) throw std::runtime_error("unpack mismatch");
        } else {
            for (std::size_t i = 0; i < n / N; ++i) {
                auto const &ref = intrinsics.out[i];
                auto const same = [&](auto const &x) {
                    return ref.exponent == x.exponent && ref.mantissa == x.mantissa;
                };
                if (!same(assembly.out[i]) || !same(optimized.out[i]))
                    throw std::runtime_error("BFP representation mismatch");
            }
        }
        for (std::size_t i = 0; i < n; ++i) {
            auto const ref = arithmetic<O>(static_cast<long double>(src.x[i]),
                                           static_cast<long double>(src.y[i]));
            double const value = unpack ? double(dst[0][i]) : intrinsics.value(i);
            if (!(std::abs(value - ref) <= 1e-9L * std::max(1.0L, std::abs(ref))))
                throw std::runtime_error("BFP reference mismatch");
        }
        if (rotation < 0) return;
        std::cout << N << ',' << names[O];
        for (auto &t : samples) {
            std::sort(t.begin(), t.end());
            std::cout << ',' << (t[rounds / 2 - 1] + t[rounds / 2]) * 0.5;
        }
        std::cout << '\n';
    }
};

template <std::size_t N>
void measure(int rotation) {
    comparison<N> suite{rotation};
    operations(suite);
}

} // namespace formats

int main(int argc, char **argv) {
    std::string_view const arg = argc == 2 ? argv[1] : "";
    int rotation = -1;
    if (arg != "--check") {
        if (arg != "0" && arg != "1" && arg != "2") {
            std::cerr << "usage: bfp_asm_compare 0|1|2|--check\n";
            return 1;
        }
        rotation = arg[0] - '0';
        std::cerr << "First order";
        constexpr char const *labels[] = {"intrinsics", "assembly", "optimized"};
        for (int j = 0; j < formats::variants; ++j)
            std::cerr << ' ' << labels[formats::column(rotation, 0, j)];
        std::cerr << '\n';
        std::cout << "width,operation,intrinsics_ns,assembly_ns,optimized_ns\n"
                  << std::fixed << std::setprecision(8);
    }
    formats::measure<1>(rotation);
    formats::measure<3>(rotation);
    formats::measure<7>(rotation);
    formats::measure<16>(rotation);
    formats::measure<32>(rotation);
    formats::measure<37>(rotation);
    formats::measure<64>(rotation);
    formats::measure<100>(rotation);
}
