#include <algorithm>
#include <array>
#include <chrono>
#include <cstddef>
#include <cstdio>
#include <experimental/simd>
#include <type_traits>
#include <vector>

#include "box.hpp"

namespace {

namespace simd = std::experimental;
using Native = simd::native_simd<double>;

bool benchmark(std::ptrdiff_t columns) {
    constexpr std::ptrdiff_t kRows = 64;
    constexpr std::ptrdiff_t kWidth = Native::size();
    Box<2> const box{{0, 0}, {kRows, columns}};
    std::vector<double> input(box.volume());
    std::vector<double> output(input.size());
    for (size_t i = 0; i < input.size(); ++i) {
        input[i] = double(i % 251) / 256;
    }

    auto const apply = [&]<typename V>(size_t i) {
        if constexpr (std::is_same_v<V, double>) {
            output[i] = input[i] * input[i] + 0.5;
        } else {
            V const x(input.data() + i, simd::element_aligned);
            (x * x + 0.5).copy_to(output.data() + i, simd::element_aligned);
        }
    };

    auto const measure = [&](char const* name, auto kernel) {
        std::fill(output.begin(), output.end(), 0.0);
        kernel();
        // The dyadic inputs make the multiply and add exact with or without contraction.
        for (size_t i = 0; i < input.size(); ++i) {
            if (output[i] != input[i] * input[i] + 0.5) {
                std::fprintf(
                    stderr, "%s failed at column count %td, offset %zu\n", name, columns, i);
                return false;
            }
        }

        auto const sample = [&](size_t iterations) {
            auto const start = std::chrono::steady_clock::now();
            for (size_t i = 0; i < iterations; ++i) {
                kernel();
                asm volatile("" : : "g"(input.data()), "g"(output.data()) : "memory");
            }
            return std::chrono::steady_clock::now() - start;
        };
        size_t iterations = 1;
        while (sample(iterations) < std::chrono::milliseconds(5)) {
            iterations *= 2;
        }
        std::array<double, 7> times;
        for (double& time : times) {
            time =
                std::chrono::duration<double, std::nano>(sample(iterations)).count() / iterations;
        }
        std::sort(times.begin(), times.end());
        double const median = times[times.size() / 2];
        std::printf("%td,%td,%td,%s,%zu,%.3f,%.3f\n", kRows, columns, kWidth, name, iterations,
            median, median / input.size());
        return true;
    };

    auto const scalar = [&] {
        forEach(
            box, [&](auto const& index) { apply.template operator()<double>(box.flatten(index)); });
    };
    auto const scalarTail = [&] {
        for (std::ptrdiff_t row = 0; row < kRows; ++row) {
            auto i = row * columns;
            auto const end = i + columns;
            for (; i + kWidth <= end; i += kWidth) {
                apply.template operator()<Native>(i);
            }
            for (; i < end; ++i) {
                apply.template operator()<double>(i);
            }
        }
    };
    auto const simdTail = [&] {
        forEachSimd<double>(box, [&]<typename V>(auto const& index) {
            apply.template operator()<V>(box.flatten(index));
        });
    };
    return measure("forEach", scalar) && measure("native_scalar_tail", scalarTail) &&
        measure("forEachSimd", simdTail);
}

}    // namespace

int main() {
    std::puts("rows,columns,native_width,method,iterations,ns_per_call,ns_per_cell");
    for (int columns : {3, 7, 8, 15, 16, 127, 128, 129, 135}) {
        if (!benchmark(columns)) {
            return 1;
        }
    }
}
