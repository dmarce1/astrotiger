// Compare a full, disjoint control net and reduction with the minimum-only kernel.
#include <algorithm>
#include <array>
#include <chrono>
#include <cstddef>
#include <cstdio>
#include <experimental/simd>
#include <random>
#include <stdexcept>
#include <type_traits>

#include "dg/dg_transforms.hpp"

namespace {

template <typename T, int dimensions, int order>
void benchmark(char const *name) {
    constexpr size_t batch = 32;
    constexpr size_t samples = 11;
    constexpr size_t lanes = [] {
        if constexpr (stdx::is_simd_v<T>) {
            return T::size();
        } else {
            return size_t(1);
        }
    }();
    using Modes = std::array<T, kModeSize<dimensions, order>>;
    std::array<Modes, batch> inputs;
    std::array<T, batch> results;
    std::mt19937 engine(42);
    std::uniform_real_distribution<double> random(-1, 1);
    for (auto &cell : inputs) {
        for (T &mode : cell) {
            if constexpr (stdx::is_simd_v<T>) {
                mode = T([&](auto) { return typename T::value_type(random(engine)); });
            } else {
                mode = T(random(engine));
            }
        }
    }
    auto const full = [](Modes const &cell) {
        using std::min;
        auto const net = dgLegendre2Bernstein<T, dimensions, order>(cell);
        T result = net.front();
        for (size_t j = 1; j < net.size(); ++j) {
            result = min(result, net[j]);
        }
        return result;
    };
    auto const minimum = [](Modes const &cell) {
        return dgBernsteinMinimum<T, dimensions, order>(cell);
    };
    for (auto const &cell : inputs) {
        if (!stdx::all_of(full(cell) == minimum(cell))) {
            throw std::runtime_error("Bernstein minima differ");
        }
    }
    auto const measure = [&](auto kernel, size_t repeats) {
        auto const start = std::chrono::steady_clock::now();
        for (size_t i = 0; i < repeats; ++i) {
            for (size_t j = 0; j < batch; ++j) {
                results[j] = kernel(inputs[j]);
            }
            // Consume the batch and invalidate cached loads between repetitions.
            asm volatile("" : : "m"(results) : "memory");
        }
        auto const elapsed = std::chrono::steady_clock::now() - start;
        return std::chrono::duration<double, std::nano>(elapsed).count();
    };
    size_t repeats = 64;
    while (measure(full, repeats) < 1e6) {
        repeats *= 2;
    }
    measure(minimum, repeats);
    std::array<double, samples> before, after;
    for (size_t i = 0; i < samples; ++i) {
        if (i % 2 == 0) {
            before[i] = measure(full, repeats);
            after[i] = measure(minimum, repeats);
        } else {
            after[i] = measure(minimum, repeats);
            before[i] = measure(full, repeats);
        }
    }
    std::ranges::sort(before);
    std::ranges::sort(after);
    double const cells = repeats * batch * lanes;
    double const oldTime = before[samples / 2] / cells;
    double const newTime = after[samples / 2] / cells;
    std::printf("%s,%d,%d,%zu,%zu,%d,%d,%.6f,%.6f,%.3f\n", name, dimensions, order, lanes,
        Modes{}.size(), kSquareSize<dimensions, order>,
        order <= 2 ? 1 : (order + 1) / 2 * kSquareSize<dimensions - 1, order>,
        oldTime, newTime, oldTime / newTime);
}

template <typename T, int dimensions = 1>
void run(char const *name) {
    benchmark<T, dimensions, 1>(name);
    benchmark<T, dimensions, 2>(name);
    benchmark<T, dimensions, 3>(name);
    benchmark<T, dimensions, 4>(name);
    if constexpr (dimensions < 4) {
        run<T, dimensions + 1>(name);
    }
}

}    // namespace

int main() {
    std::puts("type,dimensions,order,lanes,modes,controls,candidates,full_ns_per_cell,minimum_ns_per_cell,speedup");
    run<double>("double");
    run<stdx::native_simd<double>>("simd_double");
    run<float>("float");
    run<stdx::native_simd<float>>("simd_float");
}
