#include <algorithm>
#include <array>
#include <charconv>
#include <chrono>
#include <cstddef>
#include <cstdio>
#include <string_view>
#include <system_error>
#include <type_traits>
#include <valarray>

#include "dg_transforms.hpp"

namespace {

template <typename T, size_t count>
auto makeInput(size_t batch) {
    std::array<T, count> input;
    for (size_t i = 0; i < count; ++i) {
        if constexpr (std::is_same_v<T, double>) {
            input[i] = (double(i) + 0.5) / count;
        } else {
            input[i].resize(batch);
            for (size_t j = 0; j < batch; ++j) {
                input[i][j] = (double(i) + double(j % 17) / 17 + 0.5) / count;
            }
        }
    }
    return input;
}

template <int dimensions, int order, typename T>
void run(size_t batch) {
    auto const measure = [batch](char const* name, int index, auto const& input, auto transform) {
        auto const sample = [&](size_t iterations) {
            auto const start = std::chrono::steady_clock::now();
            for (size_t i = 0; i < iterations; ++i) {
                auto const output = transform(input);
                // Keep all stores observable and prevent reuse across iterations.
                asm volatile("" : : "g"(&input), "g"(&output) : "memory");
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
        size_t const cells = batch ? batch : 1;
        std::printf("%d,%d,%s,%zu,%s,%d,%zu,%.3f,%.3f\n", dimensions, order,
            batch ? "valarray" : "scalar", cells, name, index, iterations, median, median / cells);
    };

    auto const nodes = makeInput<T, kSquareSize<dimensions, order>>(batch);
    auto const modes = makeInput<T, kTriangleSize<dimensions, order>>(batch);
    auto const surface = makeInput<T, kTriangleSize<dimensions - 1, order>>(batch);
    measure("dgAnalyze", -1, nodes, dgAnalyze<T, dimensions, order>);
    measure("dgSynthesize", -1, modes, dgSynthesize<T, dimensions, order>);
    if constexpr (order > 1) {
        for (int axis = 0; axis < dimensions; ++axis) {
            measure("dgAnalyzeDerivative", axis, nodes, [axis](auto const& input) {
                return dgAnalyzeDerivative<T, dimensions, order>(axis, input);
            });
        }
    }
    for (int face = 0; face < 2 * dimensions; ++face) {
        measure("dgTrace", face, modes,
            [face](auto const& input) { return dgTrace<T, dimensions, order>(face, input); });
        measure("dgTraceInverse", face, surface, [face](auto const& input) {
            return dgTraceInverse<T, dimensions, order>(face, input);
        });
    }
}

template <int dimensions, int order>
void benchmark(size_t batch) {
    if (batch) {
        run<dimensions, order, std::valarray<double>>(batch);
    } else {
        run<dimensions, order, double>(batch);
    }
}

}    // namespace

int main(int argc, char** argv) {
    constexpr char kUsage[] = "Usage: dg_benchmark [dimensions=2 [order=3 [batch=4096]]]\n"
                              "Use dimensions 1-3, order 1-4 and batch 0 for scalar double.\n";
    if (argc == 2 && std::string_view(argv[1]) == "--help") {
        std::fputs(kUsage, stdout);
        return 0;
    }
    std::array<size_t, 3> args{2, 3, 4096};
    for (int i = 1; i < argc; ++i) {
        std::string_view const arg(argv[i]);
        if (i > 3 || arg.empty()) {
            std::fputs(kUsage, stderr);
            return 1;
        }
        auto const [end, error] = std::from_chars(arg.begin(), arg.end(), args[i - 1]);
        if (error != std::errc{} || end != arg.end()) {
            std::fputs(kUsage, stderr);
            return 1;
        }
    }
    auto const [dimensions, order, batch] = args;
    if (dimensions < 1 || dimensions > 3 || order < 1 || order > 4) {
        std::fputs(kUsage, stderr);
        return 1;
    }
    constexpr void (*kRuns[3][4])(size_t) = {
        {benchmark<1, 1>, benchmark<1, 2>, benchmark<1, 3>, benchmark<1, 4>},
        {benchmark<2, 1>, benchmark<2, 2>, benchmark<2, 3>, benchmark<2, 4>},
        {benchmark<3, 1>, benchmark<3, 2>, benchmark<3, 3>, benchmark<3, 4>}};
    std::puts(
        "dimensions,order,type,cells,operator,axis_or_face,iterations,ns_per_call,ns_per_cell");
    kRuns[dimensions - 1][order - 1](batch);
}
