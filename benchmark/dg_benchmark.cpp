#include <algorithm>
#include <array>
#include <charconv>
#include <chrono>
#include <cstddef>
#include <cstdio>
#include <experimental/simd>
#include <string_view>
#include <system_error>
#include <type_traits>

#include "dg_transforms.hpp"

namespace {

namespace simd = std::experimental;

template <typename T>
constexpr size_t laneCount() {
    if constexpr (simd::is_simd_v<T>) {
        return T::size();
    } else {
        return 1;
    }
}

template <typename T, size_t count>
auto makeInput() {
    std::array<T, count> input;
    for (size_t i = 0; i < count; ++i) {
        if constexpr (simd::is_simd_v<T>) {
            using Scalar = typename T::value_type;
            input[i] = T([i](auto lane) {
                return Scalar((i + (double(lane) + 0.5) / T::size()) / count);
            });
        } else {
            input[i] = T((i + 0.5) / count);
        }
    }
    return input;
}

template <int dimensions, int order, typename T>
void run(char const* type, bool inPlace) {
    auto const measure = [type]<typename Input>(
                             char const* name, int index, Input const& input, auto transform) {
        constexpr size_t kBatch = 8;
        auto const sample = [&](size_t iterations) {
            using Clock = std::chrono::steady_clock;
            if constexpr (std::is_reference_v<std::invoke_result_t<decltype(transform), Input&>>) {
                // Give each destructive call fresh data. Exclude the refill from the timer.
                std::array<Input, kBatch> data;
                Clock::duration elapsed{};
                for (size_t i = 0; i < iterations; i += kBatch) {
                    data.fill(input);
                    asm volatile("" : : "g"(&data) : "memory");
                    auto const start = Clock::now();
                    for (auto& item : data) {
                        transform(item);
                    }
                    asm volatile("" : : "g"(&data) : "memory");
                    elapsed += Clock::now() - start;
                }
                return elapsed;
            } else {
                auto const start = Clock::now();
                for (size_t i = 0; i < iterations; ++i) {
                    auto const output = transform(input);
                    // Keep all stores observable and prevent reuse across iterations.
                    asm volatile("" : : "g"(&input), "g"(&output) : "memory");
                }
                return Clock::now() - start;
            }
        };
        size_t iterations = kBatch;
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
        constexpr size_t kLanes = laneCount<T>();
        std::printf("%d,%d,%s,%zu,%s,%d,%zu,%.3f,%.3f\n", dimensions, order,
            type, kLanes, name, index, iterations, median, median / kLanes);
    };

    auto const nodes = makeInput<T, kSquareSize<dimensions, order>>();
    auto const modes = makeInput<T, kTriangleSize<dimensions, order>>();
    if (inPlace) {
        measure("dgAnalyzeInPlace", -1, nodes, dgAnalyzeInPlace<T, dimensions, order>);
        measure("dgSynthesizeInPlace", -1, nodes, dgSynthesizeInPlace<T, dimensions, order>);
        if constexpr (order > 1) {
            for (int axis = 0; axis < dimensions; ++axis) {
                measure("dgAnalyzeDerivativeInPlace", axis, nodes, [axis](auto& data) -> auto& {
                    return dgAnalyzeDerivativeInPlace<T, dimensions, order>(axis, data);
                });
            }
        }
        for (int face = 0; face < 2 * dimensions; ++face) {
            measure("dgTraceInPlace", face, modes, [face](auto& data) -> auto& {
                return dgTraceInPlace<T, dimensions, order>(face, data);
            });
            measure("dgTraceInverseInPlace", face, modes, [face](auto& data) -> auto& {
                return dgTraceInverseInPlace<T, dimensions, order>(face, data);
            });
        }
        return;
    }
    auto const surface = makeInput<T, kTriangleSize<dimensions - 1, order>>();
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
void benchmark(std::string_view type, bool inPlace) {
    if (type == "all" || type == "float") {
        run<dimensions, order, float>("float", inPlace);
    }
    if (type == "all" || type == "double") {
        run<dimensions, order, double>("double", inPlace);
    }
    if (type == "all" || type == "simd_float") {
        run<dimensions, order, simd::native_simd<float>>("simd_float", inPlace);
    }
    if (type == "all" || type == "simd_double") {
        run<dimensions, order, simd::native_simd<double>>("simd_double", inPlace);
    }
}

}    // namespace

int main(int argc, char** argv) {
    constexpr char kUsage[] =
        "Usage: dg_benchmark [dimensions=2 [order=3 [type=all [in_place]]]]\n"
        "Use dimensions 1-3, order 1-4 and type float, double, simd_float, simd_double or all.\n";
    if (argc == 2 && std::string_view(argv[1]) == "--help") {
        std::fputs(kUsage, stdout);
        return 0;
    }
    std::array<size_t, 2> args{2, 3};
    for (int i = 1; i < argc && i <= 2; ++i) {
        std::string_view const arg(argv[i]);
        auto const [end, error] = std::from_chars(arg.begin(), arg.end(), args[i - 1]);
        if (error != std::errc{} || end != arg.end()) {
            std::fputs(kUsage, stderr);
            return 1;
        }
    }
    auto const [dimensions, order] = args;
    std::string_view const type = argc >= 4 ? argv[3] : "all";
    bool const inPlace = argc == 5 && std::string_view(argv[4]) == "in_place";
    if ((argc > 4 && !inPlace) || dimensions < 1 || dimensions > 3 || order < 1 || order > 4 ||
        (type != "all" && type != "float" && type != "double" && type != "simd_float" &&
            type != "simd_double")) {
        std::fputs(kUsage, stderr);
        return 1;
    }
    constexpr void (*kRuns[3][4])(std::string_view, bool) = {
        {benchmark<1, 1>, benchmark<1, 2>, benchmark<1, 3>, benchmark<1, 4>},
        {benchmark<2, 1>, benchmark<2, 2>, benchmark<2, 3>, benchmark<2, 4>},
        {benchmark<3, 1>, benchmark<3, 2>, benchmark<3, 3>, benchmark<3, 4>}};
    std::puts(
        "dimensions,order,type,lanes,operator,axis_or_face,iterations,ns_per_call,ns_per_cell");
    kRuns[dimensions - 1][order - 1](type, inPlace);
}
