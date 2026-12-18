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
void run(char const* const type, bool const inPlace, bool const extended) {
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
    if (extended) {
        constexpr auto kLobatto = Quadrature::gaussLobatto;
        auto const lobatto = makeInput<T, kNodeSize<dimensions, order, kLobatto>>();
        if (inPlace) {
            measure("dgLegendreToBernsteinInPlace", -1, nodes,
                dgLegendreToBernsteinInPlace<T, dimensions, order>);
            measure("dgBernsteinToLegendreInPlace", -1, nodes,
                dgBernsteinToLegendreInPlace<T, dimensions, order>);
            measure("dgLegendreToTaylorInPlace", -1, modes,
                dgLegendreToTaylorInPlace<T, dimensions, order>);
            measure("dgTaylorToLegendreInPlace", -1, modes,
                dgTaylorToLegendreInPlace<T, dimensions, order>);
            measure("dgAnalyzeLobattoInPlace", -1, lobatto,
                dgAnalyzeInPlace<T, dimensions, order, kLobatto>);
            measure("dgSynthesizeLobattoInPlace", -1, lobatto,
                dgSynthesizeInPlace<T, dimensions, order, kLobatto>);
            if constexpr (order > 1) {
                for (int axis = 0; axis < dimensions; ++axis) {
                    measure("dgAnalyzeDerivativeLobattoInPlace", axis, lobatto,
                        [axis](auto& data) -> auto& {
                            return dgAnalyzeDerivativeInPlace<T, dimensions, order, kLobatto>(
                                axis, data);
                        });
                }
            }
            return;
        }

        measure("dgLegendreToBernstein", -1, modes, dgLegendreToBernstein<T, dimensions, order>);
        measure("dgBernsteinToLegendre", -1, nodes, dgBernsteinToLegendre<T, dimensions, order>);
        measure("dgLegendreToTaylor", -1, modes, dgLegendreToTaylor<T, dimensions, order>);
        measure("dgTaylorToLegendre", -1, modes, dgTaylorToLegendre<T, dimensions, order>);
        measure("dgAnalyzeLobatto", -1, lobatto, dgAnalyze<T, dimensions, order, kLobatto>);
        auto const synthesize = [](auto const& input) {
            return dgSynthesize<T, dimensions, order, kLobatto>(input);
        };
        measure("dgSynthesizeLobatto", -1, modes, synthesize);
        if constexpr (order > 1) {
            for (int axis = 0; axis < dimensions; ++axis) {
                measure("dgAnalyzeDerivativeLobatto", axis, lobatto, [axis](auto const& input) {
                    return dgAnalyzeDerivative<T, dimensions, order, kLobatto>(axis, input);
                });
            }
        }

        // Compare the single Lobatto grid with materializing all faces separately.
        measure("dgSynthesizeLobattoSeparateFaces", -1, modes, [synthesize](auto const& input) {
            using Face = std::array<T, kNodeSize<dimensions - 1, order, kLobatto>>;
            struct Result {
                std::array<T, kNodeSize<dimensions, order, kLobatto>> volume;
                std::array<Face, 2 * dimensions> faces;
            };
            Result result;
            result.volume = synthesize(input);
            for (int face = 0; face < 2 * dimensions; ++face) {
                auto const trace = dgTrace<T, dimensions, order>(face, input);
                result.faces[face] = dgSynthesize<T, dimensions - 1, order, kLobatto>(trace);
            }
            return result;
        });
        return;
    }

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
void benchmark(std::string_view const type, bool const inPlace, bool const extended) {
    if (type == "all" || type == "float") {
        run<dimensions, order, float>("float", inPlace, extended);
    }
    if (type == "all" || type == "double") {
        run<dimensions, order, double>("double", inPlace, extended);
    }
    if (type == "all" || type == "simd_float") {
        run<dimensions, order, simd::native_simd<float>>("simd_float", inPlace, extended);
    }
    if (type == "all" || type == "simd_double") {
        run<dimensions, order, simd::native_simd<double>>("simd_double", inPlace, extended);
    }
}

}    // namespace

int main(int const argc, char** const argv) {
    constexpr char kUsage[] =
        "Usage: dg_benchmark [dimensions=2 [order=3 [type=all [in_place]]]] [new]\n"
        "Use dimensions 1-3, order 1-4 and type float, double, simd_float, simd_double or all.\n"
        "Append new to benchmark the basis changes and Gauss-Lobatto kernels only.\n";
    if (argc == 2 && std::string_view(argv[1]) == "--help") {
        std::fputs(kUsage, stdout);
        return 0;
    }
    bool const extended = argc > 1 && std::string_view(argv[argc - 1]) == "new";
    int const count = argc - int(extended);
    std::array<size_t, 2> args{2, 3};
    for (int i = 1; i < count && i <= 2; ++i) {
        std::string_view const arg(argv[i]);
        auto const [end, error] = std::from_chars(arg.begin(), arg.end(), args[i - 1]);
        if (error != std::errc{} || end != arg.end()) {
            std::fputs(kUsage, stderr);
            return 1;
        }
    }
    auto const [dimensions, order] = args;
    std::string_view const type = count >= 4 ? argv[3] : "all";
    bool const inPlace = count == 5 && std::string_view(argv[4]) == "in_place";
    if ((count > 4 && !inPlace) || dimensions < 1 || dimensions > 3 || order < 1 || order > 4 ||
        (type != "all" && type != "float" && type != "double" && type != "simd_float" &&
            type != "simd_double")) {
        std::fputs(kUsage, stderr);
        return 1;
    }
    constexpr void (*kRuns[3][4])(std::string_view, bool, bool) = {
        {benchmark<1, 1>, benchmark<1, 2>, benchmark<1, 3>, benchmark<1, 4>},
        {benchmark<2, 1>, benchmark<2, 2>, benchmark<2, 3>, benchmark<2, 4>},
        {benchmark<3, 1>, benchmark<3, 2>, benchmark<3, 3>, benchmark<3, 4>}};
    std::puts(
        "dimensions,order,type,lanes,operator,axis_or_face,iterations,ns_per_call,ns_per_cell");
    kRuns[dimensions - 1][order - 1](type, inPlace, extended);
}
