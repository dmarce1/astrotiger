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

#include "dg/dg_transforms.hpp"

namespace {

template <typename T>
constexpr size_t laneCount() {
    if constexpr (stdx::is_simd_v<T>) {
        return T::size();
    } else {
        return 1;
    }
}

template <typename T, size_t count>
auto makeInput() {
    std::array<T, count> input;
    for (size_t i = 0; i < count; ++i) {
        if constexpr (stdx::is_simd_v<T>) {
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

template <int dimensions, int order, Degree degree, typename T>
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

    constexpr auto kLegendre = Quadrature::gaussLegendre;
    auto const nodes = makeInput<T, kSquareSize<dimensions, order>>();
    auto const& modes = [&]() -> decltype(auto) {
        if constexpr (degree == Degree::tensor) {
            return (nodes);
        } else {
            return makeInput<T, kModeSize<dimensions, order, degree>>();
        }
    }();
    if (extended) {
        constexpr auto kLobatto = Quadrature::gaussLobatto;
        auto const lobatto = makeInput<T, kNodeSize<dimensions, order, kLobatto>>();
        if constexpr (degree == Degree::tensor) {
            auto const nodal = [&]<Quadrature rule, Placement p>() {
                using DG = DgNodal<T, dimensions, order, rule>;
                constexpr bool gauss = rule == Quadrature::gaussLegendre;
                measure(gauss ? "gaussToSubcell" : "lobattoToSubcell", -1, nodes,
                    DG::template toSubcell<p>);
                measure(gauss ? "subcellToGauss" : "subcellToLobatto", -1, nodes,
                    DG::template fromSubcell<p>);
                for (int axis = 0; axis < dimensions; ++axis) {
                    measure(gauss ? "gaussStrong" : "lobattoStrong", axis, nodes,
                        [axis](auto& x) -> decltype(auto) {
                            return DG::template strongDerivative<p>(axis, x);
                        });
                    measure(gauss ? "gaussWeak" : "lobattoWeak", axis, nodes,
                        [axis](auto& x) -> decltype(auto) {
                            return DG::template weakDerivative<p>(axis, x);
                        });
                    measure(gauss ? "gaussProjected" : "lobattoProjected", axis, nodes,
                        [axis](auto& x) -> decltype(auto) {
                            return DG::template projectedDerivative<p>(axis, x);
                        });
                }
            };
            if (inPlace) {
                nodal.template operator()<kLegendre, Placement::inPlace>();
                nodal.template operator()<kLobatto, Placement::inPlace>();
                measure("dgBernstein2SubcellInPlace", -1, nodes,
                    dgBernstein2SubcellInPlace<T, dimensions, order>);
                measure("dgSubcell2BernsteinInPlace", -1, nodes,
                    dgSubcell2BernsteinInPlace<T, dimensions, order>);
            } else {
                nodal.template operator()<kLegendre, Placement::outOfPlace>();
                nodal.template operator()<kLobatto, Placement::outOfPlace>();
                measure("dgBernstein2Subcell", -1, nodes, dgBernstein2Subcell<T, dimensions, order>);
                measure("dgSubcell2Bernstein", -1, nodes, dgSubcell2Bernstein<T, dimensions, order>);
            }
        }
        if (inPlace) {
            measure("dgLegendre2SubcellInPlace", -1, nodes,
                dgLegendre2SubcellInPlace<T, dimensions, order, degree>);
            measure("dgSubcell2LegendreInPlace", -1, nodes,
                dgSubcell2LegendreInPlace<T, dimensions, order, degree>);
            measure("dgLegendre2BernsteinInPlace", -1, nodes,
                dgLegendre2BernsteinInPlace<T, dimensions, order, degree>);
            measure("dgBernstein2LegendreInPlace", -1, nodes,
                dgBernstein2LegendreInPlace<T, dimensions, order, degree>);
            measure("dgLegendre2TaylorInPlace", -1, modes,
                dgLegendre2TaylorInPlace<T, dimensions, order, degree>);
            measure("dgTaylor2LegendreInPlace", -1, modes,
                dgTaylor2LegendreInPlace<T, dimensions, order, degree>);
            measure("dgAnalyzeLobattoInPlace", -1, lobatto,
                dgAnalyzeInPlace<T, dimensions, order, kLobatto, degree>);
            measure("dgSynthesizeLobattoInPlace", -1, lobatto,
                dgSynthesizeInPlace<T, dimensions, order, kLobatto, degree>);
            if constexpr (order > 1) {
                for (int axis = 0; axis < dimensions; ++axis) {
                    measure("dgAnalyzeDerivativeLobattoInPlace", axis, lobatto,
                        [axis](auto& data) -> auto& {
                            return dgAnalyzeDerivativeInPlace<T, dimensions, order, kLobatto,
                                degree>(axis, data);
                        });
                }
            }
            return;
        }

        measure("dgLegendre2Subcell", -1, modes, dgLegendre2Subcell<T, dimensions, order, degree>);
        measure("dgSubcell2Legendre", -1, nodes, dgSubcell2Legendre<T, dimensions, order, degree>);
        measure("dgLegendre2Bernstein", -1, modes,
            dgLegendre2Bernstein<T, dimensions, order, degree>);
        measure("dgBernstein2Legendre", -1, nodes,
            dgBernstein2Legendre<T, dimensions, order, degree>);
        measure("dgLegendre2Taylor", -1, modes, dgLegendre2Taylor<T, dimensions, order, degree>);
        measure("dgTaylor2Legendre", -1, modes, dgTaylor2Legendre<T, dimensions, order, degree>);
        measure("dgAnalyzeLobatto", -1, lobatto, dgAnalyze<T, dimensions, order, kLobatto, degree>);
        auto const synthesize = [](auto const& input) {
            return dgSynthesize<T, dimensions, order, kLobatto, degree>(input);
        };
        measure("dgSynthesizeLobatto", -1, modes, synthesize);
        if constexpr (order > 1) {
            for (int axis = 0; axis < dimensions; ++axis) {
                measure("dgAnalyzeDerivativeLobatto", axis, lobatto, [axis](auto const& input) {
                    return dgAnalyzeDerivative<T, dimensions, order, kLobatto, degree>(axis, input);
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
                auto const trace = dgTrace<T, dimensions, order, degree>(face, input);
                result.faces[face] =
                    dgSynthesize<T, dimensions - 1, order, kLobatto, degree>(trace);
            }
            return result;
        });
        return;
    }

    if (inPlace) {
        measure("dgAnalyzeInPlace", -1, nodes,
            dgAnalyzeInPlace<T, dimensions, order, kLegendre, degree>);
        measure("dgSynthesizeInPlace", -1, nodes,
            dgSynthesizeInPlace<T, dimensions, order, kLegendre, degree>);
        if constexpr (order > 1) {
            for (int axis = 0; axis < dimensions; ++axis) {
                measure("dgAnalyzeDerivativeInPlace", axis, nodes, [axis](auto& data) -> auto& {
                    return dgAnalyzeDerivativeInPlace<T, dimensions, order, kLegendre, degree>(
                        axis, data);
                });
            }
        }
        for (int face = 0; face < 2 * dimensions; ++face) {
            measure("dgTraceInPlace", face, modes, [face](auto& data) -> auto& {
                return dgTraceInPlace<T, dimensions, order, degree>(face, data);
            });
            measure("dgLiftInPlace", face, modes, [face](auto& data) -> auto& {
                return dgLiftInPlace<T, dimensions, order, degree>(face, data);
            });
        }
        return;
    }
    auto const surface = makeInput<T, kModeSize<dimensions - 1, order, degree>>();
    measure("dgAnalyze", -1, nodes, dgAnalyze<T, dimensions, order, kLegendre, degree>);
    measure("dgSynthesize", -1, modes, dgSynthesize<T, dimensions, order, kLegendre, degree>);
    if constexpr (order > 1) {
        for (int axis = 0; axis < dimensions; ++axis) {
            measure("dgAnalyzeDerivative", axis, nodes, [axis](auto const& input) {
                return dgAnalyzeDerivative<T, dimensions, order, kLegendre, degree>(axis, input);
            });
        }
    }
    for (int face = 0; face < 2 * dimensions; ++face) {
        measure("dgTrace", face, modes, [face](auto const& input) {
            return dgTrace<T, dimensions, order, degree>(face, input);
        });
        measure("dgLift", face, surface, [face](auto const& input) {
            return dgLift<T, dimensions, order, degree>(face, input);
        });
    }
}

template <int dimensions, int order, Degree degree>
void benchmark(std::string_view const type, bool const inPlace, bool const extended) {
    if (type == "all" || type == "float") {
        run<dimensions, order, degree, float>("float", inPlace, extended);
    }
    if (type == "all" || type == "double") {
        run<dimensions, order, degree, double>("double", inPlace, extended);
    }
    if (type == "all" || type == "simd_float") {
        run<dimensions, order, degree, stdx::native_simd<float>>("simd_float", inPlace, extended);
    }
    if (type == "all" || type == "simd_double") {
        run<dimensions, order, degree, stdx::native_simd<double>>("simd_double", inPlace, extended);
    }
}

template <Degree degree>
constexpr void (*kRuns[4][4])(std::string_view, bool, bool) = {
    {benchmark<1, 1, degree>, benchmark<1, 2, degree>, benchmark<1, 3, degree>,
        benchmark<1, 4, degree>},
    {benchmark<2, 1, degree>, benchmark<2, 2, degree>, benchmark<2, 3, degree>,
        benchmark<2, 4, degree>},
    {benchmark<3, 1, degree>, benchmark<3, 2, degree>, benchmark<3, 3, degree>,
        benchmark<3, 4, degree>},
    {benchmark<4, 1, degree>, benchmark<4, 2, degree>, benchmark<4, 3, degree>,
        benchmark<4, 4, degree>}};

}    // namespace

int main(int const argc, char** const argv) {
    constexpr char kUsage[] =
        "Usage: dg_benchmark [dimensions=2 [order=3 [type=all [in_place]]]] [new] [total|tensor]\n"
        "Use dimensions 1-4, order 1-4 and type float, double, simd_float, simd_double or all.\n"
        "Use new to benchmark basis changes, Lobatto quadrature and tensor nodal operators.\n"
        "The final argument selects total degree (default) or tensor degree.\n";
    if (argc == 2 && std::string_view(argv[1]) == "--help") {
        std::fputs(kUsage, stdout);
        return 0;
    }
    std::string_view const last = argc > 1 ? argv[argc - 1] : "";
    bool const tensor = last == "tensor";
    int count = argc - int(tensor || last == "total");
    bool const extended = count > 1 && std::string_view(argv[count - 1]) == "new";
    count -= int(extended);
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
    if ((count > 4 && !inPlace) || dimensions < 1 || dimensions > 4 || order < 1 || order > 4 ||
        (type != "all" && type != "float" && type != "double" && type != "simd_float" &&
            type != "simd_double")) {
        std::fputs(kUsage, stderr);
        return 1;
    }
    auto const& runs = tensor ? kRuns<Degree::tensor> : kRuns<Degree::total>;
    std::puts(
        "dimensions,order,type,lanes,operator,axis_or_face,iterations,ns_per_call,ns_per_cell");
    runs[dimensions - 1][order - 1](type, inPlace, extended);
}
