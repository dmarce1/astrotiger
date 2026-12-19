// Time one mean check and the first M1 Bernstein reduction per cell.
#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <experimental/simd>
#include <random>
#include <stdexcept>
#include <vector>

#include "dg/dg_m1.hpp"
#include "dg_m1_reference.hpp"
#include "radiation_state.hpp"

namespace {

constexpr size_t batch = 32;
constexpr size_t samples = 11;

template <typename T>
using Results = std::array<DgM1Limit<T>, batch>;

template <typename T>
using Kernel = void (*)(T const *, Results<T> &);

template <typename T, int dimensions, int order, Degree degree, bool streaming>
void evaluate(T const *input, Results<T> &results) {
    constexpr int modes = kModeSize<dimensions, order, degree>;
    for (auto &result : results) {
        auto const read = [&](int f, int m) { return input[f * modes + m]; };
        RadiationState<T, dimensions> mean;
        for (int f = 0; f <= dimensions; ++f) {
            mean[f] = read(f, 0);
        }
        if (!mean.sanityCheck()) {
            throw std::runtime_error("Invalid M1 benchmark mean");
        }
        if constexpr (streaming) {
            result = dgM1MinimumTheta<T, dimensions, order, degree>(read);
        } else {
            result = dgM1Reference<T, dimensions, order, degree>(read);
        }
        input += (dimensions + 1) * modes;
    }
}

template <typename T>
void initialize(std::vector<T> &input, int dimensions, int modes, bool limiting) {
    using Scalar = typename ElementType<T>::type;
    std::mt19937 engine(42);
    std::uniform_real_distribution<double> random(-1, 1);
    for (size_t j = 0; j < input.size(); ++j) {
        int const f = (j / modes) % (dimensions + 1);
        int const m = j % modes;
        auto const draw = [&]() {
            double const x = random(engine);
            if (m == 0) {
                return Scalar((f == dimensions ? 1 : 0) + 0.0625 * x);
            }
            // Increase only the first linear flux mode to cross the cone.
            if (f == 0 && m == 1) {
                return Scalar(limiting ? std::copysign(1.1 + 0.3 * std::abs(x), x) : 0.1 * x);
            }
            return Scalar(0.002 * x / (m * m));
        };
        if constexpr (stdx::is_simd_v<T>) {
            for (size_t lane = 0; lane < T::size(); ++lane) {
                input[j][lane] = draw();
            }
        } else {
            input[j] = draw();
        }
    }
}

// Share calibration and timing code across shapes. Dispatch once per batch.
template <typename T>
void benchmark(char const *name, Degree degree, int dimensions, int order, int modes, int controls,
    Kernel<T> full, Kernel<T> streaming) {
    constexpr size_t lanes = [] {
        if constexpr (stdx::is_simd_v<T>) {
            return T::size();
        } else {
            return size_t(1);
        }
    }();
    char const *layout = degree == Degree::total ? "total" : "tensor";
    std::vector<T> input(batch * (dimensions + 1) * modes);
    Results<T> reference, results;
    for (bool limiting : {false, true}) {
        char const *profile = limiting ? "limiting" : "smooth";
        initialize(input, dimensions, modes, limiting);
        full(input.data(), reference);
        streaming(input.data(), results);
        for (size_t j = 0; j < batch; ++j) {
            auto const &expected = reference[j];
            auto const &actual = results[j];
            // Piecewise constants can only exercise the shared mean check.
            bool const active = limiting && order > 1;
            bool const validProfile = active ?
                !expected.interior && stdx::all_of(expected.theta > T(0) && expected.theta < T(1)) :
                expected.interior && stdx::all_of(expected.theta == T(1));
            if (!validProfile || expected.interior != actual.interior ||
                !stdx::all_of(expected.theta == actual.theta)) {
                std::fprintf(stderr, "%s %s D=%d N=%d %s pack=%zu\n", name, layout, dimensions,
                    order, profile, j);
                throw std::runtime_error(validProfile ? "M1 reductions differ" :
                                                        "Unexpected M1 limiting profile");
            }
        }
        auto const measure = [&](Kernel<T> kernel, size_t repeats) {
            auto const start = std::chrono::steady_clock::now();
            for (size_t i = 0; i < repeats; ++i) {
                kernel(input.data(), results);
                asm volatile("" : : "m"(results) : "memory");
            }
            auto const elapsed = std::chrono::steady_clock::now() - start;
            return std::chrono::duration<double, std::nano>(elapsed).count();
        };
        size_t repeats = 1;
        while (std::min(measure(full, repeats), measure(streaming, repeats)) < 1e6) {
            repeats *= 2;
        }
        std::array<double, samples> before, after;
        for (size_t i = 0; i < samples; ++i) {
            if (i % 2 == 0) {
                before[i] = measure(full, repeats);
                after[i] = measure(streaming, repeats);
            } else {
                after[i] = measure(streaming, repeats);
                before[i] = measure(full, repeats);
            }
        }
        std::ranges::sort(before);
        std::ranges::sort(after);
        double const cells = repeats * batch * lanes;
        double const oldTime = before[samples / 2] / cells;
        double const newTime = after[samples / 2] / cells;
        std::printf("%s,%s,%d,%d,%s,%zu,%d,%d,%.6f,%.6f,%.3f\n", name, layout, dimensions,
            order, profile, lanes, modes, controls, oldTime, newTime, oldTime / newTime);
    }
}

template <typename T, Degree degree, int dimensions = 1, int order = 1>
void run(char const *name) {
    benchmark<T>(name, degree, dimensions, order, kModeSize<dimensions, order, degree>,
        kSquareSize<dimensions, order>, evaluate<T, dimensions, order, degree, false>,
        evaluate<T, dimensions, order, degree, true>);
    if constexpr (order < 4) {
        run<T, degree, dimensions, order + 1>(name);
    } else if constexpr (dimensions < 4) {
        run<T, degree, dimensions + 1>(name);
    } else if constexpr (degree == Degree::total) {
        run<T, Degree::tensor>(name);
    }
}

}    // namespace

int main() {
    std::puts("type,degree,dimensions,order,profile,lanes,modes,controls,"
              "full_ns_per_cell,streaming_ns_per_cell,speedup");
    run<double, Degree::total>("double");
    run<stdx::native_simd<double>, Degree::total>("simd_double");
    run<float, Degree::total>("float");
    run<stdx::native_simd<float>, Degree::total>("simd_float");
}
