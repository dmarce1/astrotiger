#include <algorithm>
#include <array>
#include <bit>
#include <chrono>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <experimental/simd>
#include <type_traits>
#include <utility>

#include "dg/dg_transforms.hpp"

namespace {

struct Shape {
    int dimensions;
    int order;
    char const* degree;
    char const* rule;
};

template <typename V, size_t count>
struct Trial {
    using Scalar = typename V::value_type;
    using Buffer = std::array<V, count>;
    static constexpr size_t kBatch = std::clamp<size_t>(16384 / sizeof(Buffer), 1, 256);
    using Batch = std::array<Buffer, kBatch>;

    template <auto operation>
    static void run(Shape const shape, char const* name, size_t const outputs, int const index = -1) {
        measure(shape, name, outputs, index, [](Batch& batch, int const axis) {
            for (auto& data : batch) {
                if constexpr (std::is_invocable_v<decltype(operation), int, Buffer&>) {
                    operation(axis, data);
                } else {
                    operation(data);
                }
            }
        });
    }

    [[gnu::noinline]] static void measure(Shape const shape, char const* name, size_t const outputs,
        int const index, void (*process)(Batch&, int)) {
        Buffer input;
        for (size_t i = 0; i < count; ++i) {
            input[i] = V([i](auto lane) {
                uint32_t x = uint32_t(1 + i * V::size() + lane) * 0x9e3779b9U;
                x = (x ^ (x >> 16)) * 0x85ebca6bU;
                return Scalar(x >> 8) * Scalar(0x1p-23) - Scalar(1);
            });
        }
        alignas(64) Batch batch;
        batch.fill(input);
        process(batch, index);
        uint64_t hash = 14695981039346656037ULL;
        using Bits = std::conditional_t<sizeof(Scalar) == 4, uint32_t, uint64_t>;
        for (size_t i = 0; i < outputs; ++i) {
            for (size_t lane = 0; lane < V::size(); ++lane) {
                hash ^= std::bit_cast<Bits>(Scalar(batch[0][i][lane]));
                hash *= 1099511628211ULL;
            }
        }

        // Bound wall time per window, but accumulate only the calls on freshly filled buffers.
        using Clock = std::chrono::steady_clock;
        std::array<double, 5> samples;
        for (double& sample : samples) {
            auto const deadline = Clock::now() + std::chrono::microseconds(165);
            Clock::duration elapsed{};
            size_t calls = 0;
            Clock::time_point stop;
            do {
                batch.fill(input);
                asm volatile("" : : "g"(&batch) : "memory");
                auto const start = Clock::now();
                process(batch, index);
                asm volatile("" : : "g"(&batch) : "memory");
                stop = Clock::now();
                elapsed += stop - start;
                calls += kBatch;
            } while (stop < deadline);
            sample = std::chrono::duration<double, std::nano>(elapsed).count() / calls;
        }
        std::sort(samples.begin(), samples.end());
        std::printf("%s,%zu,%d,%d,%s,%s,%s,%d,%.4f,%016llx\n",
            std::is_same_v<Scalar, float> ? "float" : "double", size_t(V::size()),
            shape.dimensions, shape.order, shape.degree, shape.rule, name, index,
            samples[samples.size() / 2], static_cast<unsigned long long>(hash));
    }
};

template <typename V, int D, int N, Degree G, Quadrature Q>
void volume(Shape shape) {
    shape.rule = Q == Quadrature::gaussLegendre ? "legendre" : "lobatto";
    constexpr size_t kNodes = kNodeSize<D, N, Q>;
    using Test = Trial<V, kNodes>;
    Test::template run<dgAnalyzeInPlace<V, D, N, Q, G>>(shape, "analyze", kModeSize<D, N, G>);
    Test::template run<dgSynthesizeInPlace<V, D, N, Q, G>>(shape, "synthesize", kNodes);
    if constexpr (N > 1) {
        for (int axis = 0; axis < D; ++axis) {
            Test::template run<dgAnalyzeDerivativeInPlace<V, D, N, Q, G>>(
                shape, "derivative", kDerivativeSize<D, N, G>, axis);
        }
    }
}

template <typename V, int D, int N, Degree G>
void space() {
    Shape const shape{D, N, G == Degree::total ? "total" : "tensor", "both"};
    volume<V, D, N, G, Quadrature::gaussLegendre>(shape);
    volume<V, D, N, G, Quadrature::gaussLobatto>(shape);
    constexpr size_t kModes = kModeSize<D, N, G>;
    constexpr size_t kNet = kSquareSize<D, N>;
    using Modes = Trial<V, kModes>;
    using Net = Trial<V, kNet>;
    for (int face = 0; face < 2 * D; ++face) {
        Modes::template run<dgTraceInPlace<V, D, N, G>>(
            shape, "trace", kModeSize<D - 1, N, G>, face);
        Modes::template run<dgLiftInPlace<V, D, N, G>>(shape, "lift", kModes, face);
    }
    Net::template run<dgLegendre2BernsteinInPlace<V, D, N, G>>(shape, "legendre2Bernstein", kNet);
    Net::template run<dgBernstein2LegendreInPlace<V, D, N, G>>(shape, "bernstein2Legendre", kModes);
    Modes::template run<dgLegendre2TaylorInPlace<V, D, N, G>>(shape, "legendre2Taylor", kModes);
    Modes::template run<dgTaylor2LegendreInPlace<V, D, N, G>>(shape, "taylor2Legendre", kModes);
}

template <typename V, int... I>
void benchmarkPack(std::integer_sequence<int, I...>) {
    ((space<V, 1 + I / 4, 1 + I % 4, Degree::total>(),
         space<V, 1 + I / 4, 1 + I % 4, Degree::tensor>()), ...);
}

}    // namespace

int main() {
    std::puts("type,lanes,dimensions,order,degree,rule,operator,index,ns_per_call,checksum");
    benchmarkPack<stdx::native_simd<float>>(std::make_integer_sequence<int, 16>{});
    benchmarkPack<stdx::native_simd<double>>(std::make_integer_sequence<int, 16>{});
}
