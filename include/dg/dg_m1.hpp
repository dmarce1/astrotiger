// Whole-cell M1 realizability from a stream of matched Bernstein controls.
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <experimental/simd>
#include <limits>
#include <type_traits>
#include <utility>

#include "dg/dg_layout.hpp"
#include "dg/dg_m1_kernels.hpp"
#include "radiation_state.hpp"

template <typename T>
struct DgM1Limit {
    T theta;
    bool interior;
};

namespace dg_detail {

// The tensor transform sweeps the last axis first. Select one output
// at compile time, then transform the remaining axes in the same slice.
template <int dimensions, int order, int... k>
void m1Tensor(auto const &read, auto const &emit, std::integer_sequence<int, k...>) {
    using Line = M1Bernstein<order>;
    if constexpr (dimensions == 1) {
        Line::finish(emit, read(k)...);
    } else {
        constexpr int count = kSquareSize<dimensions - 1, order>;
        using Moment = std::remove_cvref_t<decltype(read(0))>;
        std::array<Moment, count> slice;
        auto const fill = [&]<int i>() {
            for (int j = 0; j < count; ++j) {
                auto const row = Line::expand(read(j * order + k)...);
                for (int f = 0; f <= dimensions; ++f) {
                    slice[j][f] = row[i][f];
                }
            }
        };
        auto const process = [&]() {
            for (int stride = 1; stride < count / order; stride *= order) {
                for (int base = 0; base < count; base += stride * order) {
                    for (int j = base; j < base + stride; ++j) {
                        auto const row = Line::expand(slice[j + k * stride]...);
                        for (int f = 0; f <= dimensions; ++f) {
                            ((slice[j + k * stride][f] = row[k][f]), ...);
                        }
                    }
                }
            }
            for (int j = 0; j < count / order; ++j) {
                Line::finish(emit, slice[j + k * (count / order)]...);
            }
        };
        ((fill.template operator()<k>(), process()), ...);
    }
}

template <typename T, int dimensions>
RadiationState<T, dimensions> m1Mode(auto const &read, int m) {
    RadiationState<T, dimensions> value;
    for (int f = 0; f <= dimensions; ++f) {
        value[f] = read(f, m);
    }
    return value;
}

template <typename T, int dimensions, int order, Degree degree>
void m1Controls(auto const &read, auto const &emit) {
    auto const mode = [&](int m) { return m1Mode<T, dimensions>(read, m); };
    if constexpr (degree == Degree::total) {
        M1Bernstein<order>::total(std::integral_constant<int, dimensions>{}, mode, emit);
    } else {
        m1Tensor<dimensions, order>(mode, emit, std::make_integer_sequence<int, order>{});
    }
}

// Keep the rare cone solve out of the unrolled SIMD transform. Scalar
// kernels benefit from the compiler's normal inlining decisions.
template <typename T, int dimensions, int order, Degree degree>
#if defined(__AVX512F__) && defined(__GNUC__) && !defined(__clang__)
// Keep native packs intact when GCC lowers std::experimental::simd FMAs.
[[gnu::target("prefer-vector-width=512")]]
#endif
[[gnu::flatten]] void m1PackedControls(auto const &read, T const &margin, auto const &tighten) {
    m1Controls<T, dimensions, order, degree>(read, [&](auto const &control) {
        if (!std::experimental::all_of(control.realizable(margin))) {
            tighten(control);
        }
    });
}

}    // namespace dg_detail

// The caller validates the mean. The margin only selects cells for the
// additional Lobatto check. Exact free streaming remains admissible.
template <typename T, int dimensions, int order, Degree degree = Degree::total>
DgM1Limit<T> dgM1MinimumTheta(auto const &read) {
    DgM1Limit<T> result{T(1), true};
    if constexpr (order > 1) {
        using Scalar = typename ElementType<T>::type;
        auto const mean = dg_detail::m1Mode<T, dimensions>(read, 0);
        T const margin = std::sqrt(std::numeric_limits<Scalar>::epsilon()) * mean.getEnergy();
        auto const tighten = [&](auto const &control) {
            using std::min;
            result.interior = false;
            result.theta = min(result.theta, findPositivityPreservingTheta(mean, control));
        };
        if constexpr (std::experimental::is_simd_v<T>) {
            dg_detail::m1PackedControls<T, dimensions, order, degree>(read, margin,
                [&] [[gnu::noinline]] (auto const &control) { tighten(control); });
        } else {
            dg_detail::m1Controls<T, dimensions, order, degree>(read, [&](auto const &control) {
                if (!control.realizable(margin)) {
                    tighten(control);
                }
            });
        }
    }
    return result;
}
