// Whole-cell M1 realizability from a stream of matched Bernstein controls.
#pragma once

#include <algorithm>
#include <cmath>
#include <experimental/simd>
#include <limits>
#include <type_traits>

#include "dg/dg_declarations.hpp"
#include "radiation_state.hpp"

template <typename T>
struct DgM1Limit {
    T theta;
    bool interior;
};

namespace dg_detail {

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
    visitValues<T, dimensions, order, degree, Basis<order>::bernstein, dimensions + 1>(
        read, [&](auto const& slice) {
            RadiationState<T, dimensions> control;
            for (int f = 0; f <= dimensions; ++f) {
                control[f] = slice[f][0];
            }
            emit(control);
        });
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
