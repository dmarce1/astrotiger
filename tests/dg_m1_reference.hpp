#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <experimental/simd>
#include <limits>

#include "dg/dg_declarations.hpp"
#include "dg/dg_m1.hpp"
#include "radiation_state.hpp"

// First pass of the full-net M1 limiter at c6c33fc. The caller checks the mean.
template <typename T, int dimensions, int order, Degree degree = Degree::total>
DgM1Limit<T> dgM1Reference(auto const &read) {
    if constexpr (order == 1) {
        return {T(1), true};
    } else {
        using Scalar = typename ElementType<T>::type;
        using State = RadiationState<T, dimensions>;
        using std::min;
        constexpr int count = kSquareSize<dimensions, order>;
        std::array<std::array<T, count>, dimensions + 1> net;
        State mean;
        for (int f = 0; f <= dimensions; ++f) {
            std::array<T, kModeSize<dimensions, order, degree>> modes;
            for (int m = 0; m < int(modes.size()); ++m) {
                modes[m] = read(f, m);
            }
            mean[f] = modes[0];
            DgModalKernels<T, dimensions, order, degree>::legendre2Bernstein(modes, net[f]);
        }
        T const margin = std::sqrt(std::numeric_limits<Scalar>::epsilon()) * mean.getEnergy();
        DgM1Limit<T> result{T(1), true};
        for (int j = 0; j < count; ++j) {
            State control;
            for (int f = 0; f <= dimensions; ++f) {
                control[f] = net[f][j];
            }
            if (!std::experimental::all_of(control.realizable(margin))) {
                result.interior = false;
                result.theta = min(result.theta, findPositivityPreservingTheta(mean, control));
            }
        }
        return result;
    }
}
