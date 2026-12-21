#pragma once

#include <algorithm>
#include <array>
#include <cstddef>

#include "nodal_hydro.hpp"

namespace nodal {

// Fraction of a weight-defined subcell in the low state, with exact area
// fractions even where the diagonal discontinuity cuts a rectangle.
template <int D, int N>
double lowFraction(size_t index, int cells) {
    using DG = typename nodal::Hydro<D, N>::DG;
    double origin = 0;
    std::array<double, D> widths;
    for (int axis = D - 1; axis >= 0; --axis) {
        size_t const k = index % (size_t(cells) * N);
        index /= size_t(cells) * N;
        double offset = k / N;
        for (size_t i = 0; i < k % N; ++i) {
            offset += 0.5 * DG::weights[i];
        }
        origin += offset / cells;
        widths[axis] = 0.5 * DG::weights[k % N] / cells;
    }
    auto const below = [&](double cut) {
        double const z = cut - origin;
        if constexpr (D == 1) {
            return std::clamp(z / widths[0], 0.0, 1.0);
        } else {
            double const a = widths[0], b = widths[1];
            if (z <= 0) {
                return 0.0;
            }
            if (z >= a + b) {
                return 1.0;
            }
            return (z * z - sqr(std::max(0.0, z - a)) - sqr(std::max(0.0, z - b))) / (2 * a * b);
        }
    };
    double fraction = 0;
    for (int i = 0; i < D; ++i) {
        fraction += below(i + 0.75) - below(i + 0.25);
    }
    return std::clamp(fraction, 0.0, 1.0);
}

}    // namespace nodal
