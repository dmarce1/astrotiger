// Dyadic transfer of total-degree Legendre modes on cells and faces.
#pragma once

#include <algorithm>
#include <array>
#include <cassert>
#include <utility>

#include "dg/dg_tables.hpp"

namespace amr {
namespace detail {

    template <int D, int N, bool restrictToParent, int firstAxis = 0, typename T>
    constexpr auto transfer(std::array<T, kModeSize<D, N>> modes, int const child) {
        static_assert(D >= 0 && D <= 3 && N >= 1 && N <= 4);
        assert(child >= 0 && child < (1 << D));
        if constexpr (restrictToParent && D > 0) {
            // Apply the child Jacobian before the Legendre mass ratios.
            // Even a constant field can otherwise overflow a higher mode.
            for (auto& value : modes) {
                value *= 1.0f / (1 << D);
            }
        }
        if constexpr (D > 0 && N > 1) {
            // Sweep one axis at a time. Each line starts at a mode of degree zero
            // in this axis. The generated derivative pairs give successive powers.
            constexpr int kLower = kDerivativeSize<D, N>;
            auto const line = [&]<int index>() {
                constexpr int axis = firstAxis + index / kLower;
                constexpr int base = index % kLower;
                constexpr auto const& pairs = DgModeTable<double, D, N>::pairs[axis];
                if constexpr (std::ranges::none_of(pairs, [](auto p) { return p.high == base; })) {
                    constexpr int linear = pairs[base].high;
                    T const sign((child & (1 << axis)) ? 1 : -1);
                    auto& a = modes[base];
                    auto& b = modes[linear];
                    if constexpr (restrictToParent) {
                        // Mass adjoint with diagonal Legendre weights 1/(2k+1).
                        if constexpr (linear < kLower) {
                            constexpr int quadratic = pairs[linear].high;
                            auto& c = modes[quadratic];
                            if constexpr (quadratic < kLower) {
                                auto& d = modes[pairs[quadratic].high];
                                d = 0.125f * d + 0.875f * b + 0.875f * sign * (c - a);
                            }
                            c = 0.25f * c + 1.25f * sign * b;
                        }
                        b = 0.5f * b + 1.5f * sign * a;
                    } else {
                        // Expand P_k((x + sign)/2) in P_j(x), k = 0,...,3.
                        a += 0.5f * sign * b;
                        b *= 0.5f;
                        if constexpr (linear < kLower) {
                            constexpr int quadratic = pairs[linear].high;
                            auto& c = modes[quadratic];
                            b += 0.75f * sign * c;
                            c *= 0.25f;
                            if constexpr (quadratic < kLower) {
                                auto& d = modes[pairs[quadratic].high];
                                d *= 0.125f;
                                a -= sign * d;
                                b += 3 * d;
                                c += 5 * sign * d;
                            }
                        }
                    }
                }
            };
            [&]<int... i>(std::integer_sequence<int, i...>) {
                (line.template operator()<i>(), ...);
            }(std::make_integer_sequence<int, (D - firstAxis) * kLower>{});
        }
        return modes;
    }

}    // namespace detail

// Child bit d selects the upper half of axis d when set.
template <int D, int N, typename T>
constexpr auto prolong(std::array<T, kModeSize<D, N>> const& parent, int const child) {
    return detail::transfer<D, N, false>(parent, child);
}

// A synchronized space-time face spans all of the time interval (axis 0).
template <int N, int D = 2, typename T>
constexpr auto prolongSpatial(std::array<T, kModeSize<D, N>> const& face, int half) {
    return detail::transfer<D, N, false, 1>(face, half << 1);
}

// Sum these contributions over all children for the parent L2 projection.
// The same 2^-D Jacobian weights the subfaces of a D-dimensional mortar.
template <int D, int N, typename T>
constexpr auto restrictChild(std::array<T, kModeSize<D, N>> const& childModes, int const child) {
    return detail::transfer<D, N, true>(childModes, child);
}

}    // namespace amr
