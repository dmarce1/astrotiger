// Conservative transfer of total-degree Legendre modes on cells and faces.
#pragma once

#include <algorithm>
#include <array>
#include <cassert>
#include <type_traits>
#include <utility>

#include "amr_ratio.hpp"
#include "dg/dg_tables.hpp"

namespace amr {
namespace detail {

    template <int D, int N, bool restrictToParent, int firstAxis = 0, int endAxis = D, typename T>
    constexpr auto dyadicTransfer(std::array<T, kModeSize<D, N>> modes, int const child) {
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
            }(std::make_integer_sequence<int, (endAxis - firstAxis) * kLower>{});
        }
        return modes;
    }

    // Map child coordinate x to t + s*x on the parent, s = 1/r. For
    // unnormalized Legendre modes let P[j,k] be the coefficient of P_j(x)
    // in P_k(t + s*x). Restriction applies the mass adjoint of P, including
    // the volume Jacobian once for the entire child (Schaal et al. 2015,
    // sections 4.2–4.3). Triangular lines need no scratch or transfer tables.
    template <int D, int N, bool restrictToParent, int firstAxis = 0, typename T>
    constexpr auto transfer(std::array<T, kModeSize<D, N>> const& input, int child) {
        static_assert(firstAxis >= 0 && firstAxis <= D);
        if (std::is_constant_evaluated() || refinementRatio() == 2) {
            return dyadicTransfer<D, N, restrictToParent, firstAxis>(input, child << firstAxis);
        }
        int const ratio = refinementRatio();
        assert(ratio > 2 && child >= 0 && child < refinementPower(D - firstAxis));
        using S = dg_detail::Scalar<T>;
        auto modes = input;
        if constexpr (restrictToParent && D > firstAxis) {
            S const jacobian = S(1) / S(refinementPower(D - firstAxis));
            for (auto& value : modes) {
                value *= jacobian;
            }
        }
        if constexpr (D > firstAxis && N > 1) {
            S const s = S(1) / S(ratio);
            S const s2 = s * s;
            S const s3 = s2 * s;
            constexpr int kLower = kDerivativeSize<D, N>;
            for (int axis = firstAxis; axis < D; ++axis) {
                int const digit = child % ratio;
                child /= ratio;
                S const t = S(digit - (ratio - 1 - digit)) * s;
                S const q = (3 * t * t + s2 - 1) / 2;
                S const cubic = t * (5 * (t * t + s2) - 3) / 2;
                S const slope = s * (5 * t * t + s2 - 1) / 2;
                auto const& pairs = DgModeTable<double, D, N>::pairs[axis];
                for (int base = 0; base < kLower; ++base) {
                    if (dg_detail::gradedPowers<D, N>[base][axis] != 0) {
                        continue;
                    }
                    int const linear = pairs[base].high;
                    auto& a = modes[base];
                    auto& b = modes[linear];
                    if constexpr (restrictToParent) {
                        // The mass ratio for row k and column j is (2k+1)/(2j+1).
                        if (linear < kLower) {
                            int const quadratic = pairs[linear].high;
                            auto& c = modes[quadratic];
                            if (quadratic < kLower) {
                                auto& d = modes[pairs[quadratic].high];
                                d = s3 * d + (7 * s2 * t) * c + (7 * slope) * b + (7 * cubic) * a;
                            }
                            c = s2 * c + (5 * s * t) * b + (5 * q) * a;
                        }
                        b = s * b + (3 * t) * a;
                    } else {
                        a += t * b;
                        b *= s;
                        if (linear < kLower) {
                            int const quadratic = pairs[linear].high;
                            auto& c = modes[quadratic];
                            a += q * c;
                            b += (3 * s * t) * c;
                            c *= s2;
                            if (quadratic < kLower) {
                                auto& d = modes[pairs[quadratic].high];
                                a += cubic * d;
                                b += (3 * slope) * d;
                                c += (5 * s2 * t) * d;
                                d *= s3;
                            }
                        }
                    }
                }
            }
        }
        return modes;
    }

}    // namespace detail

// Child digit d in base r selects the subinterval along axis d, x fastest.
template <int D, int N, typename T>
constexpr auto prolong(std::array<T, kModeSize<D, N>> const& parent, int const child) {
    return detail::transfer<D, N, false>(parent, child);
}

// A synchronized space-time face spans all of the time interval (axis 0).
template <int N, int D = 2, typename T>
constexpr auto prolongSpatial(std::array<T, kModeSize<D, N>> const& face, int subface) {
    return detail::transfer<D, N, false, 1>(face, subface);
}

// The spatial face already matches. Map only its leading (time) axis
// to one of the two halves of the longer ADER predictor.
template <int N, int D, typename T>
constexpr auto prolongTime(std::array<T, kModeSize<D, N>> const &face, int half) {
    return detail::dyadicTransfer<D, N, false, 0, 1>(face, half);
}

// Sum these contributions over all children for the parent L2 projection.
// The same r^-D Jacobian weights the subfaces of a D-dimensional mortar.
template <int D, int N, typename T>
constexpr auto restrictChild(std::array<T, kModeSize<D, N>> const& childModes, int const child) {
    return detail::transfer<D, N, true>(childModes, child);
}

}    // namespace amr
