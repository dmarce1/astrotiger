// Outgoing kinetic flux of a gray entropy fit on a slab.
#pragma once

#include <array>
#include <cmath>
#include <cstddef>
#include <experimental/simd>
#include <stdexcept>

#include "gray_simd.hpp"

namespace radiation::gray {

// The full flux is normalized by E. A mapped Gauss rule resolves the
// discontinuity at mu=0, but can miss or oversample a narrow beam lying
// between the original polar nodes. In that case split the fitted rule
// itself so that the two hemispheres reproduce every transported moment.
template <class Rule, std::size_t N>
std::array<double, N> outgoing(double energy, int outward, std::array<double, N> const& a,
    std::array<double, N> const& full) {
    using Slab = std::array<double, N>;
    auto const integrate = [&]<bool mapped>(int side, Slab& flux) {
        namespace stdx = std::experimental;
        constexpr auto& polar = angular::polar<Rule, mapped>;
        constexpr auto count = polar[0].size();
        using V = angular::Pack<count>;
        std::array<V, N> sums{};
        for (std::size_t i = 0; i < count; i += V::size()) {
            V const x(&polar[0][i], stdx::element_aligned);
            V const mu = side * x;
            V const x2 = x * x;
            V even = a[0] + x2 * a[2];
            if constexpr (N == 5) {
                even += x2 * x2 * a[4];
            }
            V odd(a[1]);
            if constexpr (N >= 4) {
                odd += x2 * a[3];
            }
            V const z = even + mu * odd;
            if (!stdx::all_of(z > 0)) {
                return false;
            }
            V const z2 = z * z;
            V moment = V(&polar[1][i], stdx::element_aligned) / (z2 * z2);
            for (auto& value : sums) {
                moment *= mu;
                value += moment;
            }
        }
        for (std::size_t i = 0; i < N; ++i)
            flux[i] = stdx::reduce(sums[i]);
        return true;
    };
    Slab result{}, opposite{};
    bool resolved = integrate.template operator()<true>(outward, result) &&
        integrate.template operator()<true>(-outward, opposite);
    for (std::size_t i = 0; i < N && resolved; ++i) {
        resolved = std::abs(result[i] + opposite[i] - full[i]) <= 1e-11;
    }
    if (!resolved) {
        if (!integrate.template operator()<false>(outward, result)) {
            throw std::domain_error("Invalid gray boundary intensity on the polar grid");
        }
    }
    for (auto& value : result) {
        value *= energy;
    }
    return result;
}

}    // namespace radiation::gray
