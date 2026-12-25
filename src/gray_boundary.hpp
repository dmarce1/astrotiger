// Outgoing kinetic flux of a gray entropy fit on a slab.
#pragma once

#include <array>
#include <cmath>
#include <cstddef>
#include <stdexcept>

namespace radiation::gray {

// The full flux is normalized by E. A mapped Gauss rule resolves the
// discontinuity at mu=0, but can miss or oversample a narrow beam lying
// between the original polar nodes. In that case split the fitted rule
// itself so that the two hemispheres reproduce every transported moment.
template <class Rule, std::size_t N>
std::array<double, N> outgoing(double energy, int outward, std::array<double, N> const& a,
    std::array<double, N> const& full) {
    constexpr auto n = Rule::nodes.size();
    using Slab = std::array<double, N>;
    auto const integrate = [&](int side, bool mapped, Slab& flux) {
        for (std::size_t i = mapped ? 0 : n / 2; i < n; ++i) {
            double const x = mapped ? 0.5 * (1 + Rule::nodes[i]) : Rule::nodes[i];
            double const mu = side * x;
            double const even = a[0] + x * x * a[2];
            double odd = a[1];
            if constexpr (N == 4) {
                odd += x * x * a[3];
            }
            double const z = even + mu * odd;
            if (!(z > 0)) {
                return false;
            }
            double const z2 = z * z;
            double moment = (mapped ? 0.25 : 0.5) * Rule::weights[i] / (z2 * z2);
            for (auto& value : flux) {
                moment *= mu;
                value += moment;
            }
        }
        return true;
    };
    Slab result{}, opposite{};
    bool resolved = integrate(outward, true, result) && integrate(-outward, true, opposite);
    for (std::size_t i = 0; i < N && resolved; ++i) {
        resolved = std::abs(result[i] + opposite[i] - full[i]) <= 1e-11;
    }
    if (!resolved) {
        result = {};
        if (!integrate(outward, false, result)) {
            throw std::domain_error("Invalid gray boundary intensity on the polar grid");
        }
    }
    for (auto& value : result) {
        value *= energy;
    }
    return result;
}

}    // namespace radiation::gray
