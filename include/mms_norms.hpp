#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <numbers>
#include <numeric>
#include <stdexcept>
#include <valarray>
#include <vector>

#include "dg/dg_layout.hpp"
#include "mms_problem.hpp"

namespace mms {

struct Norms {
    Fields l1{}, l2{}, linf{}, referenceL1{}, referenceL2{}, referenceLinf{};
};

template <int order>
struct MeasurementRule {
    static_assert(order >= 1 && order <= 4);
    static constexpr size_t kModes = kModeSize<3, order>;
    std::array<double, 5> nodes, weights;
    std::array<std::array<double, kModes>, 125> basis;
};

template <int order>
auto const& measurementRule() {
    static constexpr auto rule = [] {
        static_assert(order >= 1 && order <= 4);
        constexpr size_t kModes = kModeSize<3, order>;
        // Gauss-Legendre nodes and weights on [-1,1] (NIST DLMF 3.5(v)).
        constexpr std::array kNode{-0.90617984593866399, -0.53846931010568309, 0.0,
            0.53846931010568309, 0.90617984593866399};
        constexpr std::array kWeight{0.23692688505618909, 0.47862867049936647, 128.0 / 225.0,
            0.47862867049936647, 0.23692688505618909};
        auto const legendre = [](double const x) {
            return std::array{1.0, x, (3 * x * x - 1) / 2, x * (5 * x * x - 3) / 2};
        };
        std::array<std::array<double, kModes>, 125> basis;
        for (int q = 0; q < 125; ++q) {
            auto const x = legendre(kNode[q / 25]);
            auto const y = legendre(kNode[q / 5 % 5]);
            auto const z = legendre(kNode[q % 5]);
            size_t mode = 0;
            for (int total = 0; total < order; ++total) {
                for (int a = 0; a <= total; ++a) {
                    for (int b = 0; b <= total - a; ++b) {
                        basis[q][mode++] = x[a] * y[b] * z[total - a - b];
                    }
                }
            }
        }
        return MeasurementRule<order>{kNode, kWeight, basis};
    }();
    return rule;
}

// Reconstruct the DG polynomial on an independent five-point Gauss rule per axis.
// L1 and L2 integrate over the unit cube. Linf is the largest sampled magnitude.
template <int order>
Norms measure(Profile const& profile, double const time, int const width,
    std::array<std::array<std::valarray<double>, kModeSize<3, order>> const*, 9> const& state) {
    constexpr size_t kModes = kModeSize<3, order>;
    auto const& [kNode, kWeight, basis] = measurementRule<order>();
    // The same one-dimensional phases apply to all three axes.
    struct Phase {
        double cosine, sine;
    };
    constexpr double kTau = 2 * std::numbers::pi;
    Phase const t{std::cos(kTau * time), std::sin(kTau * time)};
    double const dx = 1.0 / width;
    double const jacobian = dx * dx * dx / 8;
    std::vector<std::array<Phase, 5>> phase(width);
    for (int i = 0; i < width; ++i) {
        for (int q = 0; q < 5; ++q) {
            double const angle = kTau * dx * (i + (1 + kNode[q]) / 2);
            phase[i][q] = {std::cos(angle), std::sin(angle)};
        }
    }

    Norms norms;
    std::array<long double, 9> extreme{};
    std::array<std::array<double, kModes>, 9> local;
    size_t const cells = size_t(width) * width * width;
    for (size_t cell = 0; cell < cells; ++cell) {
        for (size_t f = 0; f < state.size(); ++f) {
            if (state[f]) {
                for (size_t mode = 0; mode < kModes; ++mode) {
                    local[f][mode] = (*state[f])[mode][cell];
                }
            }
        }
        for (int q = 0; q < 125; ++q) {
            int const i = q / 25, j = q / 5 % 5, k = q % 5;
            auto const& x = phase[cell / width / width][i];
            auto const& y = phase[cell / width % width][j];
            auto const& z = phase[cell % width][k];
            auto const exact = conservedValues(profile.values(
                {t.cosine, x.cosine, y.cosine, z.cosine}, {t.sine, x.sine, y.sine, z.sine}));
            double const weight = jacobian * kWeight[i] * kWeight[j] * kWeight[k];
            for (size_t f = 0; f < state.size(); ++f) {
                if (!state[f]) {
                    continue;
                }
                double const value = std::inner_product(
                    local[f].begin(), local[f].end(), basis[q].begin(), 0.0);
                double const error = std::abs(value - exact[f]);
                double const reference = std::abs(exact[f]);
                norms.l1[f] += weight * error;
                // Preserve the reduction order for ordinary errors. A finite
                // RMS need not have a representable squared norm.
                if (error >= 0x1p-460 && error <= 0x1p510) {
                    norms.l2[f] += weight * error * error;
                } else if (error != 0) {
                    if (!std::isfinite(error))
                        throw std::domain_error("Nonfinite manufactured solution error");
                    extreme[f] += static_cast<long double>(weight) * error * error;
                }
                norms.linf[f] = std::max(norms.linf[f], error);
                norms.referenceL1[f] += weight * reference;
                norms.referenceL2[f] += weight * reference * reference;
                norms.referenceLinf[f] = std::max(norms.referenceLinf[f], reference);
            }
        }
    }
    for (size_t f = 0; f < state.size(); ++f) {
        norms.l2[f] = extreme[f] ? std::sqrt(extreme[f] + norms.l2[f]) : std::sqrt(norms.l2[f]);
        norms.referenceL2[f] = std::sqrt(norms.referenceL2[f]);
    }
    return norms;
}

}    // namespace mms
