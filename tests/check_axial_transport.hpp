#pragma once

#include <cmath>
#include <numbers>

#include <gtest/gtest.h>

#include "hyper_subgrid.hpp"
#include "imex_runge_kutta.hpp"
#include "scattering.hpp"

namespace radiation_test {

// The pure x component of a Cartesian block of degree d is at d².
// Compare every modal coefficient, including optically thick face corrections.
template <template <typename, int> class Full, template <typename, int> class Axial, int order>
void checkAxialTransport() {
    using Compact = Axial<double, 1>;
    constexpr int rank = Compact::kMomentOrder;
    static_assert(Compact::fieldCount() == rank + 1);
    using Closure = typename Compact::Closure;
    static_assert(Closure{}.size() == 1);
    EXPECT_EQ(Compact::getFieldNames().size(), rank + 1);
    constexpr int n = 16;
    HyperSubgrid<double, 1, n, order, ImexTransport<order>, Full> full;
    HyperSubgrid<double, 1, n, order, ImexTransport<order>, Axial> compact;
    auto const initial = [](auto const& x) {
        double const a = std::cos(2 * std::numbers::pi * x[0]);
        double const e = 1 + .25 * a;
        Full<double, 1> u({e, .07, 0, 0, e / 3, 0, 0, e / 3});
        if constexpr (rank >= 3) {
            u[9] = .02;
            u[12] = .025;
        }
        if constexpr (rank == 4) {
            double const delta = .01 * a;
            u[16] = e / 5 + delta;
            u[19] = e / 15 - delta / 2;
            u[23] = e / 5 + 3 * delta / 8;
        }
        return u;
    };
    full.initialize(initial);
    compact.initialize([&](auto const& x) {
        auto const u = initial(x);
        Compact v;
        for (int d = 0; d <= rank; ++d) {
            v[d] = u[d * d];
        }
        return v;
    });
    problems::Scattering<order, 1, rank> general;
    problems::Scattering<order, 1, rank, true> axial;
    for (double chi : {0., 5., 64.}) {
        general.advance(full, .002, chi, chi / n);
        axial.advance(compact, .002, chi, chi / n);
        for (int d = 0; d <= rank; ++d) {
            for (int m = 0; m < order; ++m) {
                for (int i = 0; i < n; ++i) {
                    EXPECT_NEAR(compact.state()[d][m][i], full.state()[d * d][m][i], 1.e-12)
                        << order << ' ' << chi << ' ' << d << ' ' << m << ' ' << i;
                }
            }
        }
    }
}

template <template <typename, int> class Full, template <typename, int> class Axial>
void checkAxialOrders() {
    checkAxialTransport<Full, Axial, 1>();
    checkAxialTransport<Full, Axial, 2>();
    checkAxialTransport<Full, Axial, 3>();
    checkAxialTransport<Full, Axial, 4>();
}

}    // namespace radiation_test
