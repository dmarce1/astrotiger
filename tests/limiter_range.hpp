#pragma once

#include <array>
#include <limits>

#include <gtest/gtest.h>

#include "hyper_subgrid.hpp"
#include "runge_kutta.hpp"

namespace limiter_range {

using Grid = HyperSubgrid<double, 2, 8, 3, Rk3Stage3<double>, EulerStateHLLC>;

inline void check(auto const &apply) {
    // The second state is exactly at the first overflowing v*v, with
    // representable half-square, pressure, sound speed and energy flux.
    for (auto const [momentum, rho, energy] : {std::array{1.5, 1.e-154, 2.e154},
             std::array{-.25, 0x1p-514, 0x1p510}}) {
        Grid grid;
        auto &u = grid.prepareStage(0);
        u[0][0] = momentum;
        u[2][0] = rho;
        u[3][0] = energy;
        u[4][0] = 1.;
        ASSERT_TRUE(apply(grid, u));
        for (int i = 0; i < 64; ++i) {
            ASSERT_EQ(u[0][0][i], momentum);
            ASSERT_EQ(u[1][0][i], 0.);
            ASSERT_EQ(u[2][0][i], rho);
            ASSERT_EQ(u[3][0][i], energy);
            ASSERT_EQ(u[4][0][i], 1.);
            for (auto const &field : u)
                for (int m = 1; m < int(field.size()); ++m)
                    ASSERT_EQ(field[m][i], 0.);
        }
    }

    // v*v rounds to 5 subnormal units. Halving it rounds to 2.
    // Halving first would give 3. Neighbor slopes support the thermal
    // jump only, so removing the density mode exposes the difference.
    Grid grid;
    auto &u = grid.prepareStage(0);
    constexpr double v = 0x1.2p-536;
    u[0][0] = v;
    for (int f = 2; f < 5; ++f) u[f][0] = 1.;
    constexpr int i = 27;
    constexpr int linear = dg_detail::gradedIndex(std::array{1, 0});
    constexpr int quadratic = dg_detail::gradedIndex(std::array{2, 0});
    u[3][linear][i - 8] = .5;
    u[3][linear][i + 8] = -.5;
    u[2][quadratic][i] = .5;
    u[0][quadratic][i] = .5 * v;
    ASSERT_TRUE(apply(grid, u));
    EXPECT_EQ(u[2][quadratic][i], 0.);
    EXPECT_EQ(u[0][quadratic][i], 0.);
    EXPECT_EQ(u[3][quadratic][i], -std::numeric_limits<double>::denorm_min());
}

}    // namespace limiter_range
