// Explicit Runge–Kutta coefficients and order selection.
#pragma once

#include <array>

#include "matrix.hpp"
#include "rational.hpp"

template <typename T, int stages, T cflCondition,
    std::array<std::array<T, stages>, stages> coefficients, std::array<T, stages> weights,
    std::array<T, stages> nodes>
struct ButcherTable {
    static constexpr T a(int i, int j) {
        return coefficients[i][j];
    }

    static constexpr T b(int k) {
        return weights[k];
    }

    static constexpr T c(int k) {
        return nodes[k];
    }

    static constexpr int stageCount() {
        return stages;
    }

    static constexpr T cfl() {
        return cflCondition;
    }
};

template <typename T>
using Rk1Stage1 =
    ButcherTable<T, 1, T(1), std::array<std::array<T, 1>, 1>{{std::array<T, 1>{{T(0)}}}},
        std::array<T, 1>{{T(1)}}, std::array<T, 1>{{T(0)}}>;

template <typename T>
using Rk2Stage2 = ButcherTable<T, 2, T(1),
    std::array<std::array<T, 2>, 2>{
        {std::array<T, 2>{{T(0), T(0)}}, std::array<T, 2>{{T(1), T(0)}}}},
    std::array<T, 2>{{T(0.5), T(0.5)}}, std::array<T, 2>{{T(0), T(1)}}>;

template <typename T>
inline constexpr auto rk3Weights = [] {
    constexpr Rational b(1, 6);
    constexpr Rational c = 1 - 2 * b;
    return std::array<T, 3>{T(double(b)), T(double(b)), T(double(c))};
}();

template <typename T>
using Rk3Stage3 = ButcherTable<T, 3, T(1),
    std::array<std::array<T, 3>, 3>{{std::array<T, 3>{{T(0), T(0), T(0)}},
        std::array<T, 3>{{T(1), T(0), T(0)}}, std::array<T, 3>{{T(0.25), T(0.25), T(0)}}}},
    rk3Weights<T>, std::array<T, 3>{{T(0), T(1), T(0.5)}}>;

template <typename T>
using Rk10Stage4 = ButcherTable<T, 10, T(6.0),
    std::array<std::array<T, 10>, 10>{
        {std::array<T, 10>{{T(0), T(0), T(0), T(0), T(0), T(0), T(0), T(0), T(0), T(0)}},
            std::array<T, 10>{{T(1) / T(6), T(0), T(0), T(0), T(0), T(0), T(0), T(0), T(0), T(0)}},
            std::array<T, 10>{
                {T(1) / T(6), T(1) / T(6), T(0), T(0), T(0), T(0), T(0), T(0), T(0), T(0)}},
            std::array<T, 10>{
                {T(1) / T(6), T(1) / T(6), T(1) / T(6), T(0), T(0), T(0), T(0), T(0), T(0), T(0)}},
            std::array<T, 10>{{T(1) / T(6), T(1) / T(6), T(1) / T(6), T(1) / T(6), T(0), T(0), T(0),
                T(0), T(0), T(0)}},
            std::array<T, 10>{{T(1) / T(15), T(1) / T(15), T(1) / T(15), T(1) / T(15), T(1) / T(15),
                T(0), T(0), T(0), T(0), T(0)}},
            std::array<T, 10>{{T(1) / T(15), T(1) / T(15), T(1) / T(15), T(1) / T(15), T(1) / T(15),
                T(1) / T(6), T(0), T(0), T(0), T(0)}},
            std::array<T, 10>{{T(1) / T(15), T(1) / T(15), T(1) / T(15), T(1) / T(15), T(1) / T(15),
                T(1) / T(6), T(1) / T(6), T(0), T(0), T(0)}},
            std::array<T, 10>{{T(1) / T(15), T(1) / T(15), T(1) / T(15), T(1) / T(15), T(1) / T(15),
                T(1) / T(6), T(1) / T(6), T(1) / T(6), T(0), T(0)}},
            std::array<T, 10>{{T(1) / T(15), T(1) / T(15), T(1) / T(15), T(1) / T(15), T(1) / T(15),
                T(1) / T(6), T(1) / T(6), T(1) / T(6), T(1) / T(6), T(0)}}}},
    std::array<T, 10>{
        {T(0.1), T(0.1), T(0.1), T(0.1), T(0.1), T(0.1), T(0.1), T(0.1), T(0.1), T(0.1)}},
    std::array<T, 10>{{T(0), T(1) / T(6), T(1) / T(3), T(1) / T(2), T(2) / T(3), T(1) / T(3),
        T(1) / T(2), T(2) / T(3), T(5) / T(6), T(1)}}>;

template <typename T, int extent>
struct RungeKutta;

template <typename T>
struct RungeKutta<T, 1> {
    using type = Rk1Stage1<T>;
};

template <typename T>
struct RungeKutta<T, 2> {
    using type = Rk2Stage2<T>;
};

template <typename T>
struct RungeKutta<T, 3> {
    using type = Rk3Stage3<T>;
};

template <typename T>
struct RungeKutta<T, 4> {
    using type = Rk10Stage4<T>;
};
