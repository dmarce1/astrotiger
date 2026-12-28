// Test-only pressure feasibility at fixed momentum, density and CT nodes.
// The mean and limiter thresholds are unchanged. See
// benchmark/amr_mhd_pressure.md for the primal and moment bounds.
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <stdexcept>
#include <utility>

#include "amr_mhd_retry.hpp"

namespace sheet_pressure {

using namespace volume_retry;
using Pressures = std::array<double, 64>;
static_assert(std::tuple_size_v<Modes> == 10);

// Tensor Lobatto node q, total-degree Legendre mode m. The nonconstant
// modes have zero mean and inverse squared norms at most 9.
inline double basis(int q, int m) {
    using Mat = dg_detail::QuadratureMatrices<4, 4, lobatto>;
    auto const &b = dg_detail::coefficients<double, Mat::synthesis>;
    auto const i = dg_detail::gradedPowers<3, 3>[m];
    return b[q / 16][i[0]] * b[q / 4 % 4][i[1]] * b[q % 4][i[2]];
}

struct Optimum {
    Modes delta{};
    double lower = 0, upper = 0, residual = 0;
    int pivots = 0;
};

// Variables are t and nine freely signed pressure coefficients represented
// by positive and negative parts. Initial slack equals the saved pressure
// ratio. Rows store basic = rhs - A * nonbasic, including -t as row 64.
// A pivot swaps one column label with one row label. Never store a 64x64
// identity. A numerical failure aborts the diagnostic, not a physics veto.
inline Optimum optimize(Pressures const &p, double coefficientBound) {
    constexpr int n = 19, nodes = 64;
    constexpr double eps = 1.e-11;
    std::array<std::array<double, n + 1>, nodes + 1> a{};
    std::array<int, nodes> row{};
    std::array<int, n> col{};
    for (int j = 0; j < n; ++j)
        col[j] = j;
    a[nodes][0] = 1;
    for (int q = 0; q < nodes; ++q) {
        if (!(p[q] > 0 && std::isfinite(p[q])))
            throw std::runtime_error("invalid pressure LP starting point");
        row[q] = n + q;
        a[q][n] = p[q];
        a[q][0] = 1;
        for (int m = 1; m <= 9; ++m) {
            a[q][m] = -basis(q, m);
            a[q][m + 9] = -a[q][m];
        }
    }
    Optimum result;
    for (;;) {
        int in = -1, out = -1;
        // Bland ordering handles ties on the symmetric sheet.
        for (int j = 0; j < n; ++j)
            if (a[nodes][j] > eps && (in < 0 || col[j] < col[in]))
                in = j;
        if (in < 0)
            break;
        double best = std::numeric_limits<double>::infinity();
        for (int q = 0; q < nodes; ++q) {
            if (!(a[q][n] >= -eps))
                throw std::runtime_error("lost pressure LP feasibility");
            if (a[q][in] <= eps)
                continue;
            double const ratio = std::max(0., a[q][n]) / a[q][in];
            if (ratio < best - eps || (std::abs(ratio - best) <= eps &&
                    (out < 0 || row[q] < row[out]))) {
                best = ratio;
                out = q;
            }
        }
        if (out < 0 || ++result.pivots > 512)
            throw std::runtime_error("pressure LP pivot bound");
        double const pivot = a[out][in];
        a[out][in] = 1;
        for (double &x : a[out])
            x /= pivot;
        for (int q = 0; q <= nodes; ++q) {
            if (q == out)
                continue;
            double const scale = a[q][in];
            a[q][in] = 0;
            for (int j = 0; j <= n; ++j)
                a[q][j] -= scale * a[out][j];
        }
        std::swap(row[out], col[in]);
    }

    // Recover a candidate and an independent nonnegative quadrature
    // witness from the reduced costs of nonbasic slacks.
    for (int q = 0; q < nodes; ++q) {
        int const id = row[q];
        if (id > 0 && id < n)
            result.delta[id > 9 ? id - 9 : id] += (id > 9 ? -1. : 1.) * a[q][n];
    }
    Modes moment{};
    double value = 0;
    for (int j = 0; j < n; ++j) {
        if (col[j] < n)
            continue;
        int const q = col[j] - n;
        double const w = std::max(0., -a[nodes][j]);
        value += w * p[q];
        for (int m = 0; m < 10; ++m)
            moment[m] += w * basis(q, m);
    }
    if (!(std::abs(moment[0] - 1.) < 1.e-9 && coefficientBound > 0))
        throw std::runtime_error("invalid pressure LP weights");
    for (int m = 1; m < 10; ++m)
        result.residual += std::abs(moment[m]) / moment[0];
    result.upper = value / moment[0] + coefficientBound * result.residual;
    result.lower = std::numeric_limits<double>::infinity();
    for (int q = 0; q < nodes; ++q) {
        double x = p[q];
        for (int m = 1; m < 10; ++m)
            x += basis(q, m) * result.delta[m];
        if (!std::isfinite(x))
            throw std::runtime_error("nonfinite pressure LP candidate");
        result.lower = std::min(result.lower, x);
    }
    if (!(std::abs(result.lower + a[nodes][n]) < 1.e-9 &&
            std::abs(result.upper - result.lower) < 1.e-7))
        throw std::runtime_error("pressure LP gap");
    return result;
}

inline Optimum fit(Fluid &u, Nodes const &nodes, State const &mean) {
    double const pbar = mean.getPressure();
    double const slope = State::adiabaticIndex() - 1;
    Pressures p{};
    for (int q = 0; q < 64; ++q) {
        State v{};
        for (int f = 0; f < 8; ++f)
            v[f] = nodes[f][q];
        p[q] = v.getPressure() / pbar;
    }
    // For any admissible fit the sampled energy is positive. Lobatto
    // quadrature integrates each quadratic times each basis mode exactly.
    // Both old and new |E_m| <= 9 Ebar, so bound the dual residual even
    // for a different candidate with unknown coefficients.
    auto const result = optimize(p, 18 * mean[4] * slope / pbar);
    for (int m = 1; m < 10; ++m)
        u[4][m] += result.delta[m] * pbar / slope;
    return result;
}

}    // namespace sheet_pressure
