// Third-degree expansion of SSPRK(10,4) stage inputs at an AMR interface.
// See Hoang et al., arXiv:1905.09705, Sec. 3 and Appendix B.
#pragma once

#include <algorithm>
#include <array>
#include <cstddef>

#include "nodal_ader.hpp"
#include "nodal_amr.hpp"
#include "runge_kutta.hpp"

namespace nodal::adaptive::rk {

using Method = Rk10Stage4<double>;
using Weights = std::array<double, 4>;

// A physical-time interpolant alone is insufficient. Two stages with the
// same abscissa can have different coefficients for the elementary
// differentials f, f'f, f'(f'f) and f''(f,f).
inline constexpr auto stages = [] {
    std::array<Weights, Method::stageCount()> table{};
    for (int i = 0; i < Method::stageCount(); ++i) {
        table[i][0] = Method::c(i);
        for (int j = 0; j < i; ++j) {
            double const a = Method::a(i, j), c = Method::c(j);
            table[i][1] += a * c;
            table[i][2] += a * table[j][1];
            table[i][3] += 0.5 * a * c * c;
        }
    }
    return table;
}();

// First translate along the exact flow by sub/ratio parent intervals,
// then expand the child stage of size 1/ratio about that translated state.
inline Weights weights(int stage, int sub, int ratio) {
    auto const [c, g, h, j] = stages[stage - 1];
    double const r = 1. / ratio, x = sub * r;
    double const cubic = x * (x * (x / 6 + 0.5 * r * c) + r * r * g);
    return {x + r * c, x * (0.5 * x + r * c) + r * r * g,
        cubic + r * r * r * h, cubic + r * r * r * j};
}

using History = std::array<Face, 5>;

// f is the element-local DG volume derivative scaled by the *parent*
// time interval. No stage evaluations on another level are needed.
// Form both cubic terms separately, including the nonlinear flux term.
inline void predict(Cell const &u, double dtOverH, History &q, auto extract, Statistics &trial) {
    q[0] = extract(u);
    auto const fallback = [&] {
        for (int i = 1; i <= 4; ++i) q[i] = {};
        ++trial.predictorFallbacks;
    };
    if (!std::all_of(q[0].begin(), q[0].end(), admissible)) {
        q[0].fill(mean(u));
        return fallback();
    }
    auto const rhs = [&](Cell &v) {
        detail::AderPredictor<2, order>::divergence<double>(v, v);
        for (auto &node : v) node *= -2 * dtOverH;
    };
    Cell f = u;
    rhs(f);
    q[1] = extract(f);
    constexpr double a = 0.25;
    Cell v;
    auto const evaluate = [&](Cell const &slope, double scale) {
        for (std::size_t k = 0; k < v.size(); ++k) {
            v[k] = u[k] + scale * slope[k];
            if (!admissible(v[k])) return false;
        }
        rhs(v);
        return true;
    };
    if (!evaluate(f, 2 * a)) return fallback();
    auto const far = extract(v);
    if (!evaluate(f, a)) return fallback();
    auto const near = extract(v);
    // v holds f(u+a f). This probe differs from the near one by
    // a^2 f'(f'f) to third order, with identical f''(f,f) terms.
    if (!evaluate(v, a)) return fallback();
    auto const nested = extract(v);
    for (int k = 0; k < order; ++k) {
        Gas const delta = near[k] - q[1][k];
        q[4][k] = ((far[k] - near[k]) - delta) / (a * a);
        q[2][k] = delta / a - (0.5 * a) * q[4][k];
        q[3][k] = (nested[k] - near[k]) / (a * a);
    }
}

inline Face evaluate(History const &q, Weights const &w, Statistics &trial) {
    Face result = q[0];
    for (int k = 0; k < order; ++k) {
        for (int i = 0; i < 4; ++i) result[k] += w[i] * q[i + 1][k];
        if (!admissible(result[k])) {
            result[k] = q[0][k];
            ++trial.predictorFallbacks;
        }
    }
    return result;
}

}    // namespace nodal::adaptive::rk
