#pragma once

#include <array>
#include <cstddef>
#include <stdexcept>
#include <vector>

namespace dust::thermal_detail {

using Real = long double;
using Array = std::vector<Real>;

inline Real dot(Array const &x, Array const &y) {
    Real sum = 0;
    for (std::size_t i = 0; i < x.size(); ++i) sum += x[i] * y[i];
    return sum;
}

// BiCGSTAB on the diagonally scaled Jacobian. For one dust cell or one
// radiation cell this is identity minus a low-rank matrix. Crossing cell
// boundaries on nonnested grids does not require a dense global matrix.
void linearSolve(Array const &rhs, Array &x, std::array<Array, 4> &work, auto const &apply) {
    auto const n = rhs.size();
    auto &[r, p, v, t] = work;
    r = rhs;
    p.assign(n, 0);
    v.assign(n, 0);
    t.resize(n);
    x.assign(n, 0);
    Real rho = 1, alpha = 1, omega = 1;
    Real const tol = 1.e-28L * dot(rhs, rhs);
    if (!tol) return;
    for (int iter = 0; iter < 256; ++iter) {
        Real const next = dot(rhs, r);
        if (!next || !omega) break;
        Real const beta = next / rho * alpha / omega;
        for (std::size_t i = 0; i < n; ++i)
            p[i] = r[i] + beta * (p[i] - omega * v[i]);
        rho = next;
        apply(p, v);
        Real const scale = dot(rhs, v);
        if (!scale) break;
        alpha = rho / scale;
        for (std::size_t i = 0; i < n; ++i) {
            r[i] -= alpha * v[i];
            x[i] += alpha * p[i];
        }
        if (dot(r, r) <= tol) return;
        apply(r, t);
        Real const norm = dot(t, t);
        if (!norm) break;
        omega = dot(t, r) / norm;
        for (std::size_t i = 0; i < n; ++i) {
            // r still holds the intermediate residual s here.
            x[i] += omega * r[i];
            r[i] -= omega * t[i];
        }
        if (dot(r, r) <= tol) return;
    }
    throw std::runtime_error("Dust thermal linear solve stalled");
}

}    // namespace dust::thermal_detail
