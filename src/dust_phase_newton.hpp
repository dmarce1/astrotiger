// Matrix-free damped Newton iteration. Restarted GMRES keeps storage
// proportional to the number of material unknowns, even on coprime grids.
// See Knoll & Keyes (2004), doi:10.1016/j.jcp.2003.08.010.
#pragma once

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <vector>

namespace dust::phase_detail {

using Real = long double;
using Array = std::vector<Real>;

inline Real dot(Array const &x, Array const &y) {
    Real s = 0;
    for (std::size_t i = 0; i < x.size(); ++i) s += x[i] * y[i];
    return s;
}

inline Real norm(Array const &x) {
    Real m = 0;
    for (auto v : x) {
        if (!std::isfinite(v)) return std::numeric_limits<Real>::infinity();
        m = std::max(m, std::abs(v));
    }
    return m;
}

class Newton {
    static constexpr int restart = 16;
    std::vector<Array> basis_;
    Array f_, trial_, g_, delta_, probe_, image_;

    // Apply J to a unit vector. Only trial iterates are projected. A probe
    // may cross a constraint, so the explicit left hand side retains its
    // derivative there, including on an exhausted mantle.
    void product(Array const &x, Array const &v, Array &out, auto const &evaluate) {
        Real const h = 2.e-7L / norm(v);
        for (std::size_t i = 0; i < x.size(); ++i) probe_[i] = x[i] + h * v[i];
        evaluate(probe_, out);
        for (std::size_t i = 0; i < x.size(); ++i) probe_[i] = x[i] - h * v[i];
        evaluate(probe_, image_);
        for (std::size_t i = 0; i < x.size(); ++i) out[i] = (out[i] - image_[i]) / (2 * h);
    }

    bool correction(Array const &x, auto const &evaluate) {
        auto &v = basis_;
        auto &dx = delta_;
        std::fill(dx.begin(), dx.end(), 0);
        Real const initial = std::sqrt(dot(f_, f_));
        auto const n = x.size();
        for (int cycle = 0; cycle < 4; ++cycle) {
            Real h[restart + 1][restart]{}, c[restart], s[restart], b[restart + 1]{};
            if (cycle) {
                if (!norm(dx)) return false;
                product(x, dx, v[0], evaluate);
            }
            for (std::size_t i = 0; i < n; ++i) v[0][i] = -f_[i] - (cycle ? v[0][i] : 0);
            b[0] = std::sqrt(dot(v[0], v[0]));
            if (b[0] <= 1.e-6L * initial) return true;
            for (auto &a : v[0]) a /= b[0];
            int k = 0;
            for (; k < restart; ++k) {
                if (v[k + 1].empty()) v[k + 1].resize(n);
                auto &w = v[k + 1];
                product(x, v[k], w, evaluate);
                for (int j = 0; j <= k; ++j) {
                    h[j][k] = dot(w, v[j]);
                    for (std::size_t i = 0; i < n; ++i) w[i] -= h[j][k] * v[j][i];
                }
                h[k + 1][k] = std::sqrt(dot(w, w));
                for (int j = 0; j < k; ++j) {
                    Real const t = h[j][k];
                    h[j][k] = c[j] * t + s[j] * h[j + 1][k];
                    h[j + 1][k] = c[j] * h[j + 1][k] - s[j] * t;
                }
                Real const r = std::hypot(h[k][k], h[k + 1][k]);
                if (!(r > 0 && std::isfinite(r))) return false;
                c[k] = h[k][k] / r;
                s[k] = h[k + 1][k] / r;
                h[k][k] = r;
                b[k + 1] = -s[k] * b[k];
                b[k] *= c[k];
                if (std::abs(b[k + 1]) <= 1.e-6L * initial) {
                    ++k;
                    break;
                }
                for (auto &a : w) a /= h[k + 1][k];
            }
            bool const done = std::abs(b[k]) <= 1.e-6L * initial;
            for (int j = k - 1; j >= 0; --j) {
                for (int l = j + 1; l < k; ++l) b[j] -= h[j][l] * b[l];
                b[j] /= h[j][j];
                for (std::size_t i = 0; i < n; ++i) dx[i] += b[j] * v[j][i];
            }
            if (done) return true;
        }
        return true;    // An inexact direction must still reduce the residual.
    }

public:
    explicit Newton(std::size_t n)
      : basis_(restart + 1), f_(n), trial_(n), g_(n), delta_(n), probe_(n), image_(n) { basis_[0].resize(n); }

    bool solve(Array &x, auto const &evaluate, auto const &project) {
        evaluate(x, f_);
        for (int iter = 0; iter < 48; ++iter) {
            auto const error = norm(f_);
            if (error <= 4.e-14L) return true;
            if (!std::isfinite(error) || !correction(x, evaluate)) return false;
            Real step = 1;
            for (;;) {
                for (std::size_t i = 0; i < x.size(); ++i) trial_[i] = x[i] + step * delta_[i];
                project(trial_);
                evaluate(trial_, g_);
                if (norm(g_) < error) break;
                if (step <= 0x1p-16L) return false;
                step *= .5L;
            }
            x.swap(trial_);
            f_.swap(g_);
        }
        return false;
    }
};

}    // namespace dust::phase_detail
