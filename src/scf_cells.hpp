#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <stdexcept>

namespace scf::detail {

// Volumetric mean of [H_c + g.x]_+^p in a unit cube centered at zero.
// g carries the signed full-cell enthalpy differences, before clipping.
// Take central differences of the m-fold antiderivative along nonflat axes.
using Gradient = std::array<double, 3>;

using Wide = long double;

template <int N>
Wide integrate(Wide h, std::array<Wide, 3> const& d, Wide p) {
    if constexpr (N == 0) {
        return h > 0 ? std::pow(h, p) : 0;
    } else {
        Wide top = h;
        for (int j = 0; j < N; ++j)
            top += d[j] / 2;
        if (top <= 0)
            return 0;
        Wide const small = d[N - 1];
        if (!small)
            return integrate<N - 1>(h, d, p);
        if constexpr (N == 1) {
            if (small >= top)
                return std::pow(top, p + 1) / ((p + 1) * small);
            return std::pow(top, p + 1) * (-std::expm1((p + 1) * std::log1p(-small / top))) /
                ((p + 1) * small);
        } else {
            // Near-flat differences can lose all precision when divided out.
            // Apply Gauss-Legendre only in such a direction. The long
            // direction still uses the analytic positive-part integral.
            if (small < top * 1e-4L) {
                auto const pair = [&](Wide t) {
                    return integrate<N - 1>(h + small * t, d, p) +
                        integrate<N - 1>(h - small * t, d, p);
                };
                return .1739274225687269287L * pair(.4305681557970262876L) +
                    .3260725774312730713L * pair(.1699905217924281324L);
            }
            Wide scale = 1;
            for (int j = 0; j < N; ++j)
                scale *= d[j] * (p + j + 1);
            auto const positive = [&](Wide t) { return t > 0 ? std::pow(t, p + N) : 0.L; };
            auto const diff = [&](Wide t) { return positive(t) - positive(t - small); };
            Wide value = diff(top) - diff(top - d[0]);
            if constexpr (N == 3)
                value -= diff(top - d[1]) - diff(top - d[0] - d[1]);
            return value / scale;
        }
    }
}

inline double average(double h, Gradient g, double p) {
    for (double& v : g)
        v = std::abs(v);
    if (h <= -.5 * (g[0] + g[1] + g[2]))
        return 0;
    if (g[1] > g[0])
        std::swap(g[0], g[1]);
    if (g[2] > g[1])
        std::swap(g[1], g[2]);
    if (g[1] > g[0])
        std::swap(g[0], g[1]);
    double const out = double(integrate<3>(h, {g[0], g[1], g[2]}, p));
    if (!(out >= 0 && std::isfinite(out)))
        throw std::runtime_error("Invalid SCF enthalpy integral");
    return out;
}

struct Geometry {
    double left, right, xLeft, xRight;
    Geometry(double x, double h, double cut)
      : left(std::clamp((cut - x) / h + .5, 0., 1.))
      , right(1 - left)
      , xLeft(x - .5 * h * right)
      , xRight(x + .5 * h * left) {}
};

struct Measure {
    std::array<double, 2> sum{}, moment{};
    double overlap = 0;
    void add(double slice, Geometry const& g) {
        double const l = g.left * slice, r = g.right * slice;
        sum[0] += l;
        sum[1] += r;
        moment[0] += l * g.xLeft;
        moment[1] += r * g.xRight;
        overlap += l * g.right;
    }
    double ratio() const {
        return sum[1] / sum[0];
    }
    double total() const {
        return sum[0] + sum[1];
    }
    double axis() const {
        return (moment[0] + moment[1]) / total();
    }
    double separation() const {
        return moment[1] / sum[1] - moment[0] / sum[0];
    }
    std::array<double, 2> scales(std::array<double, 2> target, double dv) const {
        // A cut cell stores just one density. Scaling its two parts
        // independently and then averaging changes both remeasured masses.
        // Solve the weighted two-by-two moment equations instead.
        double const a = sum[0] - overlap, d = sum[1] - overlap, b = overlap;
        double const det = a * d - b * b;
        if (!(det > 1.e-14 * a * d && a > 0 && d > 0))
            throw std::runtime_error("Empty SCF lobe or singular mass projection");
        std::array<double, 2> const factors{(d * target[0] - b * target[1]) / (dv * det),
            (a * target[1] - b * target[0]) / (dv * det)};
        if (!(factors[0] > 0 && factors[1] > 0))
            throw std::runtime_error("Negative SCF mass projection");
        return factors;
    }
};

}    // namespace scf::detail
