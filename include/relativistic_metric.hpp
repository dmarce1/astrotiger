#pragma once

#include <array>
#include <cmath>
#include <cstddef>
#include <stdexcept>

#include "fo_ccz4.hpp"
#include "fo_ccz4_metric.hpp"

namespace amr::relativistic {

template <class Action>
inline void quadraticLines(Action const &action) {
    for (int s = 1; s <= 9; s *= 3) {
        for (int i = 0; i < 27; i += 3 * s) {
            for (int j = i; j < i + s; ++j) action(j, j + s, j + 2 * s);
        }
    }
}

inline bool positiveMetric(std::array<double, 6> const &g) {
    auto const &[a, b, c, d, f, z] = g;
    double const det = a * (d * z - f * f) + b * (c * f - b * z) + c * (b * f - c * d);
    return a > 0 && a * d > b * b && det > 0 && std::isfinite(det);
}

template <int D>
inline double waveSpeedSum(fo_ccz4::State const &u, fo_ccz4::Parameters const &p) {
    double speed = 0;
    for (int d = 0; d < D; ++d) speed += fo_ccz4::maxSpeed(u, d, p);
    return speed;
}

inline bool zeroShift(fo_ccz4::State const &u) {
    using namespace fo_ccz4;
    for (int i = 0; i < 3; ++i) {
        if (u[beta + i] != 0) return false;
        for (int j = 0; j < 3; ++j)
            if (u[B(i, j)] != 0) return false;
    }
    return true;
}

inline bool guardMetric(auto const &p, bool equilibrium) {
    return p.limiter && p.hybrid && !p.fixedMetric && !equilibrium &&
        p.gravity.frozenShift && p.gravity.invTau == 0;
}

// The driver's incoming face buffer is free until the first face copy.
// Save the original element there while consuming the first time slice.
// The returned predictor must never reference this buffer.
template <class Element>
struct MetricTrial {
    Element *backup;
    void save(int i, auto const &u) {
        if (backup && !zeroShift(u.geometry)) backup = nullptr;
        if (backup) (*backup)[i] = u;
    }
    bool accepts(fo_ccz4::State const &g) const {
        return !backup || positiveMetric({g[0], g[1], g[2], g[3], g[4], g[5]});
    }
};

template <bool check, class Element>
inline auto metricTrial(Element &incoming, auto const &p, bool equilibrium) {
    if constexpr (check) return MetricTrial<Element>{guardMetric(p, equilibrium) ? &incoming : nullptr};
    else return nullptr;
}

// Relative compression rate for the constant-in-time predictor. With
// zero shift and no determinant relaxation, (12a) gives g' = -2 alpha A_TF.
// A rate s bounds the largest generalized eigenvalue iff s g + g' is
// positive semidefinite. Test strict positivity without an eigensolve.
// The DG3 wave denominator already includes 2*N-1 = 5. Keep its exact
// value when it dominates, and the same Courant margin otherwise.
inline double metricInverseStep(fo_ccz4::State const &u, double wave) {
    using namespace fo_ccz4;
    if (!zeroShift(u)) return wave;
    Metric const h(u);
    double const scale = -2 * std::exp(u[logAlpha]);
    double const trace = h.trace(u, at(0, 0)) / 3;
    std::array<double, 6> rate;
    for (int i = 0; i < 6; ++i) rate[i] = scale * (u[at(0, 0) + i] - u[i] * trace);
    auto safe = [&](double inverse) {
        double const t = 0.2 / inverse;
        std::array<double, 6> trial;
        for (int i = 0; i < 6; ++i) trial[i] = u[i] + t * rate[i];
        return positiveMetric(trial);
    };
    if (safe(wave)) return wave;
    double lo = wave, hi = wave;
    do {
        lo = hi;
        hi *= 2;
        if (!(hi > 0 && std::isfinite(hi)))
            throw std::domain_error("No finite inverse step for metric strain");
    } while (!safe(hi));
    // Only a strain-limited node needs a bracket. Round toward the
    // admissible endpoint, independent of element and owner ordering.
    for (;;) {
        double const mid = lo + 0.5 * (hi - lo);
        if (mid == lo || mid == hi) return hi;
        if (safe(mid)) hi = mid;
        else lo = mid;
    }
}

// A positive definite tensor Bernstein net certifies the whole quadratic
// element by convexity. Failure means only that the certificate is lost.
inline bool resolvedMetric(auto const &e) {
    std::array<std::array<double, 6>, 27> b;
    for (int i = 0; i < 27; ++i) {
        for (int f = 0; f < 6; ++f) b[i][f] = e[i].geometry[f];
    }
    quadraticLines([&](int l, int m, int r) {
        for (int f = 0; f < 6; ++f) b[m][f] += 0.5 * ((b[m][f] - b[l][f]) + (b[m][f] - b[r][f]));
    });
    for (auto const &g : b)
        if (!positiveMetric(g)) return false;
    return true;
}

// For each line use the convex Bernstein controls ((l+m)/2, m, (m+r)/2).
// Evaluation at the Lobatto nodes preserves l+4m+r before projection.
inline bool limitMetric(auto &e) {
    if (resolvedMetric(e)) return false;
    for (auto const &u : e) (void)fo_ccz4::Metric(u.geometry);
    quadraticLines([&](int l, int m, int r) {
        for (std::size_t f = 0; f < fo_ccz4::State{}.size(); ++f) {
            double const x = e[l].geometry[f], y = e[m].geometry[f], z = e[r].geometry[f];
            e[l].geometry[f] = 0.5 * (x + y);
            e[m].geometry[f] = y + 0.125 * ((x - y) + (z - y));
            e[r].geometry[f] = 0.5 * (z + y);
        }
    });
    for (auto &u : e) fo_ccz4::project(u.geometry);
    return true;
}

} // namespace amr::relativistic
