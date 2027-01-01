// Fit a translation and a rotation to an integrated force and torque.
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <utility>

namespace rigid_motion {

using Vector = std::array<double, 3>;
using Impulse = std::array<long double, 3>;
inline long double magnitude(Impulse const &x) {
    return std::sqrt(x[0] * x[0] + x[1] * x[1] + x[2] * x[2]);
}
template <class A, class B>
inline auto cross(A const &x, B const &y) {
    return std::array{
        x[1] * y[2] - x[2] * y[1], x[2] * y[0] - x[0] * y[2], x[0] * y[1] - x[1] * y[0]};
}
inline void addMoment(Impulse &sum, Vector const &x, Impulse const &p) {
    auto const moment = cross(x, p);
    for (int a = 0; a < 3; ++a)
        sum[a] += moment[a];
}

// Weighted moments about the origin. The caller supplies the sum of
// the weights to fit(), which shifts the tensor to the weighted center.
struct RotationFit {
    using Tensor = std::array<Impulse, 3>;
    Impulse first{};
    Tensor second{};
    void add(Vector const &x, long double weight) {
        for (int i = 0; i < 3; ++i) {
            long double const z = weight * x[i];
            first[i] += z;
            for (int j = 0; j <= i; ++j)
                second[i][j] += z * x[j];
        }
    }
    // Symmetric pivoting leaves unconstrained rotations at zero.
    // Check the original equations, including any dependent rows.
    static Impulse solve(Tensor const &inertia, Impulse rhs, long double scale, long double raw,
        long double rounding = 0) {
        auto j = inertia;
        auto const target = rhs;
        std::array<int, 3> order{0, 1, 2};
        long double const largest = std::max({j[0][0], j[1][1], j[2][2]});
        // Input rounding limits both the numerical rank and the attainable residual.
        long double const tol = std::max(2048 * std::numeric_limits<long double>::epsilon(), rounding);
        long double const pivotFloor = tol * std::max(raw, largest);
        int rank = 0;
        for (int k = 0; k < 3; ++k) {
            for (int i = k + 1; i < 3; ++i)
                if (j[order[i]][order[i]] > j[order[k]][order[k]])
                    std::swap(order[k], order[i]);
            int const a = order[k];
            // A single off-center support can leave tiny positive diagonal entries
            // when the centroid term cancels the entire raw moment.
            if (j[a][a] <= pivotFloor)
                break;
            ++rank;
            for (int i = k + 1; i < 3; ++i) {
                int const b = order[i];
                long double const f = j[b][a] / j[a][a];
                rhs[b] -= f * rhs[a];
                for (int l = k + 1; l < 3; ++l)
                    j[b][order[l]] -= f * j[a][order[l]];
            }
        }
        Impulse z{}, residual = target;
        for (int k = rank - 1; k >= 0; --k) {
            int const a = order[k];
            for (int l = k + 1; l < rank; ++l)
                rhs[a] -= j[a][order[l]] * z[order[l]];
            z[a] = rhs[a] / j[a][a];
        }
        for (int i = 0; i < 3; ++i)
            for (int k = 0; k < 3; ++k)
                residual[i] -= inertia[i][k] * z[k];
        if (!(magnitude(residual) <= tol * (scale + largest * magnitude(z))))
            throw std::domain_error("infeasible angular impulse");
        return z;
    }
    Impulse fit(long double capacity, Impulse const &force, Impulse torque, Vector &center,
        long double rounding = 0) const {
        Impulse c{};
        Tensor j{};
        for (int i = 0; i < 3; ++i) {
            c[i] = first[i] / capacity;
            center[i] = double(c[i]);
        }
        for (int i = 0; i < 3; ++i) {
            long double const diag = std::max(0.L, second[i][i] - first[i] * c[i]);
            for (int k = 0; k < 3; ++k)
                if (i != k)
                    j[k][k] += diag;
            for (int k = 0; k < i; ++k)
                j[i][k] = j[k][i] = first[i] * c[k] - second[i][k];
        }
        // A nearly radial force can lose most of its torque to cancellation
        // after the individual moments are rounded for transport. Bound the
        // roundoff using the products before the cross-product subtraction.
        Impulse shift{}, terms{};
        for (int i = 0; i < 3; ++i) {
            int const j = (i + 1) % 3, k = (i + 2) % 3;
            long double const a = c[j] * force[k], b = c[k] * force[j];
            shift[i] = a - b;
            terms[i] = std::abs(a) + std::abs(b);
        }
        long double const scale = magnitude(terms) + magnitude(torque);
        for (int i = 0; i < 3; ++i)
            torque[i] = shift[i] - torque[i];
        return solve(j, torque, scale, second[0][0] + second[1][1] + second[2][2], rounding);
    }
};

}    // namespace rigid_motion
