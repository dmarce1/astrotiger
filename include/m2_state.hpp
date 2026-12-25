// Nine gray moments, with a full three-dimensional angle even on a slab.
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <experimental/simd>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

#include "eigenvalues.hpp"
#include "m2_closure.hpp"
#include "util.hpp"

template <typename T, int dimensions>
struct M2State : std::array<T, 9> {
    static_assert(dimensions >= 1 && dimensions <= 3);
    static constexpr bool kM2 = true;
    using Base = std::array<T, 9>;
    using Scalar = typename ElementType<T>::type;
    // Only seven independent third moments. An x flux uses just the first five.
    using Closure = std::array<T, dimensions == 1 ? 5 : 7>;

    M2State() = default;
    M2State(Base const& u)
      : Base(u) {}

    static constexpr int fieldCount() {
        return 9;
    }
    static std::vector<std::string> getFieldNames() {
        return {"Er", "Fx", "Fy", "Fz", "Pxx", "Pxy", "Pxz", "Pyy", "Pyz"};
    }

    struct ComponentBasis {
        M2State con2char(M2State const& u) const {
            return u;
        }
        M2State char2con(M2State const& u) const {
            return u;
        }
    };

    // Bounds for Lax-Friedrichs. The entropy Hessian and directional flux
    // pencil share positive weights and each ordinate has |n_d| <= 1.
    Eigenvalues<T, 2> eigenvalues(int) const {
        return {T(-1), T(0), T(1)};
    }

    Closure close() const {
        Closure result;
        auto const evaluate = [&](auto const& read, auto const& write) {
            radiation::M2 u;
            for (int f = 0; f < 9; ++f) {
                u[f] = read((*this)[f]);
            }
            auto const q = dimensions == 1 ? radiation::closeM2Slab(u) : radiation::closeM2(u);
            for (std::size_t j = 0; j < result.size(); ++j) {
                write(result[j], q.q[j < 5 ? j : j + 1]);
            }
        };
        if constexpr (std::experimental::is_simd_v<T>) {
            for (std::size_t l = 0; l < T::size(); ++l) {
                evaluate(
                    [&](T const& x) { return x[l]; }, [&](T& x, double y) { x[l] = Scalar(y); });
            }
        } else {
            evaluate([](T x) { return x; }, [](T& x, double y) { x = T(y); });
        }
        return result;
    }

    M2State flux(int dim, Closure const& q) const {
        auto const& u = *this;
        if (dim == 0) {
            return Base{u[1], u[4], u[5], u[6], q[0], q[1], q[2], q[3], q[4]};
        }
        if constexpr (dimensions > 1) {
            if (dim == 1) {
                return Base{u[2], u[5], u[7], u[8], q[1], q[3], q[4], q[5], q[6]};
            }
            if (dim == 2 && dimensions == 3) {
                return Base{u[3], u[6], u[8], u[0] - u[4] - u[7], q[2], q[4], u[1] - q[0] - q[3],
                    q[6], u[2] - q[1] - q[5]};
            }
        }
        throw std::out_of_range("M2 flux axis");
    }
    M2State flux(int dim) const {
        return flux(dim, close());
    }

    // Send F(U) + sign U to the face. In thick cells reduce the jump in
    // E and its isotropic pressure contribution, leaving the shear jump alone.
    M2State splitFlux(int dim, int sign, Closure const& q, double depth = 0) const {
        auto result = flux(dim, q);
        Scalar const attenuation = depth > 1 ? Scalar(1 / (depth * depth)) : Scalar(1);
        result[0] += (Scalar(sign) * attenuation) * (*this)[0];
        for (int f = 1; f < 9; ++f) {
            result[f] += Scalar(sign) * (*this)[f];
        }
        if (depth > 1) {
            T const correction = (Scalar(sign) * (attenuation - 1) / 3) * (*this)[0];
            result[4] += correction;
            result[7] += correction;
        }
        return result;
    }

    // Continuous M2 cone: E >= 0, tr P = E and C = P/E - H H^T/E² >= 0.
    // Test C + tol I by pivoting on the largest diagonal. An absolute
    // determinant tolerance would admit spurious shear of order sqrt(tol)
    // near two beams. Vacuum has all moments zero.
    auto realizable(Scalar tol = 64 * std::numeric_limits<Scalar>::epsilon()) const {
        using std::abs;
        using std::experimental::where;
        auto const& u = *this;
        auto valid = u[0] >= 0;
        for (int f = 1; f < 9; ++f) {
            valid = valid && abs(u[f]) <= (1 + tol) * u[0];
        }
        T e = u[0];
        where(!valid || e == 0, e) = 1;
        auto const scaled = [&](int f) {
            T x = u[f];
            where(!valid, x) = 0;
            return x / e;
        };
        T const x = scaled(1), y = scaled(2), z = scaled(3);
        T const xx = scaled(4), yy = scaled(7);
        T a = (xx - x * x) + tol, b = (yy - y * y) + tol, c = (1 - xx - yy - z * z) + tol;
        T d = scaled(5) - x * y, f = scaled(6) - x * z, g = scaled(8) - y * z;
        auto const exchange = [](auto mask, T& x, T& y) {
            T const tmp = x;
            where(mask, x) = y;
            where(mask, y) = tmp;
        };
        auto const pivotY = b > a;
        exchange(pivotY, a, b);
        exchange(pivotY, f, g);
        auto const pivotZ = c > a;
        exchange(pivotZ, a, c);
        exchange(pivotZ, d, g);
        valid = valid && b >= 0 && c >= 0 && abs(d) <= a && abs(f) <= a && abs(g) <= a;
        T const ab = a * b - d * d, ac = a * c - f * f, off = a * g - d * f;
        return valid && ab >= 0 && ac >= 0 && ab * ac >= off * off;
    }
    auto interior(M2State const& mean) const {
        constexpr Scalar margin = 64 * std::numeric_limits<Scalar>::epsilon();
        return (*this)[0] > margin * mean[0] && realizable(-margin);
    }
    bool sanityCheck() const {
        return std::experimental::all_of(realizable());
    }

    // Convex scaling of matched Bernstein controls toward the cell average.
    // Perform the line search only when a control has left the cone.
    friend T findPositivityPreservingTheta(M2State const& mean, M2State const& control) {
        using std::experimental::where;
        auto const valid = control.realizable();
        if (std::experimental::all_of(valid)) {
            return T(1);
        }
        T lo(0), hi(1);
        for (int j = 0; j < 32; ++j) {
            T const mid = (lo + hi) * Scalar(0.5);
            M2State u;
            for (int f = 0; f < 9; ++f) {
                u[f] = mean[f] + mid * (control[f] - mean[f]);
            }
            auto const inside = u.realizable();
            where(inside, lo) = mid;
            where(!inside, hi) = mid;
        }
        lo *= Scalar(1) - std::cbrt(std::numeric_limits<Scalar>::epsilon());
        where(valid, lo) = 1;
        return lo;
    }
};
