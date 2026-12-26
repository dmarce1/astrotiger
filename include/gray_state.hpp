// Gray M2 and M3 moments, with a full three-dimensional angle even on a slab.
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <experimental/simd>
#include <limits>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <vector>

#include "eigenvalues.hpp"
#include "m3_closure.hpp"
#include "util.hpp"

template <typename T, int dimensions, int rank>
struct GrayState : std::array<T, (rank + 1) * (rank + 1)> {
    static_assert(dimensions >= 1 && dimensions <= 3);
    static_assert(rank == 2 || rank == 3);
    static constexpr int kMomentOrder = rank;
    static constexpr bool kM2 = rank == 2;
    static constexpr bool kM3 = rank == 3;
    using Base = std::array<T, (rank + 1) * (rank + 1)>;
    using Scalar = typename ElementType<T>::type;
    static constexpr double kRoundoff = radiation::kMomentRoundoff<Scalar>;
    // Omit angular traces and, on a slab, components without an x index.
    using Closure = std::array<T, dimensions == 1 ? 2 * rank + 1 : 2 * rank + 3>;

    GrayState() = default;
    GrayState(Base const& u)
      : Base(u) {}

    static constexpr int fieldCount() {
        return (rank + 1) * (rank + 1);
    }
    static std::vector<std::string> getFieldNames() {
        if constexpr (kM3) {
            return {"Er", "Fx", "Fy", "Fz", "Pxx", "Pxy", "Pxz", "Pyy", "Pyz", "Qxxx", "Qxxy",
                "Qxxz", "Qxyy", "Qxyz", "Qyyy", "Qyyz"};
        }
        return {"Er", "Fx", "Fy", "Fz", "Pxx", "Pxy", "Pxz", "Pyy", "Pyz"};
    }

    struct ComponentBasis {
        GrayState con2char(GrayState const& u) const {
            return u;
        }
        GrayState char2con(GrayState const& u) const {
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
            std::array<double, fieldCount()> u;
            for (int f = 0; f < fieldCount(); ++f) {
                u[f] = read((*this)[f]);
            }
            if constexpr (kM3) {
                auto const r = dimensions == 1 ? radiation::closeM3Slab(u, kRoundoff) :
                                                 radiation::closeM3(u, kRoundoff);
                constexpr int index[]{0, 1, 2, 3, 4, 6, 7, 10, 11};
                for (std::size_t j = 0; j < result.size(); ++j) {
                    write(result[j], r.r[index[j]]);
                }
            } else {
                auto const q = dimensions == 1 ? radiation::closeM2Slab(u, kRoundoff) :
                                                 radiation::closeM2(u, kRoundoff);
                for (std::size_t j = 0; j < result.size(); ++j) {
                    write(result[j], q.q[j < 5 ? j : j + 1]);
                }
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

    GrayState flux(int dim, Closure const& last) const {
        auto const& u = *this;
        // In M2 the cubic tensor comes from inversion. M3 transports it.
        auto const q = [&](int j) -> T const& {
            if constexpr (kM3) {
                return u[9 + j];
            } else {
                return last[j];
            }
        };
        GrayState result;
        if (dim == 0) {
            result = Base{u[1], u[4], u[5], u[6], q(0), q(1), q(2), q(3), q(4)};
            if constexpr (kM3) {
                for (int j = 0; j < 7; ++j) {
                    result[9 + j] = last[j];
                }
            }
        } else if (dim == 1 && dimensions >= 2) {
            result = Base{u[2], u[5], u[7], u[8], q(1), q(3), q(4), q(5), q(6)};
            if constexpr (kM3 && dimensions >= 2) {
                constexpr int index[]{1, 3, 4, 5, 6, 7, 8};
                for (int j = 0; j < 7; ++j) {
                    result[9 + j] = last[index[j]];
                }
            }
        } else if (dim == 2 && dimensions == 3) {
            result = Base{u[3], u[6], u[8], u[0] - u[4] - u[7], q(2), q(4), u[1] - q(0) - q(3),
                q(6), u[2] - q(1) - q(5)};
            if constexpr (kM3 && dimensions == 3) {
                result[9] = last[2];
                result[10] = last[4];
                result[11] = u[4] - last[0] - last[3];
                result[12] = last[6];
                result[13] = u[5] - last[1] - last[5];
                result[14] = last[8];
                result[15] = u[7] - last[3] - last[7];
            }
        } else {
            throw std::out_of_range("Gray moment flux axis");
        }
        return result;
    }
    GrayState flux(int dim) const {
        return flux(dim, close());
    }

    // Form F(U) + sign U. For DG faces apply the half factor before
    // summing, since a streaming beam can have F(U) = U near max().
    template <bool half = false>
    GrayState splitFlux(int dim, int sign, Closure const& q, double depth = 0) const {
        auto result = flux(dim, q);
        constexpr Scalar scale = half ? Scalar(.5) : Scalar(1);
        Scalar const jump = scale * Scalar(sign);
        Scalar const attenuation = depth > 1 ? Scalar(1 / depth / depth) : Scalar(1);
        result[0] = scale * result[0] + (jump * attenuation) * (*this)[0];
        for (int f = 1; f < fieldCount(); ++f) {
            result[f] = scale * result[f] + jump * (*this)[f];
        }
        if (depth > 1) {
            // Reduce the isotropic pressure jump, leaving the shear alone.
            T const correction = (jump * (attenuation - 1) / 3) * (*this)[0];
            result[4] += correction;
            result[7] += correction;
        }
        return result;
    }

    auto realizable(radiation::M3Check check = radiation::M3Check::admissible) const {
        if constexpr (kM2) {
            return covariance(Scalar(kRoundoff));
        } else {
            auto const test = [&](auto read) {
                radiation::M3 u;
                for (int j = 0; j < 16; ++j) {
                    u[j] = read((*this)[j]);
                }
                return radiation::m3Realizable(u, dimensions == 1, check, kRoundoff);
            };
            if constexpr (std::experimental::is_simd_v<T>) {
                // Polar support has its own boundary and resolution rules.
                // Keep those decisions and promoted float checks in m3Realizable.
                typename T::mask_type result(false);
                if constexpr (dimensions > 1 && std::is_same_v<Scalar, double>) {
                    using std::abs;
                    auto const& u = *this;
                    T const energy = u[0];
                    auto valid = energy > 0 && energy <= std::numeric_limits<double>::max();
                    // Subtracting a rejected negative energy can overflow.
                    if (std::experimental::all_of(valid)) {
                        for (int f = 1; f < fieldCount(); ++f)
                            valid = valid && abs(u[f]) - energy <= kRoundoff * energy;
                    }
                    // A bad lane can contain a vacuum or an unbounded ratio.
                    // Never evaluate a division there, even speculatively.
                    if (std::experimental::all_of(valid)) {
                        Base normalized;
                        normalized[0] = 1;
                        for (int f = 1; f < fieldCount(); ++f)
                            normalized[f] = u[f] / energy;
                        result = radiation::detail::positiveP3(normalized);
                        if (std::experimental::all_of(result))
                            return result;
                    }
                }
                for (std::size_t l = 0; l < T::size(); ++l) {
                    if (!result[l])
                        result[l] = test([&](T const& x) { return x[l]; });
                }
                return result;
            } else {
                return test([](T x) { return x; });
            }
        }
    }

    // Continuous M2 cone: E >= 0, tr P = E and C = P/E - H H^T/E² >= 0.
    // Test C + tol I by pivoting on the largest diagonal. An absolute
    // determinant tolerance would admit spurious shear of order sqrt(tol)
    // near two beams. Vacuum has all moments zero.
    auto covariance(Scalar tol) const
        requires(kM2)
    {
        using std::abs;
        using std::experimental::where;
        auto const& u = *this;
        auto valid = u[0] >= 0 && u[0] <= std::numeric_limits<Scalar>::max();
        // SIMD evaluates the subtraction even in a rejected lane.
        T e = u[0];
        where(!valid, e) = 0;
        for (int f = 1; f < fieldCount(); ++f) {
            valid = valid && abs(u[f]) - e <= tol * e;
        }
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
    auto interior(GrayState const& mean) const {
        if constexpr (kM3) {
            return realizable(radiation::M3Check::interior);
        } else {
            constexpr Scalar margin = 64 * std::numeric_limits<Scalar>::epsilon();
            return (*this)[0] > margin * mean[0] && covariance(-margin);
        }
    }
    bool sanityCheck() const {
        return std::experimental::all_of(realizable(radiation::M3Check::mean));
    }

    // Convex scaling of matched Bernstein controls toward the cell average.
    // Perform the line search only when a control has left the cone.
    friend T findPositivityPreservingTheta(GrayState const& mean, GrayState const& control) {
        using std::experimental::where;
        auto const valid = control.realizable();
        if (std::experimental::all_of(valid)) {
            return T(1);
        }
        T lo(0), hi(1);
        for (int j = 0; j < 32; ++j) {
            T const mid = (lo + hi) * Scalar(0.5);
            GrayState u;
            for (int f = 0; f < fieldCount(); ++f) {
                u[f] = mean[f] + mid * (control[f] - mean[f]);
            }
            auto const inside = u.realizable(radiation::M3Check::interior);
            where(inside, lo) = mid;
            where(!inside, hi) = mid;
        }
        lo *= Scalar(1) - std::cbrt(std::numeric_limits<Scalar>::epsilon());
        where(valid, lo) = 1;
        return lo;
    }
};
