// Special relativistic ideal gas, c = 1. Conserved fields are S_i, D and E-D.
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <experimental/simd>
#include <limits>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <vector>

#include "container_arithmetic.hpp"
#include "eigenvalues.hpp"
#include "hydro_scaling.hpp"
#include "options.hpp"
#include "riemann_solver.hpp"

template <typename T, int dimensions, RiemannSolver solver = kDefaultSrhdSolver>
struct SRHDState : std::array<T, dimensions + 2> {
    static_assert(dimensions >= 1 && dimensions <= 3);
    static_assert(solver == RiemannSolver::hll || solver == RiemannSolver::hllc);
    static constexpr bool kSRHD = true;
    static constexpr int kFields = dimensions + 2;
    using Scalar = typename ElementType<T>::type;
    using Speeds = Eigenvalues<T, kFields>;

    SRHDState() = default;
    // Initial data and checkpoints have identical conserved fields for both solvers.
    template <RiemannSolver other>
    SRHDState(SRHDState<T, dimensions, other> const &state)
      : std::array<T, kFields>(state) {}

    static constexpr int fieldCount() {
        return kFields;
    }
    static Scalar adiabaticIndex() {
        return Scalar(getOptions().hydro.gamma);
    }
    static std::vector<std::string> getFieldNames() {
        std::vector<std::string> names;
        for (int d = 0; d < dimensions; ++d) {
            names.push_back(std::string("S_") + char('x' + d));
        }
        names.push_back("D");
        names.push_back("E_minus_D");
        return names;
    }
    T const &getMomentum(int d) const {
        return (*this)[d];
    }
    T const &getDensity() const {
        return (*this)[dimensions];
    }
    T const &getEnergy() const {
        return this->back();
    }

    // Limit conserved components directly, without an Euler characteristic transform.
    struct ComponentBasis {
        SRHDState con2char(SRHDState const &u) const {
            return u;
        }
        SRHDState char2con(SRHDState const &u) const {
            return u;
        }
    };

    struct Primitive {
        T rho;
        std::array<T, dimensions> velocity;
        T pressure;
    };

    static SRHDState fromPrimitive(T rho, std::array<T, dimensions> const &velocity, T pressure) {
        return fromPrimitive(rho, velocity, pressure, adiabaticIndex());
    }

    // Local radiation exchange supplies its own adiabatic index.
    static SRHDState fromPrimitive(
        T rho, std::array<T, dimensions> const &velocity, T pressure, Scalar gamma) {
        using std::sqrt;
        T v2(0);
        for (auto const &v : velocity) {
            v2 += v * v;
        }
        if (!std::experimental::all_of(rho > 0 && pressure > 0 && v2 < 1)) {
            throw std::domain_error("SRHD requires rho > 0, p > 0 and |v| < 1");
        }
        T const w = 1 / sqrt(1 - v2);
        T const u2 = w * w * v2;
        T const density = rho * w;
        T const thermal = pressure / (gamma - 1);
        // W-1 = |Wv|^2/(W+1). Never subtract two rest energies in cold gas.
        T const energy = density * u2 / (w + 1) + thermal * (1 + gamma * u2);
        SRHDState result;
        result[dimensions] = density;
        result.back() = energy;
        for (int d = 0; d < dimensions; ++d) {
            result[d] = (density + energy + pressure) * velocity[d];
        }
        return result;
    }

    // E^2 - D^2 - |S|^2. Together with D > 0 and E-D > 0 this is the
    // Wu & Tang (2015) admissibility criterion, evaluated without E^2-D^2.
    T discriminant() const {
        T delta = getEnergy() * (2 * getDensity() + getEnergy());
        for (int d = 0; d < dimensions; ++d) {
            delta -= (*this)[d] * (*this)[d];
        }
        return delta;
    }
    auto realizable() const {
        return getDensity() > 0 && getEnergy() > 0 &&
            hydro_detail::withSafeScale(*this, [](auto const& u, T) { return u.discriminant() > 0; });
    }
    bool sanityCheck() const {
        return std::experimental::all_of(realizable());
    }

    // Recheck transport nodes when transform roundoff can change admissibility.
    auto interior(SRHDState const &mean) const {
        Scalar const relative = std::sqrt(std::numeric_limits<Scalar>::epsilon());
        return getDensity() > relative * mean.getDensity() &&
            getEnergy() > relative * mean.getEnergy() &&
            hydro_detail::withSafeScale(*this, [relative](auto const& u, T) {
                return u.discriminant() > relative * u.getEnergy() * (2 * u.getDensity() + u.getEnergy());
            });
    }

    // q = E - sqrt(D^2 + |S|^2) is concave. Rationalize it on physical lanes.
    T margin() const {
        return hydro_detail::withSafeScale(*this,
            [](auto const& u, T factor) { return u.scaledMargin() / factor; });
    }

private:
    T scaledMargin() const {
        using std::sqrt;
        using std::experimental::where;
        T const density = getDensity();
        T s2(0);
        for (int d = 0; d < dimensions; ++d) {
            s2 += (*this)[d] * (*this)[d];
        }
        T const norm = sqrt(density * density + s2);
        T const energy = density + getEnergy();
        T denominator = energy + norm;
        where(energy <= 0, denominator) = 1;
        T q = discriminant() / denominator;
        where(energy <= 0, q) = energy - norm;
        return q;
    }

public:
    // One factor for all fields preserves the cell average and the momentum cone.
    friend T findPositivityPreservingTheta(SRHDState const &mean, SRHDState const &control) {
        using std::min;
        using std::experimental::where;
        auto const fraction = [](T const &a, T const &b) {
            T const safety = T(1 - std::sqrt(std::numeric_limits<Scalar>::epsilon()));
            T denominator = a - b;
            where(b > 0, denominator) = 1;
            T theta(1);
            where(b <= 0, theta) = safety * a / denominator;
            return theta;
        };
        return min(fraction(mean.getDensity(), control.getDensity()),
            fraction(mean.margin(), control.margin()));
    }

    Primitive primitive() const {
        return primitive(adiabaticIndex());
    }

    Primitive primitive(Scalar gamma) const {
        return hydro_detail::withSafeScale(*this, [this, gamma](auto const& u, T factor) {
            auto gas = u.recoverPrimitive(gamma, getDensity());
            gas.pressure /= factor;
            return gas;
        });
    }

private:
    Primitive recoverPrimitive(Scalar gamma, T const &originalDensity) const {
        using std::abs;
        using std::sqrt;
        using std::experimental::all_of;
        using std::experimental::where;
        T const density = getDensity();
        T const energy = density + getEnergy();
        T const delta = discriminant();
        if (!all_of(originalDensity > 0 && getEnergy() > 0 && delta > 0)) {
            throw std::domain_error("Inadmissible SRHD conserved state");
        }

        // Cai, Qiu & Wu (2024), NR-II, Algorithm 2.3. A = E^2 - |S|^2.
        // Rationalize sqrt(A)-D and sqrt((E+p)^2-|S|^2)-sqrt(A) to retain
        // pressure accuracy when thermal energy is small compared with D.
        Scalar const gm1 = gamma - 1;
        T const a = density * density + delta;
        T const root = sqrt(a);
        T const b = (1 - gm1) * energy;
        T const c = gm1 * delta * (root / (root + density));
        T p(0);
        where(density * energy < a, p) = 2 * c / (b + sqrt(b * b + 4 * c));
        for (int iteration = 0; iteration < 64; ++iteration) {
            T const z = sqrt(a + p * (2 * energy + p));
            T const residual = p * (p + b + gm1 * density * ((2 * energy + p) / (z + root))) - c;
            if (all_of(abs(residual) <= (16 * std::numeric_limits<Scalar>::epsilon()) * c)) {
                T const inverse = 1 / (energy + p);
                Primitive result;
                result.pressure = p;
                // z/(E+p) is dimensionless. In hot gas the pressure solve's
                // scale can round D to zero even though D/W is representable.
                result.rho = originalDensity * (z * inverse);
                for (int d = 0; d < dimensions; ++d) {
                    result.velocity[d] = (*this)[d] * inverse;
                }
                return result;
            }
            T const derivative = 2 * p + b + gm1 * density * ((energy + p) / z);
            p -= residual / derivative;
        }
        throw std::runtime_error("SRHD pressure recovery failed to converge");
    }

public:
    T getPressure() const {
        return primitive().pressure;
    }

    // Mignone & Bodo (2005), equations 21-24. Transverse velocity enters
    // through the full Lorentz factor in sigma = c_s^2 / (W^2 (1-c_s^2)).
    Speeds eigenvalues(int dim, Primitive const &gas) const {
        using std::sqrt;
        Scalar const gamma = adiabaticIndex();
        T const thermal = (gamma / (gamma - 1)) * gas.pressure;
        // Write sigma = a/b and normalize before taking the square root.
        // For gamma = 2 and hot gas, sigma squared can overflow.
        T const a = gamma * gas.pressure / (getDensity() + getEnergy() + gas.pressure);
        T const b = (gas.rho + (2 - gamma) * thermal) / (gas.rho + thermal);
        T const inverse = 1 / (a + b);
        T const v = gas.velocity[dim];
        T const center = v * (b * inverse);
        T const acoustic = sqrt((a * inverse) * (1 - v * center));
        return {center - acoustic, v, center + acoustic};
    }
    Speeds eigenvalues(int dim) const {
        return eigenvalues(dim, primitive());
    }

    SRHDState flux(int dim, T const &pressure, T const &v) const {
        SRHDState result;
        for (int d = 0; d < dimensions; ++d) {
            result[d] = (*this)[d] * v;
        }
        result[dim] += pressure;
        result[dimensions] = getDensity() * v;
        result.back() = (getEnergy() + pressure) * v;
        return result;
    }
    SRHDState flux(int dim, T const &pressure) const {
        return flux(dim, pressure, (*this)[dim] / (getDensity() + getEnergy() + pressure));
    }
    SRHDState flux(int dim) const {
        return flux(dim, getPressure());
    }

    friend SRHDState solveRiemannProblem(SRHDState const &left, SRHDState const &right, int dim) {
        using std::max;
        using std::min;
        using std::experimental::all_of;
        using std::experimental::where;
        auto const l = left.primitive();
        auto const r = right.primitive();
        auto const sl = left.eigenvalues(dim, l);
        auto const sr = right.eigenvalues(dim, r);
        T const lo = min(T(0), min(sl.lower(), sr.lower()));
        T const hi = max(T(0), max(sl.upper(), sr.upper()));
        T const vl = l.velocity[dim], vr = r.velocity[dim];
        auto const hll = [&] {
            T const inverse = 1 / (hi - lo);
            auto const fl = left.flux(dim, l.pressure, vl);
            auto const fr = right.flux(dim, r.pressure, vr);
            SRHDState result;
            for (int f = 0; f < kFields; ++f) {
                result[f] = (hi * fl[f] - lo * fr[f] + lo * hi * (right[f] - left[f])) * inverse;
            }
            return result;
        };
        if constexpr (solver == RiemannSolver::hll) {
            return hll();
        } else {
            using std::abs;
            using std::sqrt;
            if (all_of(lo == 0)) {
                return left.flux(dim, l.pressure, vl);
            }
            if (all_of(hi == 0)) {
                return right.flux(dim, r.pressure, vr);
            }

            // Mignone & Bodo (2005), (16)-(18). Equate the two expressions
            // p* = p + q (s-v)/(1-lambda s), q = (E+p)(lambda-v), E = e+D.
            // This gives a s^2 - b s + c = 0 without forming an HLL state.
            T const ql = (left.getDensity() + left.getEnergy() + l.pressure) * (lo - vl);
            T const qr = (right.getDensity() + right.getEnergy() + r.pressure) * (hi - vr);
            T const dp = l.pressure - r.pressure;
            T const a = lo * qr - hi * ql + lo * hi * dp;
            T b = qr * (1 + lo * vr) - ql * (1 + hi * vl) + (lo + hi) * dp;
            T const c = qr * vr - ql * vl + dp;

            // Normalize before squaring. The rationalized physical root also
            // covers a = 0. Keep inactive SIMD lanes safe under FPE traps.
            auto const inside = lo < 0 && hi > 0 && b > 0;
            where(!inside, b) = 1;
            T inverse = 1 / b;
            where(!inside, inverse) = 0;
            T const cn = c * inverse;
            T const disc = 1 - 4 * (a * inverse) * cn;
            T s = 2 * cn / (1 + sqrt(max(T(0), disc)));
            auto const valid = inside && disc >= 0 && lo < s && s < hi && abs(s) < 1;
            where(!valid, s) = 0;

            // Only the star on the upwind side of the contact is needed.
            auto const select = [&](T x, T const &y) {
                where(s < 0, x) = y;
                return x;
            };
            T const wave = select(lo, hi);
            T const v = select(vl, vr);
            T const p = select(l.pressure, r.pressure);
            T const change = select(ql, qr) * ((s - v) / (1 - wave * s));
            T const pStar = p + change;
            T width = wave - s;
            where(!valid, width) = 1;
            T const invWidth = 1 / width;
            T const weight = (wave - v) * invWidth;
            SRHDState star;
            for (int f = 0; f < kFields; ++f) {
                star[f] = weight * select(left[f], right[f]);
            }
            star[dim] += change * invWidth;
            // Subtract the mass jump from the total energy jump analytically.
            star.back() += (s * change + p * (s - v)) * invWidth;

            // pStar is an auxiliary flux variable and can be negative in
            // expansions. Test the conserved star instead (section 3.1.2).
            auto result = star.flux(dim, pStar, s);
            auto const useStar = valid && star.realizable();
            if (!all_of(useStar)) {
                auto const fallback = hll();
                for (int f = 0; f < kFields; ++f) {
                    where(!useStar, result[f]) = fallback[f];
                }
            }
            return result;
        }
    }
};

template <typename T, int dimensions, RiemannSolver solver>
struct CanDoArithmetic<SRHDState<T, dimensions, solver>> : std::true_type {};

template <typename T, int dimensions>
using SRHDStateHLL = SRHDState<T, dimensions, RiemannSolver::hll>;

template <typename T, int dimensions>
using SRHDStateHLLC = SRHDState<T, dimensions, RiemannSolver::hllc>;
