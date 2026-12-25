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
#include "options.hpp"

template <typename T, int dimensions>
struct SRHDState : std::array<T, dimensions + 2> {
    static_assert(dimensions >= 1 && dimensions <= 3);
    static constexpr bool kSRHD = true;
    static constexpr int kFields = dimensions + 2;
    using Scalar = typename ElementType<T>::type;
    using Speeds = Eigenvalues<T, kFields>;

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
        using std::sqrt;
        T v2(0);
        for (auto const &v : velocity) {
            v2 += v * v;
        }
        if (!std::experimental::all_of(rho > 0 && pressure > 0 && v2 < 1)) {
            throw std::domain_error("SRHD requires rho > 0, p > 0 and |v| < 1");
        }
        Scalar const gamma = adiabaticIndex();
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
        return getDensity() > 0 && getEnergy() > 0 && discriminant() > 0;
    }
    bool sanityCheck() const {
        return std::experimental::all_of(realizable());
    }

    // Recheck transport nodes when transform roundoff can change admissibility.
    auto interior(SRHDState const &mean) const {
        Scalar const relative = std::sqrt(std::numeric_limits<Scalar>::epsilon());
        return getDensity() > relative * mean.getDensity() &&
            getEnergy() > relative * mean.getEnergy() &&
            discriminant() > relative * getEnergy() * (2 * getDensity() + getEnergy());
    }

    // q = E - sqrt(D^2 + |S|^2) is concave. Rationalize it on physical lanes.
    T margin() const {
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
        using std::abs;
        using std::sqrt;
        using std::experimental::all_of;
        using std::experimental::where;
        T const density = getDensity();
        T const energy = density + getEnergy();
        T const delta = discriminant();
        if (!all_of(density > 0 && getEnergy() > 0 && delta > 0)) {
            throw std::domain_error("Inadmissible SRHD conserved state");
        }

        // Cai, Qiu & Wu (2024), NR-II, Algorithm 2.3. A = E^2 - |S|^2.
        // Rationalize sqrt(A)-D and sqrt((E+p)^2-|S|^2)-sqrt(A) to retain
        // pressure accuracy when thermal energy is small compared with D.
        Scalar const gm1 = adiabaticIndex() - 1;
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
                result.rho = density * (z * inverse);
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

    T getPressure() const {
        return primitive().pressure;
    }

    // Mignone & Bodo (2005), equations 21-24. Transverse velocity enters
    // through the full Lorentz factor in sigma = c_s^2 / (W^2 (1-c_s^2)).
    Speeds eigenvalues(int dim, Primitive const &gas) const {
        using std::sqrt;
        Scalar const gamma = adiabaticIndex();
        T const thermal = (gamma / (gamma - 1)) * gas.pressure;
        T const sigma = (gamma * gas.pressure / (getDensity() + getEnergy() + gas.pressure)) *
            ((gas.rho + thermal) / (gas.rho + (2 - gamma) * thermal));
        T const v = gas.velocity[dim];
        T const acoustic = sqrt(sigma * (1 - v * v + sigma));
        T const inverse = 1 / (1 + sigma);
        return {(v - acoustic) * inverse, v, (v + acoustic) * inverse};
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
        auto const l = left.primitive();
        auto const r = right.primitive();
        auto const sl = left.eigenvalues(dim, l);
        auto const sr = right.eigenvalues(dim, r);
        T const lo = min(T(0), min(sl.lower(), sr.lower()));
        T const hi = max(T(0), max(sl.upper(), sr.upper()));
        T const inverse = 1 / (hi - lo);
        auto const fl = left.flux(dim, l.pressure, l.velocity[dim]);
        auto const fr = right.flux(dim, r.pressure, r.velocity[dim]);
        SRHDState result;
        for (int f = 0; f < kFields; ++f) {
            result[f] = (hi * fl[f] - lo * fr[f] + lo * hi * (right[f] - left[f])) * inverse;
        }
        return result;
    }
};

template <typename T, int dimensions>
struct CanDoArithmetic<SRHDState<T, dimensions>> : std::true_type {};
