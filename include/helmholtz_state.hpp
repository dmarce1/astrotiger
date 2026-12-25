// Newtonian Euler equations with a fixed-composition Helmholtz EOS.
#pragma once

#include <algorithm>
#include <array>
#include <cfenv>
#include <cstddef>
#include <experimental/simd>
#include <stdexcept>
#include <string>
#include <vector>

#include "eigenvalues.hpp"
#include "options.hpp"

namespace stellar_eos {

// Inputs and outputs in hydro code units, except for temperature (K).
struct Thermal {
    double pressure;
    double sound;
    double energy;    // Specific internal energy, excluding bulk kinetic energy.
    double temperature;
};

// A zero result marks an inadmissible trial state for the RK retry and limiter.
Thermal fromEnergy(double rho, double energy);
Thermal fromPressure(double rho, double pressure);

}    // namespace stellar_eos

template <typename T, int dimensions>
struct HelmholtzState : std::array<T, dimensions + 2> {
    static constexpr bool kHelmholtz = true;

    static constexpr int fieldCount() {
        return dimensions + 2;
    }

    static std::vector<std::string> getFieldNames() {
        std::vector<std::string> names;
        for (int d = 0; d < dimensions; ++d) {
            names.push_back(std::string("s_") + char('x' + d));
        }
        names.push_back("rho");
        names.push_back("eg");
        return names;
    }

    static void checkpointEos(auto const& require) {
        auto const& h = getOptions().hydro;
        require("helmholtz_abar", h.abar);
        require("helmholtz_zbar", h.zbar);
        require("helmholtz_density_unit", h.densityUnit);
        require("helmholtz_velocity_unit", h.velocityUnit);
    }

    T const& getDensity() const {
        return (*this)[dimensions];
    }
    T const& getEnergy() const {
        return this->back();
    }
    T const& getMomentum(int axis) const {
        return (*this)[axis];
    }

    struct ComponentBasis {
        HelmholtzState con2char(HelmholtzState const& u) const {
            return u;
        }
        HelmholtzState char2con(HelmholtzState const& u) const {
            return u;
        }
    };

    static HelmholtzState fromPrimitive(
        double rho, std::array<double, dimensions> const& velocity, double pressure) {
        auto const gas = stellar_eos::fromPressure(rho, pressure);
        if (!(gas.pressure > 0)) {
            throw std::domain_error(
                "Helmholtz cannot recover the initial pressure at this "
                "density and composition. Check hydro.densityUnit and hydro.velocityUnit");
        }
        HelmholtzState u;
        u[dimensions] = rho;
        double energy = gas.energy;
        for (int d = 0; d < dimensions; ++d) {
            u[d] = rho * velocity[d];
            energy += 0.5 * velocity[d] * velocity[d];
        }
        u.back() = rho * energy;
        return u;
    }

    struct Closure {
        T pressure;
        T sound;
    };

    Closure recover() const {
        // An off-table trial density can overflow the kinetic subtraction.
        // Let those lanes fail recovery even when the driver traps overflow.
        std::fenv_t env;
        std::feholdexcept(&env);
        T const density = getDensity();
        T internal = getEnergy();
        for (int d = 0; d < dimensions; ++d) {
            internal -= 0.5 * (*this)[d] * ((*this)[d] / density);
        }
        T const e = internal / density;
        std::fesetenv(&env);
        if constexpr (std::experimental::is_simd_v<T>) {
            Closure result;
            for (size_t i = 0; i < T::size(); ++i) {
                auto const gas = stellar_eos::fromEnergy(getDensity()[i], e[i]);
                result.pressure[i] = gas.pressure;
                result.sound[i] = gas.sound;
            }
            return result;
        } else {
            auto const gas = stellar_eos::fromEnergy(getDensity(), e);
            return {gas.pressure, gas.sound};
        }
    }

    auto realizable() const {
        return recover().pressure > 0;
    }
    bool sanityCheck() const {
        return std::experimental::all_of(realizable());
    }

    Closure close() const {
        auto const gas = recover();
        if (!std::experimental::all_of(gas.pressure > 0)) {
            throw std::domain_error("Inadmissible Helmholtz flux state");
        }
        return gas;
    }

    Closure primitive() const {
        return close();
    }

    Eigenvalues<T, dimensions + 2> eigenvalues(int axis, Closure const& gas) const {
        T const v = getMomentum(axis) / getDensity();
        return {v - gas.sound, v, v + gas.sound};
    }

    HelmholtzState flux(int axis, Closure const& gas) const {
        T const v = getMomentum(axis) / getDensity();
        HelmholtzState f;
        for (int d = 0; d < dimensions; ++d) {
            f[d] = v * getMomentum(d);
        }
        f[axis] += gas.pressure;
        f[dimensions] = getMomentum(axis);
        f.back() = v * (getEnergy() + gas.pressure);
        return f;
    }

    // HLL with both one-sided acoustic cones. A gamma-law Roe average
    // would be inconsistent with the tabulated adiabatic derivative.
    friend HelmholtzState solveRiemannProblem(HelmholtzState const& left,
        HelmholtzState const& right, int axis, Closure const& a, Closure const& b) {
        using std::max;
        using std::min;
        auto const l = left.eigenvalues(axis, a);
        auto const r = right.eigenvalues(axis, b);
        T const lo = min(T(0), min(l.lower(), r.lower()));
        T const hi = max(T(0), max(l.upper(), r.upper()));
        T const inverse = 1.0 / (hi - lo);
        T const wl = hi * inverse, wr = -lo * inverse, jump = lo * wl;
        auto const fl = left.flux(axis, a);
        auto const fr = right.flux(axis, b);
        HelmholtzState result;
        for (int f = 0; f < fieldCount(); ++f) {
            result[f] = wl * fl[f] + wr * fr[f] + jump * (right[f] - left[f]);
        }
        return result;
    }
};
