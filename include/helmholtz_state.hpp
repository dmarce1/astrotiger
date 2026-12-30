// Newtonian Euler equations with a Helmholtz EOS.
#pragma once

#include <algorithm>
#include <array>
#include <cfenv>
#include <cmath>
#include <cstddef>
#include <experimental/simd>
#include <span>
#include <stdexcept>
#include <string>
#include <vector>

#include "eigenvalues.hpp"
#ifdef OCTOII_REACTIVE_HYDRO
#include "nuclear_hydro.hpp"
#endif
#include "options.hpp"
#include "primitive_jumps.hpp"
#include "stellar_composition.hpp"

namespace stellar_eos {

// Inputs and outputs in hydro code units, except for temperature (K).
struct Thermal {
    double pressure;
    double sound;
    double energy;    // Specific internal energy, excluding bulk kinetic energy.
    double temperature;
    double molecularWeight;    // Mass per particle in u, including free electrons
    double h2Fraction, hdFraction, d2Fraction;    // Fractions of H + D nuclei
    double hMinusFraction, h2PlusFraction, h3PlusFraction;
    double dMinusFraction, hdPlusFraction, d2PlusFraction;
    double h2dPlusFraction, hd2PlusFraction, d3PlusFraction;
    double hehPlusFraction, hedPlusFraction;    // One H or D nucleus each, divided by total H+D
    double lihFraction, lidFraction, lihPlusFraction, lidPlusFraction;
    double coFraction, ohFraction, h2oFraction;    // Fractions of all oxygen nuclei
    double odFraction, hdoFraction, d2oFraction;    // Same oxygen denominator
    double coPlusFraction, ohPlusFraction, h2oPlusFraction, h3oPlusFraction;
    double odPlusFraction, hdoPlusFraction, d2oPlusFraction;
    double h2doPlusFraction, hd2oPlusFraction, d3oPlusFraction;
    double hcoPlusFraction, dcoPlusFraction, hocPlusFraction, docPlusFraction;    // Per oxygen nucleus
    double chFraction, cdFraction, chPlusFraction, cdPlusFraction;    // Per carbon nucleus
    double ch2Fraction, chdFraction, cd2Fraction, ch2PlusFraction, chdPlusFraction, cd2PlusFraction;
};

// A zero result marks an inadmissible trial state for the RK retry and limiter.
Thermal fromEnergy(double rho, double energy, chemistry::Plasma<double> plasma = fixedPlasma());
Thermal fromPressure(double rho, double pressure, chemistry::Plasma<double> plasma = fixedPlasma());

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
        // Distinguish local Saha (-1) from local full ionization (0) using
        // a field also checked by older readers. Fixed mixtures use Abar > 0.
        require("helmholtz_abar", h.localSaha ? -1.0 : h.localPlasma() ? 0.0 : h.abar);
        double chargeTag = h.sahaMixture.empty() && !h.localPlasma() ? h.zbar : 0.0;
#ifdef OCTOII_REACTIVE_HYDRO
        auto const& burn = getOptions().burn;
        if (burn.hydro) {
            chargeTag = -2;    // Reject a passive restart of a reacting checkpoint.
            require((std::string("burn_") + nuclear::hydroNetwork()).c_str(), 1);
            require("burn_time_unit", burn.timeUnit);
            require("burn_max_energy_fraction", burn.maxEnergyFraction);
        }
#endif
        // Pooled and isotope-resolved Saha use -3 and -4, or -5 and -6
        // with hydrogen ions. Older readers also reject model changes.
        if (h.sahaH2)
            chargeTag = (h.sahaDeuterium ? -4.0 : -3.0) - (h.sahaHydrogenIons ? 2 : 0);
        if (h.sahaDeuteriumIons)
            chargeTag = -7;
        // -8 through -10 distinguish the hydrides with neither, H only or both ion sets.
        if (h.sahaHeliumHydrides)
            chargeTag = -8 - int(h.sahaHydrogenIons) - int(h.sahaDeuteriumIons);
        // -11 through -16 encode the same three ion choices, with or without He hydrides.
        if (h.sahaLithiumHydrides)
            chargeTag = -11 - int(h.sahaHydrogenIons) - int(h.sahaDeuteriumIons) -
                3 * int(h.sahaHeliumHydrides);
        if (h.sahaOxygenMolecules)
            chargeTag -= 16;    // Preserve every earlier model tag when disabled.
        if (h.sahaDeuteratedOxygen)
            chargeTag -= 16;    // Separate D-bearing oxygen models from both earlier ranges.
        if (h.sahaOxygenIons)
            chargeTag -= 32;    // Include both choices of deuterated oxygen.
        if (h.sahaDeuteratedOxygenIons)
            chargeTag -= 64;    // Both earlier oxygen extensions are required.
        if (h.sahaFormylIons)
            chargeTag -= 128;    // Reserve all previous oxygen tags.
        if (h.sahaIsoformylIons)
            chargeTag -= 256;    // Formyl ions must also be enabled.
        if (h.sahaCarbonHydrides)
            chargeTag -= 512;    // Independent of the oxygen channels.
        if (h.sahaMethylene)
            chargeTag -= 1024;
        require("helmholtz_zbar", chargeTag);
        if (!h.sahaMixture.empty()) {
            require("helmholtz_saha_count", int(h.sahaMixture.size()));
            for (size_t i = 0; i < h.sahaMixture.size(); ++i) {
                auto const key = "helmholtz_saha_" + std::to_string(i);
                auto const& n = h.sahaMixture[i];
                require((key + "_X").c_str(), n.fraction);
                require((key + "_A").c_str(), n.mass);
                require((key + "_Z").c_str(), n.charge);
            }
        }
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

    // Silo reports a cell-mean diagnostic. Use the same conserved state
    // and partial densities as the hydro admissibility check.
    stellar_eos::Thermal equilibriumGas(std::span<double const> partial, size_t cell) const {
        auto const samples = stellar_eos::projectPlasma<double, 1>([&](size_t s) {
            return std::array{partial[s * getDensity()[0].size() + cell]};
        });
        HelmholtzState<double, dimensions> mean;
        for (int f = 0; f < fieldCount(); ++f)
            mean[f] = (*this)[f][0][cell];
        auto const gas = stellar_eos::fromEnergy(mean.getDensity(), mean.specificEnergy(), samples[0]);
        if (!(gas.molecularWeight > 0))
            throw std::domain_error("Cannot recover cell-mean Saha molecular weight");
        return gas;
    }

    using PrimitiveJumps = NewtonianPrimitiveJumps<HelmholtzState, T, dimensions>;

    static HelmholtzState fromPrimitive(
        double rho, std::array<double, dimensions> const& velocity, double pressure,
        chemistry::Plasma<double> plasma = stellar_eos::fixedPlasma()) {
        auto const gas = stellar_eos::fromPressure(rho, pressure, plasma);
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

    using Plasma = chemistry::Plasma<T>;

    T specificEnergy() const {
        // An off-table trial density can overflow the kinetic subtraction.
        // Let those lanes fail recovery even when the driver traps overflow.
        std::fenv_t env;
        std::feholdexcept(&env);
        // GCC can move the divisions past fesetenv even with strict math.
        // Read the state and materialize the result while traps are masked.
        auto const* volatile input = this;
        auto const& state = *input;
        T const density = state.getDensity();
        T internal = state.getEnergy();
        for (int d = 0; d < dimensions; ++d) {
            internal -= 0.5 * state[d] * (state[d] / density);
        }
        T const e = internal / density;
        [[maybe_unused]] T const volatile evaluated = e;
        std::fesetenv(&env);
        return e;
    }

    Closure recover(Plasma const& plasma = stellar_eos::fixedPlasma<T>()) const {
        T const e = specificEnergy();
        if constexpr (std::experimental::is_simd_v<T>) {
            Closure result;
            for (size_t i = 0; i < T::size(); ++i) {
                auto const count = plasma.elements.size() / T::size();
                auto const gas = stellar_eos::fromEnergy(getDensity()[i], e[i],
                    {plasma.abar[i], plasma.zbar[i], plasma.elements.subspan(i * count, count)});
                result.pressure[i] = gas.pressure;
                result.sound[i] = gas.sound;
            }
            return result;
        } else {
            auto const gas = stellar_eos::fromEnergy(getDensity(), e, plasma);
            return {gas.pressure, gas.sound};
        }
    }

    auto realizable(Plasma const& plasma = stellar_eos::fixedPlasma<T>()) const {
        return recover(plasma).pressure > 0;
    }
    bool sanityCheck(Plasma const& plasma = stellar_eos::fixedPlasma<T>()) const {
        return std::experimental::all_of(realizable(plasma));
    }

    Closure close(Plasma const& plasma = stellar_eos::fixedPlasma<T>()) const {
        auto const gas = recover(plasma);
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
        return fluxWithVelocity(axis, gas, getMomentum(axis) / getDensity());
    }

private:
    HelmholtzState fluxWithVelocity(int axis, Closure const& gas, T const& v) const {
        using std::fma;
        HelmholtzState f;
        // The normal momentum flux adds two nonnegative contributions.
        for (int d = 0; d < dimensions; ++d) {
            f[d] = d == axis ? fma(v, getMomentum(d), gas.pressure) : v * getMomentum(d);
        }
        f[dimensions] = getMomentum(axis);
        f.back() = v * (getEnergy() + gas.pressure);
        return f;
    }

public:
    // HLLC with Davis's two-sided acoustic estimates. The contact and star
    // fluxes follow from the jump conditions and need no gamma-law Roe state.
    friend HelmholtzState solveRiemannProblem(HelmholtzState const& left,
        HelmholtzState const& right, int axis, Closure const& a, Closure const& b) {
        using std::isfinite;
        using std::max;
        using std::min;
        using std::experimental::all_of;
        using std::experimental::any_of;
        using std::experimental::where;
        auto const l = left.eigenvalues(axis, a);
        auto const r = right.eigenvalues(axis, b);
        T const& vl = l[1];
        T const& vr = r[1];
        T const lo = min(l.lower(), r.lower());
        T const hi = max(l.upper(), r.upper());
        if (all_of(lo >= 0)) {
            return left.fluxWithVelocity(axis, a, vl);
        }
        if (all_of(hi <= 0)) {
            return right.fluxWithVelocity(axis, b, vr);
        }

        T const ql = left.getDensity() * (vl - lo);
        T const qr = right.getDensity() * (hi - vr);
        auto const inside = lo < 0 && hi > 0;
        auto const contact = inside && ql > 0 && qr > 0;
        T denominator = ql + qr;
        where(!contact, denominator) = 1;
        // Form the speed relative to the side with larger mass flux, then
        // compute the pressure on the other side to limit cancellation.
        T base = vl, correction = qr * (vr - vl);
        where(ql < qr, base) = vr;
        where(ql < qr, correction) = ql * (vl - vr);
        T speed = base + ((a.pressure - b.pressure) + correction) / denominator;
        auto const ordered = contact && lo < speed && speed < hi;
        where(!ordered, speed) = 0;
        T pressure = b.pressure + qr * (speed - vr);
        where(ql < qr, pressure) = a.pressure + ql * (vl - speed);
        auto const star = ordered && pressure > 0 && isfinite(pressure);
        where(!star, pressure) = 0;
        where(!star, speed) = 0;

        auto const useRight = hi <= 0 || speed < 0;
        T outer = lo;
        where(useRight, outer) = hi;
        denominator = outer - speed;
        where(!star, denominator) = 1;
        T const inverse = 1.0 / denominator;
        T const weight = outer * inverse;
        T const pressureFlux = weight * pressure;
        T const stateWeight = speed * weight, fluxWeight = speed * inverse;
        auto const fl = left.fluxWithVelocity(axis, a, vl);
        auto const fr = right.fluxWithVelocity(axis, b, vr);
        HelmholtzState result;
        for (int f = 0; f < fieldCount(); ++f) {
            T u = left[f];
            where(useRight, u) = right[f];
            result[f] = fl[f];
            where(useRight, result[f]) = fr[f];
            T flux = stateWeight * u - fluxWeight * result[f];
            if (f == axis) {
                flux += pressureFlux;
            } else if (f == dimensions + 1) {
                flux += speed * pressureFlux;
            }
            where(star, result[f]) = flux;
        }

        // Only the lanes with a failed intermediate state need two-wave HLL.
        auto const fallback = inside && !star;
        if (any_of(fallback)) {
            T lower(0), upper(1);
            where(fallback, lower) = lo;
            where(fallback, upper) = hi;
            T const invWidth = 1.0 / (upper - lower);
            T const wl = upper * invWidth, wr = -lower * invWidth, jump = lower * wl;
            for (int f = 0; f < fieldCount(); ++f) {
                where(fallback, result[f]) = wl * fl[f] + wr * fr[f] + jump * (right[f] - left[f]);
            }
        }
        return result;
    }
};
