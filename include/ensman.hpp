// Planar and spherical finite-volume data for Ensman (1994), ApJ 424, §§4–5,
// and the Gaussian light bulb. All dimensional quantities are CGS.
#pragma once

#include <algorithm>
#include <cassert>
#include <cmath>
#include <numbers>

#include "constants.hpp"
#include "dg/dg_matrices.hpp"
#include "util.hpp"

namespace problems::ensman {

enum class Case { heating, cooling, subcritical, supercritical, blast, equilibrium };

// Internal gas energy and radiation energy per volume, physical flux F (not F/c),
// and continuous power per volume. The light bulb uses c = 1 throughout.
struct Initial {
    double rho, velocity, heat, energy, flux, source;
};

// Fully ionized hydrogen. The mean particle mass is μ m_H, using the
// hydrogen mass adopted by Octo-Tiger instead of the atomic mass unit.
inline constexpr double kHydrogenMass = 1.6733e-24;
inline constexpr double kMu = 0.5;
inline constexpr double kGamma = 5.0 / 3.0;
inline constexpr double kSphereDensity = 3e-11;
inline constexpr double kSphereChi = 1.19e-11;                 // cm^-1
inline constexpr double kAbsorption = 3.115e-10 / 7.78e-10;    // cm^2/g in shocks and blast

// Full planar width (centered at zero) or outermost radius.
inline constexpr double length(Case problem) {
    switch (problem) {
    case Case::heating:
    case Case::cooling:
        return 2.5e14;
    case Case::subcritical:
    case Case::supercritical:
        return 7e10;
    case Case::blast:
        return 1e13;
    case Case::equilibrium:
        return 1.0;
    }
    return 0;
}

namespace detail {

    using std::numbers::pi;

    // Enclosed fraction of a 3-D exp(-s^2) Gaussian. Expand at the origin
    // where the two terms of order s cancel.
    inline double enclosed(double s) {
        if (s < 0.01) {
            double const z = s * s;
            return 4 * std::numbers::inv_sqrtpi * s * z *
                (1.0 / 3 - z * (1.0 / 5 - z * (1.0 / 14 - z / 54)));
        }
        return std::erf(s) - 2 * std::numbers::inv_sqrtpi * s * std::exp(-s * s);
    }

    inline double gaussianShell(double a, double b) {
        if (a < 1) {
            return enclosed(b) - enclosed(a);
        }
        // Difference the tails directly so the outer shells retain their heat.
        auto const tail = [](double s) {
            return std::erfc(s) + 2 * std::numbers::inv_sqrtpi * s * std::exp(-s * s);
        };
        return tail(a) - tail(b);
    }

    // Integrate in 4πr²dr, splitting at the material surface or core edge.
    inline Initial average(double lo, double hi, double cut, auto const& sample) {
        using Rule = dg_detail::Rule<4, Quadrature::gaussLegendre>;
        Initial result{};
        double const radialVolume = (hi - lo) * (hi * hi + hi * lo + lo * lo) / 3;
        auto const integrate = [&](double a, double b) {
            double const half = 0.5 * (b - a);
            for (int q = 0; q < 4; ++q) {
                double const r = a + half * (1 + double(Rule::nodes[q]));
                double const w = half * double(Rule::weights[q]) * r * r / radialVolume;
                auto const u = sample(r);
                result.rho += w * u.rho;
                result.heat += w * u.heat;
                result.energy += w * u.energy;
                result.flux += w * u.flux;
            }
        };
        if (lo < cut && cut < hi) {
            integrate(lo, cut);
            integrate(cut, hi);
        } else {
            integrate(lo, hi);
        }
        return result;
    }

    // Octo-Tiger hpxr2c_radiation, test_problems/radiation/hydro_benchmarks.hpp.
    // The blast starts in LTE before the one-time Gaussian gas-energy deposit.
    inline Initial blast(double r, Constants const& cgs, double cv) {
        constexpr double core = 1e12, outer = length(Case::blast), density = 1e-6;
        constexpr double power = 1e34 / (4 * pi);
        double const radius = std::max(r, core);
        double const rho = density * ipow(core / radius, 7);
        double const flux = power * r / ipow(radius, 3);
        double const scale = 3 * kAbsorption * density * power / (8 * cgs.c * core);
        double energy =
            power / (cgs.c * sqr(outer)) + scale * (ipow(core / radius, 8) - ipow(core / outer, 8));
        if (r < core) {
            energy += 4 * scale * (1 - sqr(r / core));
        }
        energy = std::max(energy, (1 + 1e-12) * flux / cgs.c);
        double const temperature = std::sqrt(std::sqrt(energy / cgs.aR));
        return {rho, 0, rho * cv * temperature, energy, flux, 0};
    }

}    // namespace detail

// i = n supplies the right shock reservoir or the next equilibrium shell.
inline Initial initial(Case problem, int i, int n) {
    assert(n > 0 && i >= 0 && i <= n);
    using std::numbers::pi;
    double const dx = length(problem) / n;
    double const lo = i * dx, hi = (i + 1) * dx;
    double const volume = (4 * pi / 3) * dx * (hi * hi + hi * lo + lo * lo);
    if (problem == Case::equilibrium) {
        // Gaussian source with its Eddington diffusion-limit reference
        // (Octo-Tiger hpxr2c_radiation, test_problems/radiation/profiles.hpp).
        constexpr double width = 0.2, luminosity = 0.01, chi = 5;
        auto state = detail::average(lo, hi, 0, [](double r) {
            double const s = r / width;
            double const energy = 1 + 3 * chi * luminosity * std::erf(s) / (4 * pi * r);
            double const flux = luminosity * detail::enclosed(s) / (4 * pi * r * r);
            return Initial{1, 0, 1, energy, flux, 0};
        });
        state.source = luminosity * detail::gaussianShell(lo / width, hi / width) / volume;
        return state;
    }

    auto const cgs = getCgsConstants();
    double const cv = cgs.kB / (kMu * kHydrogenMass * (kGamma - 1));
    if (problem == Case::subcritical || problem == Case::supercritical) {
        // Exact cell average of the fourth power of the 85 K to 10 K ramp.
        constexpr double rho = 7.78e-10;
        double const v = problem == Case::subcritical ? -6e5 : -2e6;
        double const t = i == n ? 10 : 85 - 75 * (i + 0.5) / n;
        double const d = i == n ? 0 : 37.5 / n;
        double const energy = cgs.aR * (ipow(t, 4) + 2 * sqr(t * d) + ipow(d, 4) / 5);
        return {rho, v, rho * cv * t, energy, (4.0 / 3) * v * energy, 0};
    }

    if (problem == Case::blast) {
        constexpr double core = 1e12;
        auto state =
            detail::average(lo, hi, core, [&](double r) { return detail::blast(r, cgs, cv); });
        state.heat += 1e47 * detail::gaussianShell(lo / core, hi / core) /
            (volume * detail::enclosed(length(problem) / core));
        return state;
    }

    // Octo-Tiger m1radiation, src/test_problems/radiation/static.cpp.
    // A uniform emitter fills the first shell. Outside the material sphere
    // the excess above the streaming energy falls as r^-4.
    constexpr double radius = 2e14;
    bool const heating = problem == Case::heating;
    double const power = (heating ? 3.16e36 : 1e38) / (4 * pi);
    double const edge = power / (cgs.c * sqr(radius));
    double const surface = heating ? cgs.aR * ipow(800.0, 4) : std::numbers::sqrt3 * edge;
    auto state = detail::average(lo, hi, radius, [&](double r) {
        double const flux = power * r / ipow(std::max(r, dx), 3);
        if (r > radius) {
            double const z = sqr(radius / r);
            return Initial{
                1e-10 * kSphereDensity, 0, 0, z * (edge + (surface - edge) * z), flux, 0};
        }
        double const potential = r < dx ? (1.5 - 0.5 * sqr(r / dx)) / dx : 1 / r;
        double const energy = surface + 3 * kSphereChi * power / cgs.c * (potential - 1 / radius);
        return Initial{kSphereDensity, 0, 0, energy, flux, 0};
    });
    state.heat = state.rho * cv * std::sqrt(std::sqrt(state.energy / cgs.aR));
    state.source = heating && i == 0 ? 1e38 / volume : 0;
    return state;
}

}    // namespace problems::ensman
