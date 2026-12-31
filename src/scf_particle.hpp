#pragma once

#include <algorithm>
#include <cmath>
#include <numbers>
#include <stdexcept>
#include <vector>

#include "physical_constants.hpp"
#include "scf.hpp"

namespace scf {

namespace detail {
    // Enclosed fraction of the cubic spline in octo_mesa2/src/grid_fmm.cpp.
    // The same force law must be used in the spherical fit and the 3-D virial.
    inline double splineMass(double u) {
        if (u >= 2)
            return 1;
        if (u <= 1)
            return u * u * u * (4. / 3 + u * u * (.5 * u - 1.2));
        double const v = 2 - u;
        return 1 - v * v * v * v * (1 - v * (.8 - v / 6));
    }

    struct RadialState {
        double h, mass;
    };

    template <class Slope>
    RadialState rk4(double x, RadialState s, double dx, Slope slope) {
        auto const step = [&](RadialState k, double d) {
            return RadialState{s.h + d * k.h, s.mass + d * k.mass};
        };
        auto const a = slope(x, s);
        auto const b = slope(x + .5 * dx, step(a, .5 * dx));
        auto const c = slope(x + .5 * dx, step(b, .5 * dx));
        auto const d = slope(x + dx, step(c, dx));
        return step({a.h + 2 * (b.h + c.h) + d.h, a.mass + 2 * (b.mass + c.mass) + d.mass}, dx / 6);
    }

    // Search downward for a positive root. In the inner solve this selects
    // the particle-dominated branch. Reject an unmatched endpoint.
    template <class Residual>
    double shoot(double upper, Residual f, char const* failure) {
        double hi = upper;
        if (!(f(hi) > 0))
            throw std::invalid_argument(failure);
        for (int i = 1; i <= 64; ++i) {
            double lo = upper * (1 - i / 64.);
            if (f(lo) <= 0) {
                for (int j = 0; j < 48; ++j) {
                    double const mid = .5 * (lo + hi);
                    if (f(mid) > 0)
                        hi = mid;
                    else
                        lo = mid;
                }
                double const root = .5 * (lo + hi);
                if (root > upper * 1.e-12 && std::abs(f(root)) < 1.e-8)
                    return root;
                break;
            }
            hi = lo;
        }
        throw std::invalid_argument(failure);
    }

    // Split OctoTiger's two matching conditions at the cut. Outside the
    // spline support only the TOTAL enclosed mass enters hydrostatic balance.
    // Work in units M*, R*, GM*/R*, with CGS thermodynamics in the table.
    template <class Density>
    RadialState fitParticle(double mass, double radius, double cut, double hEdge, double rhoEdge,
        double hCore, Density rho, std::vector<double>& seedCore) {
        constexpr double G = PhysicalConstants::gravitationalConstant<double>();
        double const unit = G * mass / radius;
        double const volume = 4 * std::numbers::pi * radius * radius * radius / mass;
        double const logCut = std::log(cut);
        if (!(unit > 0 && volume > 0 && std::isfinite(unit + volume + hEdge + hCore) &&
                logCut >= -40))
            throw std::invalid_argument("Invalid MESA particle scales");
        int const steps = std::max(512, int(std::ceil(-512 * logCut)));
        double const dt = -logCut / steps;
        auto const outer = [&](double enclosed) {
            RadialState s{hEdge / unit, enclosed};
            // dH/dln r = -G m/r. Stop at the surface or input radius.
            for (int i = 0; i < steps && s.h > 0; ++i)
                s = rk4(logCut + i * dt, s, dt, [&](double t, RadialState v) {
                    double const r = std::exp(t);
                    return RadialState{
                        -v.mass / r, v.h > 0 ? volume * r * r * r * rho(v.h * unit) : 0.};
                });
            return s.mass - 1;
        };
        double const enclosed = shoot(1., outer,
            "Cannot match the MESA envelope mass. Check mesaMass, radius units and core cut");

        // Inside use x=r/Rcut, y=1+(H-Hedge)/Hcore. The gas has density
        // rhoEdge*y^3. Shoot inward for zero gas mass at the regular center.
        double const a = unit / (cut * hCore), b = volume * cut * cut * cut * rhoEdge;
        constexpr int n = 1024;
        constexpr double dx = 1. / n;
        auto const advance = [&](int i, RadialState s, double step, double particle) {
            return rk4(i * dx, s, step, [&](double x, RadialState v) {
                double const g = x ? (v.mass + particle * splineMass(2 * x)) / (x * x) : 0.;
                return RadialState{-a * g, b * x * x * v.h * v.h * v.h};
            });
        };
        auto const center = [&](double particle) {
            RadialState s{1, enclosed - particle};
            for (int i = n; i > 1 && s.mass > 0; --i)
                s = advance(i, s, -dx, particle);
            // Finish at x=dx using m_g=O(x^3), y'(0)=0. This avoids
            // dividing a nonzero trial mass by zero during shooting.
            double const gas = b * s.h * s.h * s.h / 3;
            return RadialState{
                s.h + .5 * dx * dx * a * (gas + 32 * particle / 3), s.mass - gas * dx * dx * dx};
        };
        double const particle = shoot(
            enclosed, [&](double mp) { return -center(mp).mass; },
            "No positive softened particle matches this MESA core. Check the core cut and mass");
        double const y = center(particle).h;
        double const gas = b * y * y * y / 3;
        RadialState s{y - .5 * dx * dx * a * (gas + 32 * particle / 3), gas * dx * dx * dx};
        // Retain only a coarse radial seed from the verified solution.
        constexpr int bins = 64;
        seedCore.resize(bins + 1);
        seedCore[0] = 1;
        for (int i = 1; i < n; ++i) {
            s = advance(i, s, dx, particle);
            if ((i + 1) % (n / bins) == 0) {
                double const t = s.h / y;
                seedCore[(i + 1) / (n / bins)] = t * t * t;
            }
        }
        if (!(y > 1 && std::abs(s.h - 1) < 1.e-6 && std::abs(s.mass + particle - enclosed) < 1.e-6))
            throw std::invalid_argument("MESA particle failed the forward hydrostatic core check");
        return {hEdge + (y - 1) * hCore, particle};
    }
}    // namespace detail

}    // namespace scf
