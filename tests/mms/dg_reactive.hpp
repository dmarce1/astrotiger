#pragma once

#include <algorithm>
#include <array>
#include <cstddef>
#include <stdexcept>

#include "physical_constants.hpp"
#include "burn.hpp"
#include "nuclear.hpp"
#include "valencia_coupled.hpp"

namespace manufactured::dg {

// Test adapter. Append D X_i to the five production Valencia fields. Keep
// the same mass transport speed and HLL bounds for the species equations.
struct Reactive {
    using Flux = std::array<double, 5 + nuclear::count>;
    using State = valencia::FluidState<Flux>;
    using Parameters = valencia::Parameters;

    template <int, int>
    struct Limiter {
        valencia::Statistics stats{};
        bool limited(std::size_t) const {
            return false;
        }
        bool prepare(auto&, Parameters const&) const {
            return true;
        }
        void finish(auto&, auto&, int, Parameters const& p, bool, fo_ccz4::Box const&) const {
            if (p.limiter || p.fixedMetric)
                throw std::logic_error("Reacting GR MMS requires unlimited dynamical spacetime");
        }
        template <class>
        static void subcells(auto&&...) {
            throw std::logic_error("Reacting GR MMS has no subcell model");
        }
    };

    static auto const& spacetime(State const& u) {
        return u.geometry;
    }
    static void project(State& u, Parameters const&) {
        fo_ccz4::project(u.geometry);
    }
    static double maxSpeed(State const& u, int axis, Parameters const& p) {
        return fo_ccz4::maxSpeed(u.geometry, axis, p.gravity);
    }

    static valencia::Conserved fluid(State const& u) {
        valencia::Conserved fields;
        std::copy_n(u.fluid.begin(), fields.size(), fields.begin());
        return fields;
    }

    static Flux flux(State const& u, valencia::Point const& gas, int d) {
        auto const f = gas.flux(u.geometry, fluid(u), d);
        Flux result;
        std::copy(f.begin(), f.end(), result.begin());
        double const speed = f[valencia::mass] / u.fluid[valencia::mass];
        for (std::size_t i = 5; i < result.size(); ++i)
            result[i] = speed * u.fluid[i];
        return result;
    }

    template <int D>
    static State rhs(State const& u, fo_ccz4::Gradient const& dg, Parameters const& p,
        std::array<Flux, D>& fluxes) {
        valencia::Point const gas(u.geometry, fluid(u), p.gamma);
        State rate{};
        rate.geometry = fo_ccz4::rhs(u.geometry, dg, p.gravity);
        valencia::addMatter(rate.geometry, gas, p.gravity);
        auto const local = valencia::sources(u.geometry, gas);
        std::copy(local.begin(), local.end(), rate.fluid.begin());
        for (int d = 0; d < D; ++d)
            fluxes[d] = flux(u, gas, d);

        double const mass = u.fluid[valencia::mass];
        double const rho = gas.primitive.rho;
        double const w = mass / (gas.volume * rho);
        nuclear::Fractions x, dx;
        for (std::size_t i = 0; i < x.size(); ++i)
            x[i] = u.fluid[5 + i] / mass;
        double const q = reaction(rho / 0.01, gas.primitive.pressure / (0.08 * rho), x, dx);
        for (std::size_t i = 0; i < x.size(); ++i)
            rate.fluid[5 + i] = gas.lapse * mass * dx[i] / w;

        // Isotropic heat release in the comoving frame, projected onto the
        // Eulerian normal and spatial basis on the evolving slice.
        constexpr double c = PhysicalConstants::speedOfLight<double>();
        double const heat = gas.lapse * mass * q / (c * c);
        rate.fluid[valencia::tau] += heat;
        for (int i = 0; i < 3; ++i)
            for (int j = 0; j < 3; ++j)
                rate.fluid[i] += heat * gas.metric.g[i][j] * gas.primitive.velocity[j] / gas.phi2;
        return rate;
    }

    struct Fluctuations {
        State left, right;
    };

    static Fluctuations fluctuations(
        State const& l, State const& r, int axis, Parameters const& p) {
        auto const jump = fo_ccz4::fluctuations(l.geometry, r.geometry, axis, p.gravity);
        Fluctuations result{};
        result.left.geometry = jump.left;
        result.right.geometry = jump.right;
        valencia::Point const pl(l.geometry, fluid(l), p.gamma);
        valencia::Point const pr(r.geometry, fluid(r), p.gamma);
        auto const fl = flux(l, pl, axis), fr = flux(r, pr, axis);
        auto const a = valencia::Coupled::bounds(l.geometry, pl, axis);
        auto const b = valencia::Coupled::bounds(r.geometry, pr, axis);
        auto const shared = valencia::hll(l.fluid, r.fluid, fl, fr,
            std::min(a.lower, b.lower), std::max(a.upper, b.upper));
        for (std::size_t i = 0; i < shared.size(); ++i) {
            result.left.fluid[i] = shared[i] - fl[i];
            result.right.fluid[i] = fr[i] - shared[i];
        }
        return result;
    }
};

}    // namespace manufactured::dg
