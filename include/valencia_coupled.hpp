// Conservative Valencia hydrodynamics and path-conservative FO-CCZ4.
#pragma once

#include <array>
#include <cmath>
#include <cstddef>
#include <stdexcept>

#include "fo_ccz4.hpp"
#include "fo_ccz4_dg.hpp"
#include "valencia.hpp"
#include "valencia_limiter.hpp"

namespace valencia {

template <class Fluid, class Geometry = fo_ccz4::State>
struct FluidState {
    Geometry geometry;
    Fluid fluid;

    static constexpr std::size_t size() {
        return Geometry{}.size() + Fluid{}.size();
    }

    double &operator[](std::size_t f) {
        return f < geometry.size() ? geometry[f] : fluid[f - geometry.size()];
    }
    double const &operator[](std::size_t f) const {
        return f < geometry.size() ? geometry[f] : fluid[f - geometry.size()];
    }
};

using State = FluidState<Conserved>;

// Constant-mean-curvature FLRW data, optionally with a periodic perturbation.
State expandingGas(double x, double gamma, bool perturbed);

struct Parameters {
    fo_ccz4::Parameters gravity{};
    double gamma = 5.0 / 3;
    bool fixedMetric = false; // Cowling approximation for a prescribed stationary background
    bool limiter = true;
    double shockThreshold = 0.2;
    Atmosphere atmosphere{};
    bool hybrid = false;
    valencia::Eos eos() const {
        return {gamma, hybrid};
    }
    void validate() const;
};

// Uses FO-CCZ4's first-order metric and gauge fields for the geometric sources.
Conserved sources(fo_ccz4::State const &g, Point const &gas);
void addMatter(fo_ccz4::State &rate, Point const &gas, fo_ccz4::Parameters const &p);
fo_ccz4::Constraints constraints(fo_ccz4::State const &g, fo_ccz4::Gradient const &dg,
    Point const &gas);

// Both Valencia systems use the same spacetime evolution and DG hooks.
template <class Fields, class Options, class Gas>
struct Coupling {
    using State = FluidState<Fields>;
    using Parameters = Options;
    using Flux = Fields;
    using Point = Gas;
    template <int D, int N>
    using Limiter = detail::Limiter<D, N, Fields>;

    static detail::Bounds bounds(fo_ccz4::State const &g, Gas const &gas, int d) {
        if constexpr (requires { gas.eigenvalues(g, d); }) {
            auto const waves = gas.eigenvalues(g, d);
            return {waves.lower(), waves.upper()};
        } else {
            // The light-speed GRMHD cleaning modes enclose the fast modes.
            if (d < 0 || d >= 3) {
                throw std::invalid_argument("GRMHD flux axis must be 0, 1 or 2");
            }
            double const inverse = gas.metric.inv[d][d];
            double const c = detail::wideSpeeds(gas.lapse, gas.phi2, inverse)
                ? double(gas.lapse * std::sqrt(static_cast<long double>(gas.phi2) * inverse))
                : gas.lapse * std::sqrt(gas.phi2 * inverse);
            double const shift = g[fo_ccz4::beta + d];
            return {-shift - c, -shift + c};
        }
    }

    static fo_ccz4::State const &spacetime(State const &u) {
        return u.geometry;
    }
    static void project(State &u, Parameters const &p) {
        if (!p.fixedMetric) {
            fo_ccz4::project(u.geometry);
        }
    }

    // Sample the prescribed equilibrium with exactly the initialization
    // projection and floors. These changes are not an evolution budget.
    static void projectEquilibrium(State &u, Parameters const &p) {
        project(u, p);
        if (p.atmosphere.enabled()) {
            applyAtmosphere(u.geometry, u.fluid, p.eos(), p.atmosphere);
        }
    }

    static double maxSpeed(State const &u, int axis, Parameters const &p) {
        // The FO-CCZ4 bound includes the light cone. For 1 < gamma <= 2
        // this bounds all fluid speeds too, without another pressure solve.
        return fo_ccz4::maxSpeed(u.geometry, axis, p.gravity);
    }

    // Return local terms only. The DG operator differentiates the actual
    // densitized flux polynomial, including the gauge and volume factors.
    template <int D>
    static State rhs(State const &u, fo_ccz4::Gradient const &dg, Parameters const &p,
        std::array<Flux, D> &flux, detail::Bounds *speeds = nullptr) {
        Point const gas(u.geometry, u.fluid, p.eos());
        State rate{};
        if (!p.fixedMetric) {
            rate.geometry = fo_ccz4::rhs(u.geometry, dg, p.gravity);
            addMatter(rate.geometry, gas, p.gravity);
        }
        if constexpr (D == 0) {
            return rate; // spacetime-only predictor in a troubled cell
        } else if constexpr (requires { p.damping; }) {
            rate.fluid = sources(u.geometry, gas, p.damping);
        } else {
            rate.fluid = sources(u.geometry, gas);
        }
        for (int d = 0; d < D; ++d) {
            flux[d] = gas.flux(u.geometry, u.fluid, d);
            if (speeds) {
                speeds[d] = bounds(u.geometry, gas, d);
            }
        }
        return rate;
    }

    struct Fluctuations {
        State left, right;
    };
};

struct Coupled : Coupling<Conserved, Parameters, Point> {
    static Fluctuations fluctuations(State const &l, State const &r, int axis, Parameters const &p);
};

template <int D, int N>
using Dg = fo_ccz4::Dg<D, N, Coupled>;

} // namespace valencia
