// Conservative Valencia hydrodynamics and path-conservative FO-CCZ4.
#pragma once

#include <array>
#include <cstddef>

#include "fo_ccz4.hpp"
#include "fo_ccz4_dg.hpp"
#include "valencia.hpp"

namespace valencia {

template <class Fluid>
struct FluidState {
    fo_ccz4::State geometry;
    Fluid fluid;

    static constexpr std::size_t size() {
        return fo_ccz4::State{}.size() + Fluid{}.size();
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

    static fo_ccz4::State const &spacetime(State const &u) {
        return u.geometry;
    }
    static void project(State &u, Parameters const &p) {
        if (!p.fixedMetric) {
            fo_ccz4::project(u.geometry);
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
        std::array<Flux, D> &flux) {
        Point const gas(u.geometry, u.fluid, p.gamma);
        State rate{};
        if (!p.fixedMetric) {
            rate.geometry = fo_ccz4::rhs(u.geometry, dg, p.gravity);
            addMatter(rate.geometry, gas, p.gravity);
        }
        if constexpr (requires { p.damping; }) {
            rate.fluid = sources(u.geometry, gas, p.damping);
        } else {
            rate.fluid = sources(u.geometry, gas);
        }
        for (int d = 0; d < D; ++d) {
            flux[d] = gas.flux(u.geometry, u.fluid, d);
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
