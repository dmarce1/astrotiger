// Harmonic first post-Minkowskian gravity coupled to gamma-law Valencia GRHD.
#pragma once

#include <array>
#include <cstddef>

#include "linear_gr.hpp"
#include "valencia_coupled.hpp"

namespace linear_gr::hydro {

using State = valencia::FluidState<valencia::Conserved, linear_gr::State>;
static_assert(sizeof(State) == 55 * sizeof(double));

struct Parameters {
    double gamma = 5.0 / 3;
    bool fixedMetric = false; // stationary background, ignore pi in the gas sources
    bool limiter = true;
    double shockThreshold = 0.2;
    valencia::Atmosphere atmosphere{};
    Tensor background{}; // optional constant, covariant reference stress for periodic perturbations
    void validate() const;
};

// Temporary input to Valencia, with physical spatial metric and phi = 1.
// Never evolve or project this as a conformal FO-CCZ4 state.
fo_ccz4::State slice(linear_gr::State const &u, bool stationary = false);
State fromPrimitive(linear_gr::State const &u, valencia::Primitive const &v, double gamma);
Tensor stress(fo_ccz4::State const &g, valencia::Point const &gas);
Tensor source(fo_ccz4::State const &g, valencia::Point const &gas, Parameters const &p);

// Compensated periodic density mode on the unit interval.
Tensor periodicBackground(double gamma, double density = 1.e-3);
State periodicGas(double x, double gamma, double density = 1.e-3);

struct Coupled {
    using State = hydro::State;
    using Parameters = hydro::Parameters;
    using Flux = valencia::Conserved;
    static constexpr int firstDerivative = Tensor{}.size(), firstFaceField = firstDerivative;

    struct MetricOnly {
        fo_ccz4::State operator()(linear_gr::State const &u) const;
    };
    template <int D, int N>
    using Limiter = valencia::detail::Limiter<D, N, Flux, MetricOnly>;

    static linear_gr::State const &spacetime(State const &u) {
        return u.geometry;
    }
    static void project(State &, Parameters const &) {}
    static double maxSpeed(State const &u, int axis, Parameters const &p);

    // As in the FO-CCZ4 driver, D=0 predicts geometry over frozen subcell gas.
    template <int D>
    static State rhs(State const &u, Gradient const &du, Parameters const &p,
        std::array<Flux, D> &flux, valencia::detail::Bounds *speeds = nullptr) {
        auto const g = D == 0 ? MetricOnly{}(u.geometry) : slice(u.geometry, p.fixedMetric);
        valencia::Point const gas(g, u.fluid, p.gamma);
        State rate{};
        if (!p.fixedMetric) {
            rate.geometry = linear_gr::rhs(u.geometry, du, source(g, gas, p));
        }
        if constexpr (D > 0) {
            rate.fluid = valencia::sources(g, gas);
            for (int d = 0; d < D; ++d) {
                flux[d] = gas.flux(g, u.fluid, d);
                if (speeds) {
                    speeds[d] = valencia::Coupled::bounds(g, gas, d);
                }
            }
        }
        return rate;
    }

    struct Fluctuations {
        State left, right;
    };
    static Fluctuations fluctuations(State const &l, State const &r, int axis, Parameters const &p);
};

template <int D, int N>
using Dg = fo_ccz4::Dg<D, N, Coupled>;

}    // namespace linear_gr::hydro
