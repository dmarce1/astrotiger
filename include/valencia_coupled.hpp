// Conservative Valencia hydrodynamics and path-conservative FO-CCZ4.
#pragma once

#include <array>
#include <cmath>
#include <cstddef>
#include <stdexcept>
#include <utility>

#include "fo_ccz4.hpp"
#include "fo_ccz4_dg.hpp"
#include "valencia.hpp"
#include "valencia_frame_path.hpp"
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

    // Geometry-consistent LGL3 interior fluctuations for the dynamic
    // frozen-shift hybrid GRHD limiter. DG and shared exterior/mortar
    // fluxes, predictor, geometry and recovery policy are unchanged.
    template <class Rates, class Fluxes, class Derivative>
    static bool limitedVolume(std::array<State, 27> const &u, Rates &rate, Fluxes &flux,
        Parameters const &parameters, double inverseWidth, Derivative &&derivative) {
        // Scope to the configuration for which the defect is under study.
        // Other models, orders, fixed metrics, gauges and unlimited volumes
        // use the original methods.
        if (!parameters.hybrid || parameters.fixedMetric || !parameters.gravity.frozenShift) {
            return false;
        }
        namespace path = detail::framePath;
        using Space = DgNodal<double, 1, 3, Quadrature::gaussLobatto>;
        auto const eos = parameters.eos();
        auto const gas = [&]<std::size_t... P>(std::index_sequence<P...>) {
            return std::array<Point, sizeof...(P)>{Point(u[P].geometry, u[P].fluid, eos)...};
        }(std::make_index_sequence<27>{});

        for (int p = 0; p < 27; ++p) {
            auto const &g = u[p].geometry;
            // Exactly the same local spacetime RHS and matter coupling as
            // Coupling::rhs<D>. Do not replace its auxiliary derivatives.
            rate[p].geometry = fo_ccz4::rhs(g, derivative(p), parameters.gravity);
            addMatter(rate[p].geometry, gas[p], parameters.gravity);
            // Retain precisely the old local extrinsic-curvature work. Its
            // spatial derivative pieces are replaced by the integrated paths
            // below, not added a second time.
            auto curvature = g;
            for (int k = 0; k < 3; ++k) {
                curvature[fo_ccz4::A + k] = curvature[fo_ccz4::P + k] = 0;
                for (int i = 0; i < 3; ++i) {
                    curvature[fo_ccz4::B(k, i)] = 0;
                    for (int j = i; j < 3; ++j) {
                        curvature[fo_ccz4::D(k, i, j)] = 0;
                    }
                }
            }
            rate[p].fluid = sources(curvature, gas[p]);
            for (int d = 0; d < 3; ++d) {
                flux[p][d] = gas[p].flux(g, u[p].fluid, d);
            }
        }

        // Process one spatial ray at a time. Cache the physical Point only
        // once per node and compute the direction-dependent frames once per
        // ray node; reuse the production flux workspace.
        for (int d = 2, stride = 1; d >= 0; --d, stride *= 3) {
            for (int p = 0; p < 27; ++p) {
                if (p / stride % 3 != 0) {
                    continue;
                }
                auto left = path::local(u[p].geometry, gas[p], d);
                for (int i = 0, l = p; i < 2; ++i, l += stride) {
                    int const r = l + stride;
                    auto const right = path::local(u[r].geometry, gas[r], d);
                    auto const &fl = flux[l][d], &fr = flux[r][d];
                    double const a = 2.0 * inverseWidth / Space::weights[i];
                    double const b = 2.0 * inverseWidth / Space::weights[i + 1];
                    if (left.f == right.f) {
                        // Exact original HLL arithmetic when the physical
                        // frames coincide. All spatial path terms vanish.
                        auto const ls = bounds(u[l].geometry, gas[l], d);
                        auto const rs = bounds(u[r].geometry, gas[r], d);
                        detail::withHll(u[l].fluid, u[r].fluid, fl, fr,
                            std::min(ls.lower, rs.lower), std::max(ls.upper, rs.upper),
                            [&](std::size_t k, auto f) {
                                auto &dl = rate[l].fluid[k], &dr = rate[r].fluid[k];
                                dl = double(std::fma(-a, f - fl[k], dl));
                                dr = double(std::fma(-b, fr[k] - f, dr));
                            });
                    } else {
                        auto const face = path::commonFlux(u[l].fluid, u[r].fluid, gas[l], gas[r], left, right,
                            d, (i + 1) / 3.L);
                        for (int k = 0; k < 5; ++k) {
                            auto &dl = rate[l].fluid[k], &dr = rate[r].fluid[k];
                            dl = double(std::fma(static_cast<long double>(a),
                                face.leftSource[k] - (face.flux[k] - fl[k]), dl));
                            dr = double(std::fma(static_cast<long double>(b),
                                face.rightSource[k] - (fr[k] - face.flux[k]), dr));
                        }
                    }
                    left = right;
                }
            }
        }
        return true;
    }
};

template <int D, int N>
using Dg = fo_ccz4::Dg<D, N, Coupled>;

} // namespace valencia
