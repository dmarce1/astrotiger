#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <type_traits>
#include <utility>

#include "grmhd_coupled.hpp"
#include "relativistic_transfer.hpp"

namespace amr::relativistic {

struct Vacuum {
    using State = valencia::FluidState<std::array<double, 0>>;
    using Parameters = valencia::Parameters;
    using Flux = std::array<double, 0>;
    template <int, int>
    struct Limiter {};
    static auto const &spacetime(State const &u) { return u.geometry; }
    template <int D>
    static State rhs(State const &u, fo_ccz4::Gradient const &du, Parameters const &p,
        std::array<Flux, D> &) {
        return {p.fixedMetric ? fo_ccz4::State{} : fo_ccz4::rhs(u.geometry, du, p.gravity), {}};
    }
};

// A failed BSk24 recovery need not invalidate an independent spacetime
// polynomial. Keep the original coupled fallback for other systems.
template <class Model>
bool separateGeometry(typename Model::Parameters const &p) {
    if constexpr (std::is_same_v<Model, valencia::Coupled>) return p.hybrid && !p.fixedMetric;
    else return false;
}

template <int D, class Model, int N>
class Faces {
    using State = typename Model::State;
    using Flux = typename Model::Flux;
    using Space = typename Transfer<N>::Space;
    using Time = DgNodal<double, 1, N, Quadrature::gaussLegendre>;
    static constexpr bool matter = !Flux{}.empty();
    static constexpr int nodes = kSquareSize<D - 1, N>;
    using Element = std::array<State, nodes * N>;
    typename Model::Parameters const &params_;

    // left/right are strong-form corrections. On the coarse side of
    // a mortar return the signed numerical flux instead. The correct
    // physical flux to subtract is the one differentiated in the volume.
    struct Pair { State left, right; };
    Pair solve(State const &left, State const &right, int d, int coarse, bool *troubled,
        State const *donor = nullptr) const {
        Pair result{};
        if (!params_.fixedMetric) {
            auto const f = fo_ccz4::fluctuations(left.geometry, right.geometry, d, params_.gravity);
            result.left.geometry = f.left;
            result.right.geometry = f.right;
        }
        if constexpr (matter) {
            // Recovery, speeds and both fluxes must use the donor's own metric.
            auto const &l = donor && coarse < 0 ? *donor : left;
            auto const &r = donor && coarse > 0 ? *donor : right;
            typename Model::Point const x(l.geometry, l.fluid, params_.eos());
            typename Model::Point const y(r.geometry, r.fluid, params_.eos());
            if (troubled) {
                auto jump = [&](double a, double b) {
                    return std::abs(a - b) > params_.shockThreshold * std::max(a, b);
                };
                *troubled |= jump(x.primitive.pressure, y.primitive.pressure)
                    || jump(l.fluid[valencia::mass], r.fluid[valencia::mass])
                    || jump(l.fluid[valencia::tau], r.fluid[valencia::tau]);
            }
            auto const a = Model::bounds(l.geometry, x, d), b = Model::bounds(r.geometry, y, d);
            auto const fl = x.flux(l.geometry, l.fluid, d), fr = y.flux(r.geometry, r.fluid, d);
            valencia::detail::withHll(l.fluid, r.fluid, fl, fr,
                std::min(a.lower, b.lower), std::max(a.upper, b.upper),
                [&](std::size_t i, auto f) {
                    result.left.fluid[i] = double(coarse < 0 ? f : f - fl[i]);
                    result.right.fluid[i] = double(coarse > 0 ? -f : fr[i] - f);
                });
        }
        return result;
    }

    // Evaluate on one fine subface. If interpolation at a stellar
    // surface leaves the admissible set, use a donor trace at that
    // quadrature point. The *same* Riemann solve still serves both sides.
    State interpolate(auto const &trace, auto const &row, State const *&donor) const {
        int const anchor = int(std::max_element(row.begin(), row.end()) - row.begin());
        auto const &base = trace(anchor);
        auto u = base;
        for (int i = 0; i < nodes; ++i) {
            if (i == anchor || row[i] == 0) continue;
            auto const &other = trace(i);
            for (std::size_t f = 0; f < State::size(); ++f)
                u[f] += row[i] * (other[f] - base[f]);
        }
        if constexpr (matter) {
            if (!valencia::admissible(u.geometry, u.fluid, params_.eos())) {
                // Empty matter checks the interpolated metric, lapse and volume
                // through the normal Valencia frame construction.
                if (!separateGeometry<Model>(params_) ||
                    !valencia::admissible(u.geometry, valencia::Conserved{}, params_.eos())) return base;
                donor = &base;
            }
        }
        return u;
    }

    static void add(State &u, State const &jump, double scale) {
        for (std::size_t f = fo_ccz4::firstPde; f < State::size(); ++f)
            u[f] -= scale * jump[f];
    }

public:
    explicit Faces(typename Model::Parameters const &params) : params_(params) {}

    static int node(int d, int sign, int i) {
        return dgLobattoFaceIndex<D, N - 1>(dg::toFace(d, sign), i);
    }

    // Traces are ordered by tangential node then Gauss time. References
    // are stationary element polynomials, present on both sides or neither.
    bool apply(int d, int half, double dt, double hl, double hr,
        Element const &l, Element const &r, Element *left, Element *right,
        Element const *el, Element const *er) const {
        int const coarse = half < 0 ? 0 : hl < hr ? -1 : 1;
        auto const &maps = Transfer<N>::template mortar<D>;
        bool troubled = false;
        auto trace = [&](int i, int t, bool ref) {
            auto *flag = params_.limiter && !ref && !t ? &troubled : nullptr;
            auto low = [&](int j) -> State const & { return ref ? (*el)[node(d, 1, j)] : l[j * N + t]; };
            auto high = [&](int j) -> State const & { return ref ? (*er)[node(d, -1, j)] : r[j * N + t]; };
            if (!coarse) return solve(low(i), high(i), d, 0, flag);
            State const *donor = nullptr;
            auto const &row = maps[half][i].interpolate;
            if (coarse < 0) {
                auto const u = interpolate(low, row, donor);
                return solve(u, high(i), d, coarse, flag, donor);
            }
            auto const u = interpolate(high, row, donor);
            return solve(low(i), u, d, coarse, flag, donor);
        };
        // Sum_i R_ji (F*_i - F_c,j). The row sums over all subfaces
        // equal one. Projecting F(Pu) here would break conservation.
        std::array<Flux, nodes> physical, eqFlux;
        std::array<Pair, nodes> steady;
        if (el)
            for (int i = 0; i < nodes; ++i) steady[i] = trace(i, 0, true);
        for (int t = 0; t < N; ++t) {
            double const w = dt * Time::weights[t] / Space::weights[0];
            auto *dest = coarse < 0 ? left : right;
            if constexpr (matter) {
                if (coarse && dest) {
                    auto flux = [&](State const &u) {
                        typename Model::Point const gas(u.geometry, u.fluid, params_.eos());
                        return gas.flux(u.geometry, u.fluid, d);
                    };
                    for (int j = 0; j < nodes; ++j) {
                        auto &f = physical[j];
                        f = flux((coarse < 0 ? l : r)[j * N + t]);
                        if (el) {
                            if (t == 0) eqFlux[j] = flux((coarse < 0 ? *el : *er)[node(d, -coarse, j)]);
                            for (std::size_t k = 0; k < f.size(); ++k) f[k] -= eqFlux[j][k];
                        }
                    }
                }
            }
            for (int i = 0; i < nodes; ++i) {
                auto jump = trace(i, t, false);
                if (el) {
                    auto const &eq = steady[i];
                    for (std::size_t f = fo_ccz4::firstPde; f < State::size(); ++f) {
                        jump.left[f] -= eq.left[f];
                        jump.right[f] -= eq.right[f];
                    }
                }
                if (left && coarse >= 0) add((*left)[node(d, 1, i)], jump.left, w * hl);
                if (right && coarse <= 0) add((*right)[node(d, -1, i)], jump.right, w * hr);
                if (!coarse || !dest) continue;
                auto const &v = coarse < 0 ? jump.left : jump.right;
                for (int j = 0; j < nodes; ++j) {
                    double const a = w * (coarse < 0 ? hl : hr) * maps[half][i].lift[j];
                    if (!a) continue;
                    auto &u = (*dest)[node(d, -coarse, j)];
                    for (std::size_t k = fo_ccz4::firstPde; k < v.geometry.size(); ++k)
                        u.geometry[k] -= a * v.geometry[k];
                    if constexpr (matter)
                        for (std::size_t k = 0; k < v.fluid.size(); ++k)
                            u.fluid[k] -= a * (v.fluid[k] + coarse * physical[j][k]);
                }
            }
        }
        return troubled;
    }
};

} // namespace amr::relativistic
