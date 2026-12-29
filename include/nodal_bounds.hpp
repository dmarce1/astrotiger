// Optional conservative Euler bounds for Lobatto subcell flux correction.
#pragma once

#include <algorithm>
#include <array>
#include <cstddef>
#include <experimental/simd>
#include <limits>

#include "nodal_hydro.hpp"

namespace nodal::detail {

template <typename V>
struct Minima {
    V rho, p, tau;

    void include(Minima const& b) {
        using std::min;
        rho = min(rho, b.rho);
        p = min(p, b.p);
        tau = min(tau, b.tau);
    }
};

template <int D, typename V>
Minima<V> values(State<D, V> const& u) {
    return {u.getDensity(), State<D, V>::kGammaMinusOne * u.energyResidual(1.0 / u.getDensity()),
        u.getTau()};
}

template <typename V>
auto pressureVariation(V lo, V hi) {
    return hi - lo > 128 * std::numeric_limits<double>::epsilon() * hi;
}

// Use only for problems where these initial lower bounds should persist.
// For piecewise constant elements this gives the exact initial minima.
// Allow a full intra-element range below smooth data so advecting a
// resolved extremum does not switch the entire element to first order.
struct InitialBounds {
    static constexpr double inf = std::numeric_limits<double>::infinity();
    Minima<double> lower{inf, inf, inf};

    template <int D, typename V, size_t count>
    double observe(std::array<State<D, V>, count> const& u) {
        using std::max;
        auto lo = values(u.front()), hi = lo;
        for (size_t i = 1; i < count; ++i) {
            auto const v = values(u[i]);
            lo.include(v);
            hi.rho = max(hi.rho, v.rho);
            hi.p = max(hi.p, v.p);
            hi.tau = max(hi.tau, v.tau);
        }
        lower.include({minimum(lo.rho - (hi.rho - lo.rho)), minimum(lo.p - (hi.p - lo.p)),
            minimum(lo.tau - (hi.tau - lo.tau))});
        return maximum(hi.p);
    }

    void finish(double maxPressure) {
        // Reuse the AMR contact exemption over the whole initial mesh.
        // The relaxed lower endpoint includes the local pressure range.
        // A constant pressure and tracer have no margin for rounding.
        if (!pressureVariation(lower.p, maxPressure))
            lower.p = lower.tau = 0.;
    }
};

struct NoBounds {};

// Use a single factor per element (one per SIMD lane) to preserve the
// quadrature mean. Pressure is concave in U, so its chord is a lower
// bound. See Guermond, Popov & Tomas, arXiv:1807.02563, section 7.
template <int D, typename V, size_t count>
V lowerBoundFactor(std::array<State<D, V>, count> const& low,
    std::array<State<D, V>, count> const& delta, V factor, Minima<V> const& floor, auto active) {
    using std::min;
    if (sx::none_of(active))
        return factor;
    V cap(1);
    auto const limit = [&](V base, V value, V lower) {
        auto const cut = active && value < lower;
        if (sx::any_of(cut)) {
            V const ratio = select(cut, base - lower, V(1)) / select(cut, base - value, V(1));
            cap = min(cap, ratio);
        }
    };
    for (size_t i = 0; i < count; ++i) {
        State<D, V> const candidate = low[i] + factor * delta[i];
        auto const a = values(low[i]), b = values(candidate);
        limit(a.rho, b.rho, floor.rho);
        limit(a.p, b.p, floor.p);
        limit(a.tau, b.tau, floor.tau);
    }
    return factor * cap;
}

// The sensor-based AMR mode uses the old element and the accepted FV
// predictor. Isobaric contacts stay with the underlying density sensor.
template <int D, typename V, size_t count>
V localFactor(std::array<State<D, V>, count> const& u, std::array<State<D, V>, count> const& low,
    std::array<State<D, V>, count> const& delta, V factor) {
    using std::max;
    auto lo = values(u.front());
    V pMax = lo.p;
    for (auto const* state : {&u, &low})
        for (auto const& node : *state) {
            auto const v = values(node);
            lo.include(v);
            pMax = max(pMax, v.p);
        }
    return lowerBoundFactor(low, delta, factor, lo, pressureVariation(lo.p, pMax));
}

// If the FV state is outside the requested bounds it cannot serve as
// the safe endpoint. Pay each deficit from that field's positive
// Lobatto-weighted surplus. Restore density before forming the kinetic
// energy. Momentum never changes. All adjustments are local to one
// element. If the budget is insufficient, retain the positive FCT state.
template <int N, int D, typename V, size_t count>
auto redistribute(std::array<State<D, V>, count>& state, Minima<V> const& floor, auto active) {
    using std::max;
    constexpr auto weights = [] {
        std::array<double, count> w;
        for (size_t i = 0; i < count; ++i) {
            w[i] = 1;
            for (size_t j = i, d = 0; d < D; ++d, j /= N)
                w[i] *= 0.5 * Line<N>::weights[j % N];
        }
        return w;
    }();
    auto const adjust = [&](int field, auto bound) {
        V deficit(0), room(0);
        for (size_t i = 0; i < count; ++i) {
            V const slack = state[i][field] - bound(state[i]);
            deficit += weights[i] * max(V(0), -slack);
            room += weights[i] * max(V(0), slack);
        }
        auto const need = active && deficit > 0;
        if (sx::none_of(need))
            return;
        active = active && (room >= deficit);
        auto const use = need && active;
        V const share = select(use, deficit, V(0)) / select(use, room, V(1));
        auto const exhausted = share == 1.;
        for (auto& u : state) {
            V const b = bound(u);
            V& v = u[field];
            // Interpolate to the bound exactly at full payment. In floating
            // point v - (v - b) can fall below b, even when b is positive.
            V const paid = max(v, b) - share * max(V(0), v - b);
            sx::where(use, v) = select(exhausted, b, max(paid, b));
        }
    };
    adjust(D, [&](auto const&) { return floor.rho; });
    adjust(D + 2, [&](auto const&) { return floor.tau; });
    adjust(D + 1, [&](auto const& u) {
        V kinetic(0);
        V const halfInverse = 0.5 * (1.0 / u.getDensity());
        for (int d = 0; d < D; ++d)
            kinetic += halfInverse * u[d] * u[d];
        return floor.p * State<D, V>::kInverseGammaMinusOne + kinetic;
    });
    // K + p_min/(gamma-1) may round down by a material fraction of
    // the requested heat. Check the represented residual before accepting
    // the element. Allow rounding on the pressure scale, never on K.
    V const minPressure = floor.p * (1 - 4 * std::numeric_limits<double>::epsilon());
    for (auto const& u : state) {
        V const residual = u.energyResidual(1.0 / u.getDensity());
        active = active && residual > 0. && State<D, V>::kGammaMinusOne * residual >= minPressure;
    }
    return active;
}

// Reuse the correction array for the final state.
template <int N, int D, typename V, size_t count>
void boundedUpdate(InitialBounds const& bounds, std::array<State<D, V>, count> const& low,
    std::array<State<D, V>, count>& delta, V factor, Statistics& stats) {
    using std::max;
    auto const& b = bounds.lower;
    Minima<V> const floor{V(max(0., b.rho)), V(max(0., b.p)), V(max(0., b.tau))};
    auto lo = values(low.front());
    for (size_t i = 1; i < count; ++i)
        lo.include(values(low[i]));
    auto const safe = lo.rho >= floor.rho && lo.p >= floor.p && lo.tau >= floor.tau;
    V const applied = lowerBoundFactor(low, delta, factor, floor, safe);
    stats.boundCuts += sx::popcount(applied < factor);
    if (sx::all_of(safe)) {
        for (size_t i = 0; i < count; ++i)
            delta[i] = low[i] + applied * delta[i];
        return;
    }
    std::array<State<D, V>, count> repaired;
    for (size_t i = 0; i < count; ++i)
        repaired[i] = low[i] + factor * delta[i];
    auto const use = redistribute<N>(repaired, floor, !safe);
    stats.boundRepairs += sx::popcount(use);
    auto const failed = !safe && !use;
    stats.boundFailures += sx::popcount(failed);
    for (size_t i = 0; i < count; ++i) {
        delta[i] = low[i] + applied * delta[i];
        for (int f = 0; f < State<D, V>::kFields; ++f)
            sx::where(use, delta[i][f]) = repaired[i][f];
    }
    // Measure fractional shortfalls of the untouched FCT fallback before
    // any RK averaging. Count every unpaid budget, including one-ulp misses.
    if (sx::any_of(failed)) {
        auto v = values(delta.front());
        for (size_t i = 1; i < count; ++i)
            v.include(values(delta[i]));
        auto const record = [&](double target, V observed) {
            if (target > 0) {
                double const x = minimum(select(failed, observed, V(target)));
                stats.maxBoundShortfall = max(stats.maxBoundShortfall, (target - x) / target);
            }
        };
        record(b.rho, v.rho);
        record(b.p, v.p);
        record(b.tau, v.tau);
    }
}

}    // namespace nodal::detail
