#pragma once

#include <experimental/simd>
#include <limits>

#include "nodal_stellar.hpp"

namespace nodal::stellar::surface_simd {

namespace sx = std::experimental;
using nodal::detail::select;

template <class P>
using Gas = EulerState<P, 3>;

template <class P>
Gas<P> selectGas(typename P::mask_type const &mask, Gas<P> const &yes, Gas<P> const &no) {
    Gas<P> result;
    for (int f = 0; f < Gas<P>::kFields; ++f)
        result[f] = select(mask, yes[f], no[f]);
    return result;
}

template <class P>
auto tiny(P const &density) {
    return density > 0. && density < std::numeric_limits<double>::min();
}

// As in the scalar stellar solver, use the raw thermal residual. Only
// subnormal lanes need the power-of-two scaling before taking a reciprocal.
template <class P>
P thermal(Gas<P> const &u) {
    auto const wet = u[rho] > 0.;
    auto const dilute = tiny(u[rho]);
    if (sx::none_of(dilute))
        return u.energyResidual(1. / select(wet, u[rho], P(1)));
    Gas<P> const q = select(dilute, P(0x1p64), P(1)) * u;
    return select(dilute, P(0x1p-64), P(1)) * q.energyResidual(1. / select(wet, q[rho], P(1)));
}

template <class P>
P pressure(Gas<P> const &u) {
    return select(u[rho] > 0., gm * thermal(u), P(0));
}

template <class P>
P waves(Gas<P> const &u, int a) {
    P const d = select(u[rho] > 0., u[rho], P(1));
    return sx::abs(u[a] / d) + sx::sqrt(gammaGas * pressure(u) / d);
}

template <class P>
typename P::mask_type normalShock(Gas<P> const &l, Gas<P> const &r, int a) {
    auto const wet = l[rho] > 0. && r[rho] > 0.;
    if (sx::none_of(wet))
        return wet;
    auto const compress =
        wet && l[a] / select(wet, l[rho], P(1)) > r[a] / select(wet, r[rho], P(1));
    if (sx::none_of(compress))
        return compress;
    return compress && strongPressureJump(pressure(l), pressure(r));
}

template <class P>
Gas<P> lift(Gas<P> const &u, P const &rise) {
    auto const up = rise > 0. && u[rho] > 0.;
    if (sx::none_of(up))
        return u;
    P const e = thermal(u);
    P const den = gammaGas * (gm * e);
    P z = 1. - select(up, rise, P(0)) * gm * u[rho] / select(up && den > 0., den, P(1));
    sx::where(up && den <= 0., z) = 0.;
    z = sx::max(z, P(0));
    Gas<P> v = u;
    v[E] -= (1. - z) * e;
    v *= z * sx::sqrt(z);
    return selectGas(z > 0., v, Gas<P>{});
}

// One wet state, with sign +1 on the left and -1 on the right. Select
// the upwind or sonic state before evaluating the physical flux once.
template <class P>
Gas<P> fan(Gas<P> const &u, int a, P const &sign) {
    P const un = sign * u[a] / u[rho];
    P const e = thermal(u);
    P const c = sx::sqrt(gammaGas * (gm * e) / u[rho]);
    auto const upwind = un >= c;
    if (sx::all_of(upwind))
        return u.flux(a);
    P const numerator = gm * un + 2. * c;
    auto const sonic = !upwind && numerator > 0.;
    if (sx::none_of(sonic)) {
        if (sx::none_of(upwind))
            return {};
        return selectGas(upwind, u.flux(a), Gas<P>{});
    }
    P const speed = select(sonic, numerator, P(0)) / (gammaGas + 1.);
    P const q = select(sonic, speed, P(1)) / select(sonic, c, P(1));
    Gas<P> v = u;
    v[a] = sign * speed * u[rho];
    v[E] = e * q * q;
    for (int d = 0; d < 3; ++d)
        v[E] += 0.5 * (v[d] / v[rho]) * v[d];
    v = selectGas(sonic, v, u);
    // A dilute fan may need its scaling after the flux to keep 1/rho finite.
    P const factor = q * q * q;
    auto const after = v[rho] * factor < std::numeric_limits<double>::min();
    v *= select(after, P(1), factor);
    Gas<P> f = v.flux(a);
    if (sx::any_of(after))
        f *= select(after, factor, P(1));
    return selectGas(sonic || upwind, f, Gas<P>{});
}

template <class P>
Gas<P> wetFlux(
    Gas<P> const &l, Gas<P> const &r, int a, bool hllc, typename P::mask_type const *shock) {
    if (!hllc)
        return LLF::lowFlux(l, r, a);
    if (!shock)
        return HLLC::lowFlux(l, r, a);
    using F = EulerState<P, 3, RiemannSolver::hllc>;
    return solveRiemannProblem(F(l), F(r), a, typename F::NormalShock{*shock});
}

template <class P>
Gas<P> solveFace(
    Gas<P> const &l, Gas<P> const &r, int a, bool hllc, typename P::mask_type const *shock) {
    auto const left = l[rho] > 0., right = r[rho] > 0.;
    auto const both = left && right;
    if (sx::all_of(both))
        return wetFlux(l, r, a, hllc, shock);
    if (sx::none_of(left || right))
        return {};

    // No vacuum state may reach the ordinary Riemann solver or the fan.
    // A resting unit state supplies harmless denominators in unused lanes.
    Gas<P> unit{};
    unit[rho] = unit[E] = unit[tau] = P(1);
    Gas<P> flux{};
    if (sx::any_of(both)) {
        auto const f = wetFlux(selectGas(both, l, unit), selectGas(both, r, unit), a, hllc, shock);
        flux = selectGas(both, f, flux);
    }
    auto const single = left != right;
    if (sx::none_of(single))
        return flux;
    auto const &u = selectGas(single, selectGas(left, l, r), unit);
    P const sign = select(left, P(1), P(-1));
    auto const f = hllc ? fan(u, a, sign) : 0.5 * (u.flux(a) + (sign * waves(u, a)) * u);
    return selectGas(single, f, flux);
}

template <class P>
Gas<P> riemann(Gas<P> const &l, Gas<P> const &r, int a, bool hllc,
    typename P::mask_type const *shock = nullptr) {
    auto const dilute = tiny(l[rho]) || tiny(r[rho]);
    if (sx::none_of(dilute))
        return solveFace(l, r, a, hllc, shock);
    P const scale = select(dilute, P(0x1p64), P(1));
    return select(dilute, P(0x1p-64), P(1)) * solveFace(scale * l, scale * r, a, hllc, shock);
}

}    // namespace nodal::stellar::surface_simd
