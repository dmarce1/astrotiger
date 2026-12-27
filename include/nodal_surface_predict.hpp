// Four-node finite-volume lines through the free surface of a Q3 star.
#pragma once

#include <algorithm>
#include <array>
#include <cstddef>
#include <experimental/simd>

#include "nodal_surface_flux.hpp"
#include "stellar_profile.hpp"

namespace nodal::stellar::surface_simd {

// Each lane follows a different line of one element in the same direction.
// Endpoints use the same orientation on the two sides of a shared face.
template <class P>
struct Lines {
    using G = Gas<P>;
    static constexpr int width = P::size();
    int a, step, minus, plus;
    std::array<int, width> first;
    int count = 0;

    P load(Values const &v, int shift) const {
        return P([&](auto lane) { return v[first[lane] + shift]; });
    }

    G load(stellar::Gas const &u, int shift) const {
        G result;
        for (int f = 0; f < U::kFields; ++f)
            result[f] = P([&](auto lane) { return u[first[lane] + shift][f]; });
        return result;
    }

    void advance(auto &run, State const &s, State &out, int b, double dt, V &miss,
        Impulse &boundary, Impulse &torque) const {
#ifdef ASTROTIGER_SURFACE_TIMING
        ++stellar_profile::surfacePacks;
#endif
        auto const live = run.gravityLive(s);
        auto const model = run.gravityModel(s);
        int const end = 3 * step;
        int const prev = (minus - b) * N + end, following = (plus - b) * N;
        std::array<G, 4> gas, modelGas, refRate;
        std::array<P, 4> livePhi;
        std::array<P, 3> refMass{}, refOut{}, fluxMass;
        for (int j = 0; j < 4; ++j) {
            gas[j] = load(live.u, j * step);
            livePhi[j] = load(live.phi, j * step);
        }
        // The two passes use the same four model states. Gather them once
        // for the reference fluxes, lift and wet-interface correction.
        if (run.reference || run.drift[a])
            for (int j = 0; j < 4; ++j)
                modelGas[j] = load(model.u, j * step);
        std::array<typename P::mask_type, 3> shocks;
        bool const useShock = run.reference && run.hllc;
        if (useShock)
            for (int j = 0; j < 3; ++j)
                shocks[j] = normalShock(gas[j], gas[j + 1], a);
        // Apply the reference subtraction before updating the same live nodes.
        // Open-boundary ledgers and first moments are reduced in line order.
        G escapeLeft, escapeRight;
        bool const rotating = run.spin != V{};
        auto const line = [&](FieldView const &field, bool subtract, std::array<G, 4> const &u,
                              std::array<P, 4> const &phi) {
            auto const outer = [&](G const &v, G const &w, int cell, int l, int r) {
                STELLAR_REGION(fv_outer);
                G f = riemann(v, w, a, true);
                if (!subtract && run.reference && run.surfacePenalty && cell >= 0 &&
                    run.modelSurface[b] && run.modelSurface[cell]) {
                    G const q = load(model.u, l);
                    auto const wet = q[rho] > 0.;
                    if (sx::any_of(wet)) {
                        P const d = select(wet, q[rho], P(1));
                        P const speed = sx::sqrt(q[0] * q[0] + q[1] * q[1] + q[2] * q[2]) / d +
                            sx::sqrt(gammaGas * pressure(q) / d);
                        f += (.5 * speed) * ((v - q) - (w - load(model.u, r)));
                    }
                }
                STELLAR_REGION(fv_lines);
                return f;
            };
            G left = outer(minus < 0 ? G{} : load(field.u, prev), u[0], minus, prev, 0);
            if (!subtract && minus < 0)
                escapeLeft = left;
            if (run.balanced)
                left[a] -= pressure(u[0]);
            left[E] += (minus < 0 ? phi[0] : load(field.phi, prev)) * left[rho];

            double const bulk = subtract ? 0. : run.drift[a];
            std::array<P, 3> target;
            if (bulk) {
                std::array<P, 4> diff;
                for (int j = 0; j < 4; ++j)
                    diff[j] = u[j][rho] - u[0][rho];
                auto const derivative = detail::Line<4, P>::strongDerivative(0, diff);
                P current = u[0][rho];
                for (int j = 0; j < 3; ++j) {
                    current += Line::weights[j] * derivative[j];
                    target[j] = current;
                }
            }
            for (int j = 0; j < 4; ++j) {
                G right, next;
                if (j == 3) {
                    right = outer(
                        u[3], plus < 0 ? G{} : load(field.u, following), plus, end, following);
                    if (!subtract && plus < 0)
                        escapeRight = right;
                    if (run.balanced)
                        right[a] -= pressure(u[3]);
                    right[E] += phi[3] * right[rho];
                } else {
                    STELLAR_REGION(fv_lift);
                    auto const &p = u[j], &q = u[j + 1];
                    P const top = sx::max(phi[j], phi[j + 1]);
                    G const v = run.balanced ? lift(p, top - phi[j]) : p;
                    G const w = run.balanced ? lift(q, top - phi[j + 1]) : q;
                    // Rotation changes only the interface states at a model
                    // wet/dry edge. Keep the physical lift for pressure work.
                    G l = v, r = w;
                    P rise(0.);
                    auto const &l0 = modelGas[j], &r0 = modelGas[j + 1];
                    if (run.reference || bulk) {
                        auto const edge = (l0[rho] > 0.) != (r0[rho] > 0.);
                        bool const effective =
                            run.reference && run.effectiveLift && sx::any_of(edge);
                        if (effective || bulk) {
                            rise = phi[j + 1] - phi[j];
                            if (rotating) {
                                rise -= P([&](auto lane) {
                                    int const i = first[lane] + j * step;
                                    return .5 *
                                        (norm2(cross(run.spin, run.arm(i + step, s.time))) -
                                            norm2(cross(run.spin, run.arm(i, s.time))));
                                });
                            }
                            if (effective) {
                                l = selectGas(edge, lift(p, rise), v);
                                r = selectGas(edge, lift(q, -rise), w);
                            }
                        }
                    }
                    STELLAR_REGION(fv_riemann);
                    auto const * const shock = useShock ? &shocks[j] : nullptr;
                    if (bulk) {
                        auto const f = riemann(
                            shiftNormal(l, a, -bulk), shiftNormal(r, a, -bulk), a, run.hllc, shock);
                        auto const &up = bulk > 0 ? p : q;
                        double const face = j == 0 ? 1. / 12 : j == 1 ? .5 : 11. / 12;
                        double const t =
                            (2 * face - 1 - Line::nodes[j]) / (Line::nodes[j + 1] - Line::nodes[j]);
                        P const cost = bulk > 0 ? t * rise : -(1 - t) * rise;
                        P const density = sx::min(
                            sx::max(target[j], sx::min(p[rho], q[rho])), sx::max(p[rho], q[rho]));
                        P const mass = sx::min(density, lift(up, cost)[rho]);
                        P const ratio = mass / select(up[rho] > 0., up[rho], P(1));
                        right = shiftNormal(f, a, bulk) + (bulk * ratio) * up;
                    } else {
                        right = riemann(l, r, a, run.hllc, shock);
                    }
                    STELLAR_REGION(fv_balance);
                    if (subtract) {
                        auto const dry = p[rho] == 0. || q[rho] == 0.;
                        refOut[j] = select(dry, right[rho], P(0));
                        right = selectGas(dry, G{}, right);
                    } else if (run.reference) {
                        auto const limit = (refOut[j] > 0. && right[rho] > 0.) ||
                            (refOut[j] < 0. && right[rho] < 0.);
                        if (sx::any_of(limit)) {
                            P const excess = right[rho] - refOut[j];
                            P const factor =
                                sx::max(P(0), excess / select(limit, right[rho], P(1)));
                            right *= select(limit, factor, P(1));
                        }
                        auto const wet = l0[rho] > 0. && r0[rho] > 0.;
                        if (sx::any_of(wet)) {
                            P const speed = sx::max(waves(l0, a), waves(r0, a));
                            P const factor =
                                select(wet, 2 * speed, P(0)) / select(wet, l0[rho] + r0[rho], P(1));
                            right += factor * (r0[rho] * (p - l0) - l0[rho] * (q - r0));
                        }
                    }
                    right[E] += top * right[rho];
                    next = right;
                    if (run.balanced) {
                        right[a] -= pressure(v);
                        next[a] -= pressure(w);
                    }
                    if (subtract)
                        refMass[j] = right[rho];
                    else
                        fluxMass[j] = right[rho] - refMass[j];
                }
                STELLAR_REGION(fv_rates);
                G rate = left - right;
                rate[E] -= livePhi[j] * rate[rho];
                rate *= run.invWidth[j];
                if (!run.balanced)
                    rate[a] += u[j][rho] *
                        P([&](auto lane) { return field.g[first[lane] + j * step][a]; });
                if (subtract) {
                    refRate[j] = rate;
                } else {
                    G const delta = dt * (run.reference ? rate - refRate[j] : rate);
                    for (int lane = 0; lane < count; ++lane)
                        for (int f = 0; f < U::kFields; ++f)
                            out.u[first[lane] + j * step][f] += delta[f][lane];
                }
                left = next;
            }
        };
        if (run.reference) {
            std::array<P, 4> modelPhi;
            for (int j = 0; j < 4; ++j)
                modelPhi[j] = load(model.phi, j * step);
            line(model, true, modelGas, modelPhi);
        }
        line(live, false, gas, livePhi);
        for (int lane = 0; lane < count; ++lane) {
            if (run.gravityTransport())
                for (int j = 0; j < 3; ++j) {
                    int const i = first[lane] + j * step;
                    auto const &geo = run.m.geo;
                    miss[a] -= dt * geo[i].w * run.invWidth[j] *
                        (geo[i + step].x[a] - geo[i].x[a]) * fluxMass[j][lane];
                }
            auto const escape = [&](G const &flux, int j, int sign) {
                U value;
                for (int f = 0; f < U::kFields; ++f)
                    value[f] = flux[f][lane];
                int const i = first[lane] + j * step;
                double const area = run.m.geo[i].w * run.invWidth[j];
                double const signedAreaDt = sign * dt * area;
                Impulse impulse{};
                for (int d = 0; d < 3; ++d) {
                    impulse[d] = signedAreaDt * value[d];
                    boundary[d] += impulse[d];
                }
                addMoment(torque, run.m.geo[i].x, impulse);
                out.escape(value, s.phi[i], signedAreaDt);
            };
            if (minus < 0)
                escape(escapeLeft, 0, -1);
            if (plus < 0)
                escape(escapeRight, 3, 1);
        }
        STELLAR_REGION(fv_lines);
    }
};

template <class P>
bool predict(auto &run, State const &s, State &out, int b, double dt, double hi, V &miss,
    Impulse &boundary, Impulse &torque) {
    auto const model = run.gravityModel(s);
    int const base = N * b;
    bool const local = hi ||
        (run.reference &&
            std::any_of(model.u.begin() + base, model.u.begin() + base + N,
                [](U const &u) { return u[rho] != 0.; }));
    if (run.gravityTransport() && local)
        for (int i = base; i < base + N; ++i)
            for (int a = 0; a < 3; ++a)
                miss[a] += dt * run.m.geo[i].w * (s.u[i][a] - (run.reference ? model.u[i][a] : 0.));

    bool active = false;
    for (int a = 2; a >= 0; --a) {
        int const step = stride[a], minus = run.m.neighbor(b, a, -1),
                  plus = run.m.neighbor(b, a, 1);
        Lines<P> lines{a, step, minus, plus, {}};
        // Compact in the same order as HLLC::forEachLine. Empty elements
        // can still receive gas through either neighboring endpoint.
        for (int n = 0; n < N / 4; ++n) {
            int const first = base + n / step * (4 * step) + n % step;
            auto const wet = [&](stellar::Gas const &u) {
                return (minus >= 0 && u[first + (minus - b) * N + 3 * step][rho]) ||
                    (plus >= 0 && u[first + (plus - b) * N][rho]) ||
                    (local &&
                        (u[first][rho] || u[first + step][rho] || u[first + 2 * step][rho] ||
                            u[first + 3 * step][rho]));
            };
            if (!wet(s.u) && !(run.reference && wet(model.u)))
                continue;
            active = true;
            lines.first[lines.count++] = first;
            if (lines.count == lines.width) {
                lines.advance(run, s, out, b, dt, miss, boundary, torque);
                lines.count = 0;
            }
        }
        if (lines.count) {
            // Only valid lanes scatter. Pad the read side with a valid line
            // so even a single incoming wet trace has safe denominators.
            std::fill(lines.first.begin() + lines.count, lines.first.end(), lines.first[0]);
            lines.advance(run, s, out, b, dt, miss, boundary, torque);
        }
    }
    return active;
}

}    // namespace nodal::stellar::surface_simd
