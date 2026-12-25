#pragma once

#include <array>
#include <cstddef>
#include <experimental/simd>
#include <limits>

#include "nodal_hydro.hpp"
#include "nodal_surface_flux.hpp"
#include "stellar_profile.hpp"

namespace nodal::detail {

// Each lane is a gas-filled cubic element with six neighbors. Exterior
// Riemann solves use the same oriented callback as the adjacent FV cells.
template <typename Pack, RiemannSolver internal>
void predictGravityPack(
    auto &run, auto const &s, auto &out, std::size_t offset, double dt, auto &sum) {
    using Gas = State<3, Pack>;
    using Face = EulerState<Pack, 3, RiemannSolver::hllc>;
    using Correction = FluxCorrection<3, 4, DensityBounds::sensor, internal>;
    constexpr int nodes = Correction::kNodes, rho = 3, energy = 4;
    constexpr auto lanes = Pack::size();
    auto const live = run.gravityLive(s);
    auto const model = run.reference ? run.gravityModel(s) : live;
    bool const transport = run.gravityTransport();
    std::array<int, lanes> base;
    std::array<std::array<double, 3>, lanes> miss{};

    // Hydrostatic backgrounds have zero momentum. Keep only their density,
    // energy and tracer between the three directional passes.
    using Background = std::array<std::array<Pack, 3>, nodes>;
    Background equilibrium{}, rotating{};
    auto const background = [&](auto const &field, Background &values, std::size_t lane) {
        std::array<State<3>, nodes> profile{};
        run.background(field, base[lane], profile);
        for (int j = 0; j < nodes; ++j)
            for (int f = rho; f < Gas::kFields; ++f)
                values[j][f - rho][lane] = profile[j][f];
    };
    for (std::size_t lane = 0; lane < lanes; ++lane) {
        base[lane] = run.patches[offset + lane].base;
        if (run.balanced) {
            background(live, equilibrium, lane);
            if (run.reference)
                background(model, rotating, lane);
        }
        if (transport)
            for (int i = base[lane]; i < base[lane] + nodes; ++i)
                for (int a = 0; a < 3; ++a)
                    miss[lane][a] +=
                        dt * run.m.geo[i].w * (live.u[i][a] - (run.reference ? model.u[i][a] : 0.));
    }

    auto const pressure = [](Gas const &u) {
        auto const tiny = u[rho] < std::numeric_limits<double>::min();
        if (sx::none_of(tiny))
            return Gas::kGammaMinusOne * u.energyResidual(1. / u[rho]);
        Gas const q = select(tiny, Pack(0x1p64), Pack(1)) * u;
        return Gas::kGammaMinusOne *
            (select(tiny, Pack(0x1p-64), Pack(1)) * q.energyResidual(1. / q[rho]));
    };
    auto const load = [&](auto const &field, int node) {
        Gas u;
        for (int f = 0; f < Gas::kFields; ++f)
            u[f] = Pack([&](auto lane) { return field.u[base[lane] + node][f]; });
        return u;
    };

    int edge = 0;
    Correction::forEachLine([&](int axis, int start, int step) {
        std::array<Gas, 4> gas, refRate;
        std::array<Pack, 4> livePhi;
        std::array<Pack, 3> refMass{};
        for (int j = 0; j < 4; ++j) {
            int const node = start + j * step;
            gas[j] = load(live, node);
            livePhi[j] = Pack([&](auto lane) { return live.phi[base[lane] + node]; });
        }
        // Evaluate the compression switch on the live state exactly once.
        // Both the rotating reference and the hydrostatic lifts share it.
        std::array<typename Face::NormalShock, 3> shocks;
        if constexpr (internal == RiemannSolver::hllc) {
            for (int j = 0; j < 3; ++j) {
                auto const &u = gas[j], &v = gas[j + 1];
                shocks[j].active = u[axis] / u[rho] > v[axis] / v[rho] &&
                    strongPressureJump(pressure(u), pressure(v));
            }
        }

        auto const line = [&](auto const &field, Background const &profile, bool subtract) {
            std::array<Gas, 4> u, eq, flux, augmented, potential;
            std::array<Pack, 4> speed;
            for (int j = 0; j < 4; ++j) {
                int const node = start + j * step;
                u[j] = subtract ? load(field, node) : gas[j];
                for (int f = rho; f < Gas::kFields; ++f)
                    eq[j][f] = profile[node][f - rho];
                potential[j][0] = subtract ?
                    Pack([&](auto lane) { return field.phi[base[lane] + node]; }) :
                    livePhi[j];
                flux[j] = u[j].flux(axis);
                flux[j][axis] -= Gas::kGammaMinusOne * eq[j][energy];
                augmented[j] = flux[j];
                augmented[j][energy] += potential[j][0] * u[j][axis];
                if constexpr (internal == RiemannSolver::llf)
                    speed[j] = sx::abs(u[j][axis] / u[j][rho]) +
                        sx::sqrt(Gas::kGamma * pressure(u[j]) / u[j][rho]);
            }
            auto const high = dgFluxes<3, 4>(augmented);
            auto const ph = dgFluxes<3, 4>(potential);
            auto const surface = [&](int j) {
                STELLAR_REGION(dg_outer);
#ifdef ASTROTIGER_SURFACE_TIMING
                stellar_profile::SurfaceTimer traceTimer;
#endif
                Gas face;
                int const next = nodes * run.m.step[axis];
                int const end = start + 3 * step;
                int const l = j == 0 ? end - next : end;
                int const r = j == 0 ? start : start + next;
                if (run.simdSurface && lanes > 1) {
                    auto const left = j == 0 ? load(field, l) : u[j];
                    auto const right = j == 0 ? u[j] : load(field, r);
                    face = stellar::surface_simd::riemann(left, right, axis, true);
                    face[axis] -= Gas::kGammaMinusOne * eq[j][energy];
                    Pack const phi([&](auto lane) { return field.phi[base[lane] + l]; });
                    face[energy] += phi * face[rho];
                } else {
                    for (std::size_t lane = 0; lane < lanes; ++lane) {
                        auto f = run.gravityFace(field, base[lane] + l, base[lane] + r, axis);
                        f[axis] -= Gas::kGammaMinusOne * eq[j][energy][lane];
                        f[energy] += field.phi[base[lane] + l] * f[rho];
                        for (int k = 0; k < Gas::kFields; ++k)
                            face[k][lane] = f[k];
                    }
                }
                STELLAR_REGION(dg_predict);
                return face;
            };
            Gas left = surface(0);
            for (int j = 0; j < 4; ++j) {
                int const node = start + j * step;
                Gas right;
                if (j == 3) {
                    right = surface(3);
                } else {
                    if constexpr (internal == RiemannSolver::hllc) {
                        right = solveRiemannProblem(Face(u[j]), Face(u[j + 1]), axis, shocks[j]);
                        if (run.balanced) {
                            Face l(eq[j]), r(eq[j + 1]);
                            auto const wet = l[rho] > 0. && r[rho] > 0.;
                            if (!sx::all_of(wet))
                                for (int f = 0; f < Gas::kFields; ++f) {
                                    sx::where(!wet, l[f]) = u[j][f];
                                    sx::where(!wet, r[f]) = u[j + 1][f];
                                }
                            auto const ref = solveRiemannProblem(l, r, axis, shocks[j]);
                            for (int f = 0; f < Gas::kFields; ++f)
                                sx::where(wet, right[f]) -= ref[f];
                        }
                    } else {
                        right = 0.5 *
                            (flux[j] + flux[j + 1] -
                                sx::max(speed[j], speed[j + 1]) *
                                    ((u[j + 1] - eq[j + 1]) - (u[j] - eq[j])));
                    }
                    right[energy] += ph[j][0] * right[rho];
                    Gas const correction = high[j] - right;
                    if (subtract)
                        refMass[j] = right[rho];
                    for (std::size_t lane = 0; lane < lanes; ++lane) {
                        auto &anti = run.patches[offset + lane].anti[edge + j];
                        for (int f = 0; f < Gas::kFields; ++f)
                            anti[f] = run.reference && !subtract ? correction[f][lane] - anti[f] :
                                                                   correction[f][lane];
                        if (transport && !subtract) {
                            int const i = base[lane] + node;
                            auto const &geo = run.m.geo;
                            miss[lane][axis] -= dt * geo[i].w * run.invWidth[j] *
                                (geo[i + step].x[axis] - geo[i].x[axis]) *
                                (right[rho][lane] - refMass[j][lane]);
                        }
                    }
                }
                // Both residuals scatter at the live potential. The force
                // acts on the departure from the local hydrostatic profile.
                Gas rate = left - right;
                rate[energy] -= livePhi[j] * rate[rho];
                rate *= run.invWidth[j];
                rate[axis] += (u[j][rho] - eq[j][rho]) *
                    Pack([&](auto lane) { return field.g[base[lane] + node][axis]; });
                if (subtract) {
                    refRate[j] = rate;
                } else {
                    Gas const delta = dt * (run.reference ? rate - refRate[j] : rate);
                    for (std::size_t lane = 0; lane < lanes; ++lane)
                        for (int f = 0; f < Gas::kFields; ++f)
                            out.u[base[lane] + node][f] += delta[f][lane];
                }
                left = right;
            }
        };
        if (run.reference)
            line(model, rotating, true);
        line(live, equilibrium, false);
        edge += 3;
    });
    if (transport)
        for (std::size_t lane = 0; lane < lanes; ++lane)
            for (int a = 0; a < 3; ++a)
                sum.dg[a] += miss[lane][a];
}

}    // namespace nodal::detail
