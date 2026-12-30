// Uniform finite-volume adapter for the nonperiodic and rectangular benchmarks.
// The equation of state, entropy switch and HLLC flux are OctoII's EulerState.
#pragma once

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <stdexcept>
#include <vector>

#include "fv_shocks.hpp"
#include "literature_hydro.hpp"
#include "volume_hydro.hpp"

namespace problems::literature_hydro {

template <class State>
State boundaryFlux(Domain const& d, State const& inside, int axis, int side, int line, double t,
    int plane = 0) {
    auto const riemann = [&](State const& outside) {
        return side < 0 ? solveRiemannProblem(outside, inside, axis) :
                          solveRiemannProblem(inside, outside, axis);
    };
    auto const wall = [&]() {
        State mirror = inside;
        mirror[axis] *= -1;
        State flux{};
        flux[axis] = riemann(mirror)[axis];
        return flux;
    };
    if constexpr (State::kFields == 6) {
        if (d.name == "noh") {
            return nohFace<State>(d, axis, side, line, plane, t);
        }
    }
    if (d.name == "interacting_blasts" || d.name == "implosion" || d.name == "rayleigh_taylor") {
        return wall();
    }
    if (d.riemann()) {
        return inside.flux(axis);
    }
    if (d.name == "noh_corner") {
        if (side < 0) {
            return wall();
        }
        // At x=1 and y=1 the supersonic inflow depends on position and RK time.
        return average(line * d.dx, (line + 1) * d.dx, [&](double s) {
            return cornerNoh<State>(axis == 0 ? 1 : s, axis == 0 ? s : 1, t).flux(axis);
        });
    }
    if (d.name == "noh_wall") {
        return side < 0 ? wall() : nohWallInflow<State>().flux(0);
    }
    if (d.name == "shu_osher") {
        // The right edge lies in the stationary entropy wave.
        return side < 0 ? shuInflow<State>().flux(0) : gas<State>(1 + 0.2 * std::sin(25.), 0, 0, 1).flux(0);
    }
    if (d.name == "double_mach") {
        // The postshock flow is subsonic normal to the horizontal edges.
        // Allow the outgoing characteristic to respond to the interior.
        auto const post = riemann(machState<State>(true));
        if (axis == 0) {
            return side < 0 ? post : inside.flux(0);
        }
        // Integrate the two imposed fluxes separately when the moving shock
        // or the fixed foot cuts a boundary face. The upper cut moves each RK stage.
        double const x = side < 0 ? 1.0 / 6 : machFront(1, t);
        double const f = std::clamp(x / d.dx - line, 0., 1.);
        return f * post + (1 - f) * (side < 0 ? wall() : riemann(machState<State>(false)));
    }
    if (d.name == "keplerian_disk") {
        int const exterior = side < 0 ? -1 : d.nx;
        return riemann(disk<State>(d.x(axis == 0 ? exterior : line),
            d.y(axis == 1 ? exterior : line)));
    }
    throw std::invalid_argument("Missing physical boundary for hydro test");
}

struct Balance {
    double mass = 0, energy = 0, work = 0;
    double wallImpulse = 0, inletMomentum = 0;
    size_t tauUses = 0, samples = 0;
};

template <class State>
class Grid {
public:
    struct Faces {
        State lo, hi;
    };

private:
    using Field = std::vector<State>;
    Domain const d;
    static constexpr int dimensions = State::kFields - 3;
    bool const periodic[3];
    Field stage, next;
    FVShocks shocks;
    std::vector<Faces> faces;
    std::vector<State> primitive;
    std::vector<double> gravity;

public:
    // Piecewise linear reconstruction with a monotonized central slope.
    // Reconstruct pressure separately to avoid differencing total energies
    // in the high-Mach advection and cold disk problems.
    static State primitives(State const& s) {
        State q = s;
        double const irho = 1 / s.getDensity();
        for (int axis = 0; axis < dimensions; ++axis) {
            q[axis] *= irho;
        }
        q.setEnergy(s.getPressure(irho));
        return q;
    }

    static State conserved(State const& q) {
        State u = q;
        double kinetic = 0;
        for (int axis = 0; axis < dimensions; ++axis) {
            u[axis] *= q.getDensity();
            kinetic += q[axis] * u[axis];
        }
        u.setEnergy(q.getEnergy() * State::kInverseGammaMinusOne + 0.5 * kinetic);
        return u;
    }

    static State halfSlope(State const& prev, State const& q, State const& next, double halfGdx,
        double centered = 0.25) {
        State half{};
        for (int f = 0; f < State::fieldCount(); ++f) {
            double a = q[f] - prev[f], b = next[f] - q[f];
            // In vertical gravity limit the departures from hydrostatic
            // pressure, then restore the local gradient at both faces.
            if (f == dimensions + 1 && halfGdx != 0) {
                a -= halfGdx * (q.getDensity() + prev.getDensity());
                b -= halfGdx * (q.getDensity() + next.getDensity());
            }
            if ((a > 0 && b > 0) || (a < 0 && b < 0)) {
                half[f] = std::copysign(std::min({std::abs(a), std::abs(b), centered * std::abs(a + b)}), a);
            }
        }
        if (halfGdx != 0) {
            double const bound = 0.99 * q.getEnergy();
            half.setEnergy(std::clamp(half.getEnergy() + halfGdx * q.getDensity(), -bound, bound));
        }
        return half;
    }

    static Faces reconstruct(State const& prev, State const& q, State const& next, double halfGdx,
        double centered = 0.25) {
        auto const half = halfSlope(prev, q, next, halfGdx, centered);
        return {conserved(q - half), conserved(q + half)};
    }

private:
    void sweep(Field const& from, Field& to, int axis, double t, double delta,
        double weight, bool linear, Balance& budget) {
        int const n = axis == 0 ? d.nx : (axis == 1 ? d.ny : d.nz);
        size_t const stride = axis == 0 ? 1 : (axis == 1 ? d.nx : size_t(d.nx) * d.ny);
        int const lines = axis == 0 ? d.ny : d.nx;
        int const planes = axis == 2 ? d.ny : d.nz;
        bool const wrap = periodic[axis];
        double const boundaryWeight = weight * delta * d.volume();
        double const halfGdx = d.name == "rayleigh_taylor" && axis == 1 ?
            0.5 * kRayleighTaylorGravity * d.dx : 0;
        for (int plane = 0; plane < planes; ++plane) {
            for (int line = 0; line < lines; ++line) {
                size_t const base = axis == 0 ? d.index(0, line, plane) :
                    axis == 1 ? d.index(line, 0, plane) : d.index(line, plane, 0);
                if (linear || halfGdx != 0) {
                    for (int k = 0; k < n; ++k) {
                        primitive[k] = primitives(from[base + k * stride]);
                    }
                }
                for (int k = 0; k < n; ++k) {
                    auto const& u = from[base + k * stride];
                    if (!linear || (!wrap && (k == 0 || k == n - 1))) {
                        faces[k] = {u, u};
                        if (halfGdx != 0) {
                            double const offset = std::clamp(halfGdx * u.getDensity(),
                                -0.99 * primitive[k].getEnergy(), 0.99 * primitive[k].getEnergy());
                            double const heat = offset * State::kInverseGammaMinusOne;
                            faces[k].lo.setEnergy(u.getEnergy() - heat);
                            faces[k].hi.setEnergy(u.getEnergy() + heat);
                        }
                    } else {
                        faces[k] = reconstruct(primitive[k == 0 ? n - 1 : k - 1], primitive[k],
                            primitive[k == n - 1 ? 0 : k + 1], halfGdx);
                    }
                }
                auto const flux = [&](int l, int r) {
                    return solveFVRiemannProblem(faces[l].hi, faces[r].lo, axis,
                        shocks.face(base + l * stride, base + r * stride, axis));
                };
                State const first = wrap ? flux(n - 1, 0) :
                    boundaryFlux(d, faces[0].lo, axis, -1, line, t, plane);
                State left = first;
                for (int k = 0; k < n; ++k) {
                    State const right = k + 1 < n ? flux(k, k + 1) :
                        (wrap ? first : boundaryFlux(d, faces[k].hi, axis, 1, line, t, plane));
                    auto& state = to[base + k * stride];
                    for (int f = 0; f < State::fieldCount(); ++f) {
                        state[f] = std::fma(delta, left[f] - right[f], state[f]);
                    }
                    left = right;
                }
                if (axis == 0 && d.name == "noh_wall") {
                    budget.wallImpulse += boundaryWeight * first[0];
                    budget.inletMomentum += boundaryWeight * left[0];
                }
                budget.mass += boundaryWeight * (first.getDensity() - left.getDensity());
                budget.energy += boundaryWeight * (first.getEnergy() - left.getEnergy());
            }
        }
    }

    double neighborhood(Field const& field, int i, int j, int k) const {
        size_t const p = d.index(i, j, k);
        auto const sides = [&](int axis, int u, int n, size_t stride) {
            size_t const first = u ? p - stride : (periodic[axis] ? p + (n - 1) * stride : p);
            size_t const last = u + 1 < n ? p + stride : (periodic[axis] ? p - (n - 1) * stride : p);
            return std::max(field[first].getEnergy(), field[last].getEnergy());
        };
        double e = sides(0, i, d.nx, 1);
        if (d.ny > 1) {
            e = std::max(e, sides(1, j, d.ny, d.nx));
        }
        if constexpr (dimensions == 3) {
            e = std::max(e, sides(2, k, d.nz, size_t(d.nx) * d.ny));
        }
        return e;
    }

    bool advanceStage(Field const& from, Field& to, double t, double dt, double weight,
        bool linear, bool finish, Balance& budget) {
        to = from;
        if (d.ny > 1) {
            shocks.reset(from.size());
            auto const at = [&](std::size_t i) -> State const & { return from[i]; };
            shocks.scan(0, from.size(), 0, d.nx, 1, periodic[0], at);
            shocks.scan(0, from.size(), 1, d.ny, d.nx, periodic[1], at);
            if constexpr (dimensions == 3)
                shocks.scan(0, from.size(), 2, d.nz, std::size_t(d.nx) * d.ny, periodic[2], at);
        }
        sweep(from, to, 0, t, dt / d.dx, weight, linear, budget);
        if (d.ny > 1) {
            sweep(from, to, 1, t, dt / d.dx, weight, linear, budget);
        }
        if constexpr (dimensions == 3) {
            sweep(from, to, 2, t, dt / d.dz, weight, linear, budget);
        }
        if (!gravity.empty() || d.name == "rayleigh_taylor") {
            for (int k = 0; k < d.nz; ++k) {
                for (int j = 0; j < d.ny; ++j) {
                    for (int i = 0; i < d.nx; ++i) {
                        size_t const p = d.index(i, j, k);
                        double const g = gravity.empty() ? 0 : dt * gravity[d.index(i, j)];
                        double const gx = g * d.x(i);
                        double const gy = gravity.empty() ? dt * kRayleighTaylorGravity : g * d.y(j);
                        double const work = gx * from[p][0] + gy * from[p][1];
                        to[p][0] += gx * from[p].getDensity();
                        to[p][1] += gy * from[p].getDensity();
                        to[p].setEnergy(to[p].getEnergy() + work);
                        budget.work += weight * work * d.volume();
                    }
                }
            }
        }
        for (size_t k = 0; k < to.size(); ++k) {
            if (finish) {
                to[k] = 0.5 * (to[k] + cells[k]);
            }
            if (!(to[k].getDensity() > 0 && to[k].getEnergy() > 0 && to[k].getTau() > 0)) {
                return false;
            }
        }
        for (int k = 0; k < d.nz; ++k) {
            for (int j = 0; j < d.ny; ++j) {
                for (int i = 0; i < d.nx; ++i) {
                    auto& u = to[d.index(i, j, k)];
                    u.setTau(u.synchronizedTau(neighborhood(to, i, j, k)));
                    double const heat = u.energyResidual(1 / u.getDensity());
                    if (!std::isfinite(heat) || !std::isfinite(u.getTau())) {
                        return false;
                    }
                    budget.tauUses += u.useTau(heat);
                }
            }
        }
        budget.samples += to.size();
        return true;
    }

public:
    Field cells;
    Balance balance;
    size_t retries = 0;

    explicit Grid(Domain const& domain)
      : d(domain), periodic{d.periodic(0), d.periodic(1), d.periodic(2)}, next(d.count()),
        faces(std::max(d.nx, d.nz)), primitive(faces.size()), cells(next.size()) {
        if ((dimensions == 3) != (d.nz > 1)) {
            throw std::invalid_argument("Hydro state and mesh dimensions disagree");
        }
        if (d.name == "keplerian_disk") {
            gravity.resize(size_t(d.nx) * d.ny);
        }
        for (int k = 0; k < d.nz; ++k) {
            for (int j = 0; j < d.ny; ++j) {
                for (int i = 0; i < d.nx; ++i) {
                    size_t const p = d.index(i, j, k);
                    cells[p] = cellProfile<State>(d, i, j, k);
                    if (!gravity.empty() && k == 0) {
                        double const w = omega(d.x(i), d.y(j));
                        gravity[p] = -w * w;
                    }
                }
            }
        }
    }

    double advance(double t, double remaining, int order) {
        double speed = 0;
        double const zScale = d.dx / d.dz;
        for (auto const& s : cells) {
            double const inv = 1 / s.getDensity();
            double const sound = std::sqrt(State::kGamma * inv * s.getPressure(inv));
            double local = std::abs(s[0]) * inv + sound;
            if (d.ny > 1) {
                local = local + std::abs(s[1]) * inv + sound;
            }
            if constexpr (dimensions == 3) {
                local += zScale * (std::abs(s[2]) * inv + sound);
            }
            speed = std::max(speed, local);
        }
        double dt = std::min(remaining, 0.4 * d.dx / speed);
        // A rejected trial has changed neither the cell means nor the budgets.
        for (int trial = 0; trial < 20 && t + dt > t; ++trial, dt *= 0.5) {
            Balance budget{};
            bool const rk = order == 2;
            bool const linear = rk && trial < 2;
            if (!advanceStage(cells, rk ? stage : next, t, dt, rk ? 0.5 : 1, linear, false, budget) ||
                (rk && !advanceStage(stage, next, t + dt, dt, 0.5, linear, true, budget))) {
                ++retries;
                continue;
            }
            cells.swap(next);
            balance.mass += budget.mass;
            balance.energy += budget.energy;
            balance.work += budget.work;
            balance.wallImpulse += budget.wallImpulse;
            balance.inletMomentum += budget.inletMomentum;
            balance.tauUses += budget.tauUses;
            balance.samples += budget.samples;
            return dt;
        }
        throw std::runtime_error("Hydro test could not advance with positive cell means");
    }
};

}    // namespace problems::literature_hydro
