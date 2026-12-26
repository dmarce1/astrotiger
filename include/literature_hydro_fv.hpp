// Uniform finite-volume adapter for the nonperiodic and rectangular benchmarks.
// The equation of state, entropy switch and HLLC flux are AstroTiger's EulerState.
#pragma once

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <stdexcept>
#include <vector>

#include "literature_hydro.hpp"

namespace problems::literature_hydro {

template <class State>
State boundaryFlux(Domain const& d, State const& inside, int axis, int side, int line, double t) {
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
    if (d.name == "interacting_blasts" || d.name == "implosion") {
        return wall();
    }
    if (d.riemann()) {
        return inside.flux(axis);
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
    size_t tauUses = 0, samples = 0;
};

template <class State>
class Grid {
    struct Faces {
        State lo, hi;
    };
    using Field = std::vector<State>;
    Domain const d;
    bool const periodic;
    Field stage, next;
    std::vector<Faces> faces;
    std::vector<State> primitive;
    std::vector<double> gravity;

    // Piecewise linear reconstruction with a monotonized central slope.
    // Reconstruct pressure separately to avoid differencing total energies
    // in the high-Mach advection and cold disk problems.
    static State primitives(State const& s) {
        double const irho = 1 / s.getDensity();
        return State(typename State::BaseType{s[0] * irho, s[1] * irho,
            s.getDensity(), s.getPressure(irho), s.getTau()});
    }

    static State conserved(State const& q) {
        State u = q;
        u[0] *= q.getDensity();
        u[1] *= q.getDensity();
        u.setEnergy(q[3] * State::kInverseGammaMinusOne + 0.5 * (q[0] * u[0] + q[1] * u[1]));
        return u;
    }

    static Faces reconstruct(State const& prev, State const& q, State const& next) {
        State half{};
        for (int f = 0; f < State::fieldCount(); ++f) {
            double const a = q[f] - prev[f], b = next[f] - q[f];
            if ((a > 0 && b > 0) || (a < 0 && b < 0)) {
                half[f] = std::copysign(std::min({std::abs(a), std::abs(b), 0.25 * std::abs(a + b)}), a);
            }
        }
        return {conserved(q - half), conserved(q + half)};
    }

    void sweep(Field const& from, Field& to, int axis, double t, double delta,
        double weight, bool linear, Balance& budget) {
        int const n = axis == 0 ? d.nx : d.ny;
        size_t const stride = axis == 0 ? 1 : d.nx;
        for (int line = 0; line < (axis == 0 ? d.ny : d.nx); ++line) {
            size_t const base = axis == 0 ? size_t(line) * d.nx : line;
            if (linear) {
                for (int k = 0; k < n; ++k) {
                    primitive[k] = primitives(from[base + k * stride]);
                }
            }
            for (int k = 0; k < n; ++k) {
                auto const& u = from[base + k * stride];
                if (!linear || (!periodic && (k == 0 || k == n - 1))) {
                    faces[k] = {u, u};
                } else {
                    faces[k] = reconstruct(primitive[k == 0 ? n - 1 : k - 1], primitive[k],
                        primitive[k == n - 1 ? 0 : k + 1]);
                }
            }
            State const first = periodic ? solveRiemannProblem(faces[n - 1].hi, faces[0].lo, axis) :
                boundaryFlux(d, faces[0].lo, axis, -1, line, t);
            State left = first;
            for (int k = 0; k < n; ++k) {
                State const right = k + 1 < n ?
                    solveRiemannProblem(faces[k].hi, faces[k + 1].lo, axis) :
                    (periodic ? first : boundaryFlux(d, faces[k].hi, axis, 1, line, t));
                to[base + k * stride] += delta * (left - right);
                left = right;
            }
            budget.mass += weight * delta * d.volume() * (first.getDensity() - left.getDensity());
            budget.energy += weight * delta * d.volume() * (first.getEnergy() - left.getEnergy());
        }
    }

    double neighborhood(Field const& field, int i, int j) const {
        int const l = i ? i - 1 : (periodic ? d.nx - 1 : 0);
        int const r = i + 1 < d.nx ? i + 1 : (periodic ? 0 : i);
        double e = std::max(field[d.index(l, j)].getEnergy(), field[d.index(r, j)].getEnergy());
        if (d.ny > 1) {
            int const b = j ? j - 1 : (periodic ? d.ny - 1 : 0);
            int const t = j + 1 < d.ny ? j + 1 : (periodic ? 0 : j);
            e = std::max({e, field[d.index(i, b)].getEnergy(), field[d.index(i, t)].getEnergy()});
        }
        return e;
    }

    bool advanceStage(Field const& from, Field& to, double t, double dt, double weight,
        bool linear, bool finish, Balance& budget) {
        to = from;
        sweep(from, to, 0, t, dt / d.dx, weight, linear, budget);
        if (d.ny > 1) {
            sweep(from, to, 1, t, dt / d.dx, weight, linear, budget);
        }
        if (!gravity.empty()) {
            for (int j = 0; j < d.ny; ++j) {
                for (int i = 0; i < d.nx; ++i) {
                    size_t const k = d.index(i, j);
                    double const gx = dt * gravity[k] * d.x(i), gy = dt * gravity[k] * d.y(j);
                    double const work = gx * from[k][0] + gy * from[k][1];
                    to[k][0] += gx * from[k].getDensity();
                    to[k][1] += gy * from[k].getDensity();
                    to[k][3] += work;
                    budget.work += weight * work * d.volume();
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
        for (int j = 0; j < d.ny; ++j) {
            for (int i = 0; i < d.nx; ++i) {
                auto& u = to[d.index(i, j)];
                u.setTau(u.synchronizedTau(neighborhood(to, i, j)));
                double const heat = u.energyResidual(1 / u.getDensity());
                if (!std::isfinite(heat) || !std::isfinite(u.getTau())) {
                    return false;
                }
                budget.tauUses += u.useTau(heat);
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
      : d(domain), periodic(d.periodic()), stage(size_t(d.nx) * d.ny), next(stage.size()),
        faces(d.nx), primitive(d.nx), cells(stage.size()) {
        if (d.name == "keplerian_disk") {
            gravity.resize(cells.size());
        }
        for (int j = 0; j < d.ny; ++j) {
            for (int i = 0; i < d.nx; ++i) {
                size_t const k = d.index(i, j);
                cells[k] = profile<State>(d, i, j);
                if (!gravity.empty()) {
                    double const w = omega(d.x(i), d.y(j));
                    gravity[k] = -w * w;
                }
            }
        }
    }

    double advance(double t, double remaining, int order) {
        double speed = 0;
        for (auto const& s : cells) {
            double const inv = 1 / s.getDensity();
            double const sound = std::sqrt(State::kGamma * inv * s.getPressure(inv));
            double const normal = std::abs(s[0]) * inv + sound;
            speed = std::max(speed, d.ny == 1 ? normal : normal + std::abs(s[1]) * inv + sound);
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
            balance.tauUses += budget.tauUses;
            balance.samples += budget.samples;
            return dt;
        }
        throw std::runtime_error("Hydro test could not advance with positive cell means");
    }
};

}    // namespace problems::literature_hydro
