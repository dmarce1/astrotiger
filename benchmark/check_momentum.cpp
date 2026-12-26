// Standalone checks of the constrained impulse and the open-box balance.
#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <stdexcept>

#define main nodal_star_main
#include "nodal_star_3d.cpp"
#undef main

namespace {
void require(bool ok, char const *what) {
    if (!ok)
        throw std::runtime_error(what);
}
long double residual(Mesh const &m, State const &start, State const &end) {
    Totals const a(m, start, start), b(m, end, start);
    Impulse err{};
    for (int d = 0; d < 3; ++d)
        err[d] = b.p[d] - a.p[d] + end.escaped[d] - start.escaped[d];
    return magnitude(err) / a.mass;
}
void capacityTest(Mesh &m) {
    Run run(m, false, true, false);
    // The impulse bound here assumes no simultaneous torque constraint.
    run.conserveAngular = false;
    State s(m.n);
    s.u[0] = gas(0.9);
    s.u[21] = gas(1.);
    s.u[1] = gas(1.);
    s.u[1][0] = 1;
    s.u[1][E] = std::nextafter(.5, 1.);
    s.u[22] = gas(1.e-18);
    long double room = 0;
    for (int i = 0; i < N; ++i) {
        auto const &u = s.u[i];
        if (!u[rho])
            continue;
        room += m.geo[i].w * .9L * u.energyResidual(1 / u[rho]) / std::sqrt(2.L * u[E] / u[rho]);
    }
    State out = s;
    // A non-axis-aligned impulse using 99 percent of the certified capacity.
    out.escaped = {.99L * room / 3, -.99L * room * 2 / 3, .99L * room * 2 / 3};
    run.project(s, out, out.escaped);
    for (int i = 0; i < m.n; ++i) {
        auto const &u = s.u[i], &v = out.u[i];
        require(u[E] == v[E] && u[tau] == v[tau] && u[rho] == v[rho],
            "energy, tracer or density changed");
        if (!u[rho])
            require(v == U{}, "touched dry node");
        else
            require(
                v.energyResidual(1 / v[rho]) >= .1 * u.energyResidual(1 / u[rho]), "heat reserve");
    }
    require(residual(m, s, out) < 1.e-15 && std::abs(run.stats.momentum.peakUsage - .99) < 1.e-14,
        "weighted impulse");
    // Push in the direction of a large velocity, close to the heat bound.
    State fast(m.n);
    fast.u[21] = gas(1.);
    fast.u[21][0] = 20;
    fast.u[21][E] += 200;
    State faster = fast;
    faster.escaped[0] = -.999L * m.geo[21].w * .9L * .6L / std::sqrt(2.L * fast.u[21][E]);
    run.project(fast, faster, faster.escaped);
    double const heat = faster.u[21].energyResidual(1.);
    require(heat >= .06 && heat < .062 && residual(m, fast, faster) < 3.e-15,
        "aligned near-capacity impulse");
    bool failed = false;
    out = s;
    try {
        run.project(s, out, {2 * room, 0, 0});
    } catch (std::domain_error const &) {
        failed = true;
    }
    require(failed && out.u == s.u, "infeasible impulse");
    State dry(m.n), copy = dry;
    run.project(dry, copy, {});
    require(copy.u == dry.u, "dry box");
}
void boundaryTest(Mesh &m, bool hllc) {
    Run run(m, hllc, true, false);
    run.conserveAngular = false;
    run.transport = Transport::original;
    long double worst = 0, energy = 0, mass = 0;
    for (int a = 0; a < 3; ++a)
        for (int sign : {-1, 1}) {
            State start(m.n), out(m.n);
            int const i = (m.center / N + ((sign > 0 ? m.M - 1 : 0) - m.M / 2) * m.step[a]) * N +
                21 + (sign > 0 ? 2 : -1) * stride[a];
            auto &u = start.u[i];
            u = gas(0.5);
            u[(a + 1) % 3] = .18 * u[rho];
            u[(a + 2) % 3] = -.13 * u[rho];
            u[a] = sign * 1.2 * u[rho];
            u[E] += .5 * norm2(u) / u[rho];
            m.field(start);
            double const dt = .001;
            // Supersonic outward flow has the physical Euler flux. Integrate
            // the two transverse LGL directions independently of the driver.
            U const flux = u.flux(a);
            long double const face = sign * dt * std::pow(m.h * Line::weights[1] / 2, 2);
            run.fe(start, out, dt);
            for (int d = 0; d < 3; ++d)
                require(
                    std::abs(out.escaped[d] / (face * flux[d]) - 1) < 1.e-13, "outflow impulse");
            Totals const t0(m, start, start), t1(m, out, start);
            worst = std::max(worst, residual(m, start, out));
            mass = std::max(mass, std::abs(t1.mass - t0.mass + face * flux[rho]) / t0.mass);
            energy = std::max(energy,
                std::abs(t1.etot - t0.etot + face * (flux[E] + start.phi[i] * flux[rho])) /
                    std::abs(t0.etot));
            State s = start, b(m.n), anchor(m.n);
            run.advance(s, dt, out, b, anchor);
            require(magnitude(s.escaped) > 0, "no RK outflow");
            worst = std::max(worst, residual(m, start, s));
        }
    require(std::max({worst, mass, energy}) < 1.e-13L, "open box");
    std::cout << " boundary_p=" << worst << " boundary_e=" << energy << " boundary_m=" << mass;
}
void oblique(Mesh &m, bool hllc) {
    Run run(m, hllc, true, false);
    run.conserveAngular = false;
    run.transport = Transport::original;
    State s(m.n), a(m.n), b(m.n), anchor(m.n);
    LaneEmden le;
    initialize(m, s, le, false);
    for (auto &u : s.u) {
        if (!u[rho])
            continue;
        u[0] = -.04 * u[rho];
        u[1] = .06 * u[rho];
        u[2] = -.03 * u[rho];
        u[E] += .5 * norm2(u) / u[rho];
    }
    State const start = s;
    for (int k = 0; k < 3; ++k)
        run.advance(s, .08, a, b, anchor);
    long double const p = residual(m, start, s);
    long double const e = std::abs(Totals(m, s, start).etot / Totals(m, start, start).etot - 1);
    require(p < 1.e-14 && e < 1.e-13 && run.stats.momentum.peakDefect > 1.e-8, "oblique");
    std::cout << " oblique_p=" << p << " oblique_e=" << e;
}
}    // namespace
int main() {
    globalOptions.hydro.dualEnergy.pressureSwitch = 0;
    std::cout << std::scientific << std::setprecision(6);
    Mesh small(4), large(8);
    capacityTest(small);
    for (bool hllc : {false, true}) {
        std::cout << (hllc ? "HLLC" : "LLF");
        boundaryTest(small, hllc);
        oblique(large, hllc);
        std::cout << std::endl;
    }
}
