// Standalone checks for conservation of arbitrary angular impulse and torque.
#include <algorithm>
#include <array>
#include <cmath>
#include <iostream>
#include <stdexcept>

#define main nodal_star_main
#include "nodal_star_3d.cpp"
#undef main

namespace {
void require(bool ok, char const *why) {
    if (!ok)
        throw std::runtime_error(why);
}

// Independent weighted sums in a freely chosen coordinate frame.
struct Change {
    Impulse p{}, l{};
    void add(V const &x, long double w, auto const &u) {
        for (int a = 0; a < 3; ++a) {
            int const b = (a + 1) % 3, c = (a + 2) % 3;
            p[a] += w * u[a];
            l[a] +=
                w * (static_cast<long double>(x[b]) * u[c] - static_cast<long double>(x[c]) * u[b]);
        }
    }
    void checkState(Mesh const &m, State const &s, State const &out) {
        for (int i = 0; i < m.n; ++i) {
            check(out.u[i], "admissibility");
            add(m.geo[i].x, m.geo[i].w, out.u[i] - s.u[i]);
        }
        require(magnitude(p) < 1.e-14L && magnitude(l) < 1.e-14L, "vector conservation");
    }
};

void patch(Mesh &m) {
    State s(m.n);
    for (int i : {0, 1, 4, 16, 21, 25, 33, 41})
        s.u[i] = gas(.6 + .01 * i);
    Run run(m, false, true, false);
    run.conserveAngular = true;
    std::array<V, N> want{};
    double peak = 0;
    for (int i = 0; i < N; ++i) {
        if (!s.u[i][rho])
            continue;
        V const &x = m.geo[i].x;
        want[i] = {.1 + .13 * x[2] + .21 * x[1], -.07 - .21 * x[0] - .14 * x[2],
            .2 + .14 * x[1] - .13 * x[0]};
        peak = std::max(peak, std::sqrt(norm2(want[i])));
    }
    Change target;
    for (int i = 0; i < N; ++i) {
        auto const &u = s.u[i];
        if (!u[rho])
            continue;
        double const slack = .9 * u[E] * std::sqrt(.5 * u[rho] / u[E]);
        for (double &x : want[i])
            x *= .99 * slack / peak;
        target.add(m.geo[i].x, -m.geo[i].w, want[i]);
    }
    State out = s;
    run.project(s, out, target.p, target.l);
    require(std::abs(run.stats.momentum.peakUsage - .99) < 1.e-13, "wrong projection strength");
    for (int i = 0; i < m.n; ++i) {
        auto const &a = s.u[i], &b = out.u[i];
        if (!a[rho])
            require(b == U{}, "changed vacuum");
        else {
            require(a[rho] == b[rho] && a[E] == b[E] && a[tau] == b[tau], "nonmomentum variable");
            require(b.energyResidual(1 / b[rho]) >= .1 * a[E], "thermal reserve");
            for (int d = 0; d < 3; ++d)
                require(std::abs(b[d] - want[i][d]) < 1.e-13, "wrong impulse");
        }
    }
    target.checkState(m, s, out);
    // Usable support on a line has no moment about the line.
    State line(m.n);
    line.u[0] = gas(.4);
    line.u[3] = gas(1.);
    State copy = line;
    Change couple;
    couple.l = {.0002L, -.0003L, 0};
    run.project(line, copy, {}, couple.l);
    couple.checkState(m, line, copy);
    for (auto const &bad : {Impulse{0, 0, .0001L}, Impulse{0, 1, 0}}) {
        copy = line;
        try {
            run.project(line, copy, {}, bad);
            require(false, "accepted infeasible impulse");
        } catch (std::domain_error const &) {
        }
    }
    // A single off-center node can balance a force but no pure torque.
    State point(m.n);
    point.u[21] = gas(.73);
    copy = point;
    try {
        run.project(point, copy, {}, {1.e-7L, 0, 0});
        require(false, "accepted single-point torque");
    } catch (std::domain_error const &) {
    }
    // Include the lost momentum of a node which dried during the stage.
    State wet = s;
    wet.u[2] = gas(.2);
    wet.u[2][2] = .0001;
    out = s;
    run.project(wet, out, {}, {});
    Change dry;
    dry.checkState(m, wet, out);
    State empty(m.n);
    copy = empty;
    run.project(empty, copy, {}, {});
    require(copy.u == empty.u, "vacuum projection");
}
void predictorHeat(Mesh &m) {
    // A failed predictor with a wet neighbor. Check the actual energy
    // exchanged and every non-energy component, including a hot donor.
    State out(m.n);
    out.u[1] = gas(.1);
    out.u[1][0] = .04;
    out.u[N + 21] = gas(1.);
    Gas const old = out.u;
    HeatExchange exchange(&out.phi);
    EnergyAudit audit;
    for (int base = 0; base < m.n; base += N) {
        WorkBudget budget;
        for (int j = 0; j < N; ++j)
            budget.propose(out.u[base + j], j, 0, audit, true);
        budget.finish(m, out.u, base, audit, HeatPhase::predictor, &exchange);
    }
    exchange.settle(m, out.u, audit, HeatPhase::predictor);
    require(audit.exchanges == 1 && out.u[N + 21][E] < old[N + 21][E], "predictor heat donor");
    long double change = 0;
    for (int i = 0; i < m.n; ++i) {
        auto u = out.u[i];
        check(u, "predictor heat");
        change += m.geo[i].w * (static_cast<long double>(u[E]) - old[i][E]);
        u[E] = old[i][E];
        require(u == old[i], "predictor changed mass or momentum");
    }
    require(std::abs(change) < 2.e-16L, "predictor energy");
    // A sonic vacuum trace scales with gas density even when m^2 underflows.
    U a = gas(.8);
    a[1] = .52 * a[rho];
    a[E] += .5 * norm2(a) / a[rho];
    auto b = a;
    b *= 1.e-190;
    auto const fa = fan(a, 0, 1), fb = fan(b, 0, 1);
    for (int d = 0; d < 6; ++d)
        require(std::abs(fa[d] - fb[d] * 1.e190) < 1.e-14, "thin vacuum fan");
}

void boundary(Mesh &m, bool hllc) {
    Run run(m, hllc, true, false);
    run.conserveAngular = run.conserveMomentum = run.neighborHeat = true;
    long double peak = 0;
    for (int axis = 0; axis < 3; ++axis)
        for (int sign : {-1, 1}) {
            State s(m.n), out(m.n), b(m.n), anchor(m.n);
            int const side = sign > 0 ? m.M - 1 : 0;
            int const base = m.center + (side - m.M / 2) * m.step[axis] * N;
            int const a = (axis + 1) % 3, c = (axis + 2) % 3;
            int const i = base + (sign > 0 ? 3 : 0) * stride[axis] + stride[a] + stride[c];
            for (int j = 0; j < 2; ++j)
                for (int k = 0; k < 2; ++k)
                    for (int l = 0; l < 2; ++l) {
                        auto &u = s.u[i + j * stride[a] + k * stride[c] - sign * l * stride[axis]];
                        u = gas(.6);
                        u[axis] = sign * 1.25 * u[rho];
                        u[a] = .15 * u[rho];
                        u[c] = -.13 * u[rho];
                        u[E] += .5 * norm2(u) / u[rho];
                    }
            m.field(s);
            double const dt = 1.e-4;
            run.fe(s, out, dt);
            Change expected;
            for (int j = 0; j < 2; ++j)
                for (int k = 0; k < 2; ++k) {
                    int const node = i + j * stride[a] + k * stride[c];
                    expected.add(m.geo[node].x, sign * dt * std::pow(m.h * Line::weights[1] / 2, 2),
                        s.u[node].flux(axis));
                }
            for (int d = 0; d < 3; ++d)
                require(std::abs(expected.l[d] - out.escapedL[d]) < 1.e-17L, "boundary torque");
            expected.checkState(m, s, out);
            State const start = s;
            run.advance(s, dt, out, b, anchor);
            Change rk{s.escaped, s.escapedL};
            require(magnitude(rk.l) > 0, "missing RK torque");
            rk.checkState(m, start, s);
            peak = std::max(peak, magnitude(rk.l));
        }
    std::cout << (hllc ? "HLLC" : "LLF") << " six-face RK angular residual " << peak << '\n';
}
}    // namespace
int main() {
    globalOptions.hydro.dualEnergy.pressureSwitch = 0;
    Mesh m(4);
    patch(m);
    predictorHeat(m);
    boundary(m, false);
    boundary(m, true);
}
