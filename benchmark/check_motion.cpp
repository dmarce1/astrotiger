// Standalone checks of the moving Cartesian stellar surface. Link with FFTW.
#include <algorithm>
#include <array>
#include <cmath>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>

#define main nodal_star_main
#include "nodal_star_3d.cpp"
#undef main

namespace {
void require(bool ok, char const *why) {
    if (!ok)
        throw std::runtime_error(why);
}

void uniformFlux() {
    U q = gas(.74);
    q = shiftNormal(shiftNormal(q, 0, -.31), 2, .19);
    Gas const column(4, q);
    auto const target = advectiveDensity(column, 0, 1);
    for (double const speed : {-.17, .13}) {
        for (int j = 0; j < 3; ++j) {
            require(target[j] == q[rho], "constant density");
            auto const packet = driftPacket(q, q, target[j], j, speed, 0.);
            auto const dry =
                driftPacket(speed > 0 ? U{} : q, speed > 0 ? q : U{}, target[j], j, speed, 0.);
            require(dry == U{}, "vacuum donor");
            for (int axis = 0; axis < 3; ++axis) {
                auto const w = shiftNormal(q, axis, -speed);
                for (bool hllc : {false, true}) {
                    U const f = shiftNormal(riemann(w, w, axis, hllc), axis, speed) + packet;
                    for (int d = 0; d < U::kFields; ++d)
                        require(std::abs(f[d] - q.flux(axis)[d]) < 1.e-14, "inconsistent flux");
                }
            }
        }
    }
}

void diluteFlux() {
    // Both positive traces have reciprocals outside the double range.
    constexpr double scale = 0x1p-1030;
    U const q = shiftNormal(gas(.75), 0, .23);
    require(std::abs(pressure(scale * q) / scale - pressure(q)) < 1.e-12, "dilute pressure");
    check(scale * q, "dilute positivity");
    for (bool hllc : {false, true}) {
        for (auto const &r : {U{}, shiftNormal(gas(.5), 0, -.1)}) {
            auto const f = riemann(scale * q, scale * r, 0, hllc);
            auto const exact = riemann(q, r, 0, hllc);
            require(f[rho] > 0, "lost dilute mass flux");
            for (int d = 0; d < U::kFields; ++d)
                require(std::abs(f[d] / scale - exact[d]) < 1.e-12, "dilute flux scaling");
        }
    }
}

void budgets(bool neighbor) {
    Mesh m(4);
    State s(m.n), out(m.n);
    int const i = 0, k = (neighbor ? N : 0) + 21;
    s.u[k] = gas(1.);
    s.phi[i] = -.9;
    s.phi[k] = -.3;
    Run run(m, true, true, false);
    run.moving.resize(m.n);
    for (bool wet : {false, true}) {
        s.u[i] = wet ? gas(.5) : U{};
        out = s;
        out.u[i] = -.01 * shiftNormal(gas(.25), 1, -.15);
        auto integral = [&] {
            std::array<long double, U::kFields + 3> z{};
            for (int n : {i, k}) {
                auto const &u = out.u[n];
                long double const w = m.geo[n].w;
                for (int d = 0; d < U::kFields; ++d)
                    z[d] += w * u[d];
                z[E] += w * s.phi[n] * u[rho];
                for (int d = 0; d < 3; ++d)
                    z[U::kFields + d] += w * m.geo[n].x[d] * u[rho];
            }
            return z;
        };
        V miss{};
        auto const before = integral();
        run.pending.clear();
        run.redistribute(s, out, 0, i, miss);
        if (neighbor) {
            require(run.pending.size() == 1, "missing FV remainder");
            TransportBudget sum{};
            run.settleRemainders(s, out, sum);
            require(run.predicted[k] == out.u[k][rho], "stale density bound");
            require(sum.missing == sum.fv, "inconsistent first moment");
            for (int d = 0; d < 3; ++d)
                miss[d] = double(sum.fv[d]);
        }
        auto const after = integral();
        require(out.u[i] == (neighbor ? U{} : s.u[i]), "rollback");
        check(out.u[k], "inadmissible receiver");
        for (int d = 0; d < U::kFields; ++d)
            require(std::abs(after[d] - before[d]) < 3.e-16L, "lost gas or energy");
        for (int d = 0; d < 3; ++d) {
            int const a = U::kFields + d;
            require(std::abs(after[a] - before[a] + miss[d]) < 1.e-15L, "lost mass moment");
        }
    }
    require(run.stats.neighborTransfers == (neighbor ? 2 : 0), "neighbor accounting");
    s.u[k] = U{};
    out = s;
    out.u[i][rho] = -.1;
    V miss{};
    run.pending.clear();
    try {
        run.redistribute(s, out, 0, i, miss);
        TransportBudget sum{};
        run.settleRemainders(s, out, sum);
        throw std::runtime_error("unsupported withdrawal accepted");
    } catch (InvalidPredictor const &) {
    }
}

void diluteTransfer() {
    Mesh m(4);
    State s(m.n), out(m.n);
    Run run(m, true, true, false);
    run.moving.resize(m.n);
    double constexpr low = Run::mixDensity;
    require(std::isfinite(1. / (low - .9 * low)), "unsafe standalone RK mix");
    // A positive trace too dilute for the next mix cannot use the heat-only
    // path or merge into a receiver which itself would remain too dilute.
    int constexpr k = N + 21;
    out.u[0] = (.25 * low) * gas(1.);
    out.u[k] = (.5 * low) * gas(1.);
    V miss{};
    run.redistribute(s, out, 0, 0, miss);
    require(run.pending.size() == 1 && out.u[0] == U{}, "lost dilute trace");
    TransportBudget sum{};
    try {
        run.settleRemainders(s, out, sum);
        throw std::runtime_error("unsafe dilute merge");
    } catch (InvalidPredictor const &) {
    }
    out.u[k] = (2 * low) * gas(1.);
    run.settleRemainders(s, out, sum);
    require(out.u[k][rho] > 2 * low, "missed dilute merge");
}

void courantTransfer() {
    Mesh m(4);
    State s(m.n);
    Run run(m, true, true, false);
    run.conserveAngular = run.conserveMomentum = true;
    run.moving.resize(m.n);
    double const dt = m.h / 50;
    double const bound = run.specificEnergyLimit(dt);
    require(std::abs(bound - .87890625) < 1.e-14, "wrong Courant limit");
    // Off-center fast and hot packets, on nodes with different weights.
    for (int i = 0; i < m.n; i += N)
        s.u[i] = gas(.7);
    s.u[7] = shiftNormal(1.e-6 * gas(.5), 1, -12.);
    s.u[21] = 1.e-6 * gas(.5);
    s.u[21][E] *= 100;
    m.field(s);
    State out = s;
    run.project(s, out, {}, {}, dt);
    require(run.stats.limitedSpeeds == 2 && run.stats.returnedEnergy > 0, "missed packet");
    require(run.stats.faceReturns == 0 && run.stats.faceEnergy == 0, "unneeded face return");
    for (int i = 0; i < m.n; ++i) {
        auto const &u = out.u[i];
        if (i >= N)
            require(u[E] == s.u[i][E], "nonlocal energy deposit");
        check(u, "Courant transfer");
        require(u[rho] == s.u[i][rho] && u[tau] == s.u[i][tau] && out.phi[i] == s.phi[i],
            "moved mass, tracer or potential");
        if (!u[rho])
            continue;
        require(u[E] <= bound * u[rho] * (1 + 1.e-14), "unbounded energy");
        double const speed = waves(u, 0) + waves(u, 1) + waves(u, 2);
        require(dt * run.invWidth[0] * speed <= .9 + 1.e-14, "Courant number");
    }
    Metrics z;
    z.update(m, out, Totals(m, out, s), s, Totals(m, s, s));
    require(z.massBalance == 0 && z.energyBalance < 1.e-14 && z.balance < 1.e-14 &&
            z.angular < 1.e-13, "Courant transfer lost conservation");
    // With no spare energy capacity, the normal rejection path must remain active.
    out = s;
    try {
        run.project(s, out, {}, {}, dt * 2);
        throw std::runtime_error("unpayable transfer accepted");
    } catch (std::domain_error const &e) {
        require(std::string(e.what()) == "Courant capacity", "unexpected rejection");
    }
}

// Both donors can reach the middle element, but the remote sink is
// diagonal to each donor. It must never receive a relayed energy return.
void localHeat() {
    Mesh m(4);
    Run run(m, true, true, false);
    run.conserveAngular = run.conserveMomentum = true;
    run.moving.resize(m.n);
    State s(m.n);
    int const mid = N * (m.step[0] + m.step[1] + 1);
    int const a = mid - N, b = mid + N, other = mid + N * m.step[1];
    for (int i : {a, b, mid, other})
        s.u[i] = gas(1.);
    // Give the diagonal sink ample capacity in both trials.
    s.u[other] *= 50.;
    double const dt = m.h / 50;
    double const ceiling = run.specificEnergyLimit(dt);
    double const target = .9 * ceiling;
    for (bool saturated : {false, true}) {
        s.u[a][E] = target + .04;
        s.u[b][E] = target + .03;
        s.u[mid][E] = target - (saturated ? .01 : .12);
        State out = s;
        run.stats = {};
        run.project(s, out, {}, {}, dt);
        require(run.stats.faceReturns == 2 && run.stats.faceEnergy > 0, "face accounting");
        require(run.stats.saturated == (saturated ? 2 : 0), "reserve accounting");
        double const share = saturated ? .015 : 0.;
        require(std::abs(out.u[a][E] - target - share) < 1.e-15 &&
                std::abs(out.u[b][E] - target - share) < 1.e-15 &&
                std::abs(out.u[mid][E] - target - (saturated ? .03 : -.05)) < 1.e-15,
            "overlapping energy requests");
        long double balance = 0;
        for (int i = 0; i < m.n; ++i) {
            auto const &u = out.u[i];
            check(u, "patch positivity");
            if (i != a && i != mid && i != b)
                require(u == s.u[i], "energy relayed beyond a face");
            require(u[E] <= ceiling * u[rho], "reserve overdraw");
            balance += m.geo[i].w * (static_cast<long double>(u[E]) - s.u[i][E]);
        }
        require(std::abs(balance) < 1.e-15 * m.geo[mid].w, "patch energy imbalance");
    }
    // Even with ample distant room, an overlapping overdraw must fail.
    s.u[mid][E] = target;
    s.u[a][E] = s.u[b][E] = target + .12;
    State out = s;
    try {
        run.project(s, out, {}, {}, dt);
        throw std::runtime_error("distant sink used");
    } catch (std::domain_error const &e) {
        require(std::string(e.what()) == "Courant capacity", "unexpected overdraw rejection");
    }
}

void oblique() {
    Mesh m(8);
    State s(m.n), model(m.n), a(m.n), b(m.n), anchor(m.n);
    initialize(m, s, LaneEmden{}, false, {.03, .06, .06});
    V const v{-.07, .05, .04};
    for (auto &u : s.u)
        for (int d = 0; d < 3; ++d)
            u = shiftNormal(u, d, v[d]);
    // A thermal disturbance away from the core must survive the fit.
    int const i = m.center + 21;
    State const control = s;
    s.u[i][E] *= 1.01;
    auto const fit = recover(m, StarIntegrals(m, s.u), model);
    Totals const initial(m, s, s);
    for (bool hllc : {false, true}) {
        auto evolve = [&](Run &run, State &live) {
            run.setReference(model, fit.spin);
            run.conserveAngular = run.conserveMomentum = run.neighborHeat = true;
            run.transport = Transport::directed;
            for (int j = 0; j < 4; ++j)
                run.advance(live, .08, a, b, anchor);
        };
        Run run(m, hllc, true, false);
        State live = s, quiet = control;
        evolve(run, quiet);
        evolve(run, live);
        for (auto const &u : live.u)
            check(u, "oblique positivity");
        require(std::abs(live.time - .32) < 1.e-14, "wrong RK time");
        require(std::abs(live.u[i][E] - quiet.u[i][E]) > 1.e-10, "erased perturbation");
        require(live.u[i][rho] != quiet.u[i][rho], "no response to pressure perturbation");
        Totals const final(m, live, s);
        Metrics z;
        z.update(m, live, final, s, initial);
        require(z.massBalance < 1.e-14 && z.energyBalance < 1.e-14 && z.balance < 1.e-14 &&
                z.angular < 1.e-13,
            "oblique conservation");
        for (int d = 0; d < 3; ++d) {
            require(std::abs(run.drift[d] - v[d]) < 1.e-14, "wrong drift");
            auto const dx = final.com[d] / final.mass - initial.com[d] / initial.mass;
            require(std::abs(dx - live.time * v[d]) < 1.e-9, "centroid drift");
        }
        std::cout << (hllc ? "HLLC" : "LLF") << " oblique energy " << z.energyBalance << " impulse "
                  << z.balance << " torque " << z.angular << " fallback " << run.stats.fallbacks
                  << '\n';
    }
}
}    // namespace

int main() {
    globalOptions.hydro.dualEnergy.pressureSwitch = 0;
    uniformFlux();
    diluteFlux();
    budgets(false);
    budgets(true);
    diluteTransfer();
    courantTransfer();
    localHeat();
    oblique();
}
