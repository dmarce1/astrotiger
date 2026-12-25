// Standalone tests of the optional conservative face-neighbor fallback.
#include <algorithm>
#include <cmath>
#include <iostream>
#include <limits>
#include <stdexcept>

#define main nodal_star_main
#include "nodal_star_3d.cpp"
#undef main

namespace {
void require(bool ok, char const *why) {
    if (!ok)
        throw std::runtime_error(why);
}

// Two dry cells share a single donor. A diagonal gas cell must not participate.
void dry(Mesh &m, double amount, bool feasible, bool cold = false) {
    int const mid = N + 21, far = N * (m.step[0] + m.step[1]) + 21;
    Gas u(m.n);
    u[mid] = gas(1.);
    u[mid][0] = .5;
    u[mid][E] += .125;
    if (cold)
        u[mid][E] = std::nextafter(.125, 1.);
    u[far] = gas(1.);
    Gas const old = u;
    Values floors(m.n);
    HeatExchange faces(&floors);
    EnergyAudit audit;
    long double target = 0;
    for (int base = 0; base < m.n; base += N) {
        WorkBudget budget;
        for (int j = 0; j < N; ++j) {
            int const i = base + j;
            double const c = i == 0 || i == 2 * N ? amount : 0;
            target += m.geo[i].w * static_cast<long double>(c);
            budget.propose(u[i], j, c, audit);
        }
        budget.finish(m, u, base, audit, HeatPhase::work, &faces);
    }
    require(faces.pending.size() == 2, "wrong number of face requests");
    try {
        faces.settle(m, u, audit, HeatPhase::work);
    } catch (InsufficientHeat const &e) {
        require(!feasible && e.phase == HeatPhase::work, "unexpected capacity failure");
        require(u[mid][E] >= floors[mid] && u[far] == old[far], "capacity reused");
        return;
    }
    require(feasible && audit.exchanges == 2, "infeasible exchange accepted");
    for (int i = 0; i < m.n; ++i) {
        check(u[i], "dry exchange");
        require(u[i][E] >= floors[i], "donor reserve");
        if (i != mid)
            require(u[i] == old[i], "non-donor changed");
    }
    long double const delta = m.geo[mid].w * (static_cast<long double>(u[mid][E]) - old[mid][E]);
    require(std::abs(delta - target) < 2.e-16L * m.geo[mid].w, "weighted dry balance");
    require(audit.unmatched < 2.e-16L * m.geo[mid].w, "exchange roundoff");
    u[mid][E] = old[mid][E];
    require(u[mid] == old[mid], "donor non-energy change");
}

void mixed(Mesh &m, bool reverse) {
    Run sim(m, true, true, false);
    sim.neighborHeat = true;
    State a(m.n), b(m.n), out(m.n);
    int const donor = (reverse ? 0 : N) + 21, wet = reverse ? N : 0;
    a.u[donor] = b.u[donor] = gas(1.);
    b.u[wet] = gas(.1);
    b.u[wet][1] = .025 * b.u[wet][rho];
    b.u[wet][E] += .5 * norm2(b.u[wet]) / b.u[wet][rho];
    b.phi[wet] = -10.;
    b.g[wet] = {.125, .25, 1.};
    for (double t : {.9, .4, .6}) {
        State alias = b;
        sim.mix(a, b, t, out);
        sim.mix(a, alias, t, alias);
        require(alias.u == out.u && alias.phi == out.phi && alias.g == out.g, "RK alias");
        Totals const initial(m, a, a), final(m, b, a), blended(m, out, a);
        long double const target = (1 - t) * initial.etot + t * final.etot;
        require(std::abs(blended.etot - target) < 4.e-16L * initial.etot, "RK total energy");
        require(out.u[donor][E] < a.u[donor][E], "missing donor debit");
        for (int i = 0; i < m.n; ++i) {
            auto u = out.u[i];
            check(u, "RK exchange");
            U const v = a.u[i] + t * (b.u[i] - a.u[i]);
            require(u[E] >= v[E] - .900000000000001 * v.energyResidual(v[rho] ? 1 / v[rho] : 0),
                "RK floor");
            u[E] = v[E];
            require(u == v, "RK non-energy change");
        }
    }
    require(sim.stats.mixing.exchanges == 6, "bypassed face exchange");
    sim.neighborHeat = false;
    try {
        sim.mix(a, b, .6, out);
        require(false, "control should fail");
    } catch (InsufficientHeat const &e) {
        require(e.phase == HeatPhase::mixing, "wrong control rejection");
    }
}
}    // namespace
int main() {
    globalOptions.hydro.dualEnergy.pressureSwitch = 0;
    Mesh m(4);
    dry(m, -.05, true);
    dry(m, .05, true);
    dry(m, -33., true);
    dry(m, -40., false);
    dry(m, 10., false);
    dry(m, -.05, false, true);
    mixed(m, false);
    mixed(m, true);
    std::cout << "Passed weighted exchanges, zero-mass debt and surplus, shared and cold donors, "
                 "infeasible neighborhoods, RK energy, field invariants and in-place mixes.\n";
}
