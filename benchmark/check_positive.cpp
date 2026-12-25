// Standalone tests of the free-surface benchmark's stage energy corrections.
#include <array>
#include <cmath>
#include <iostream>
#include <limits>
#include <stdexcept>

#define main nodal_star_main
#include "nodal_star_3d.cpp"
#undef main

namespace {
void require(bool ok, char const *what) {
    if (!ok)
        throw std::runtime_error(what);
}

void testBudget(Mesh const &m) {
    Gas s(N);
    s[0] = gas(1.);
    s[1] = gas(0.9);
    s[21] = gas(1.);
    s[22] = gas(0.7);
    s[0][0] = 0.5;
    s[0][E] += 0.125;
    auto const old = s;
    auto apply = [&](std::array<double, N> const &c, bool predictor = false) {
        WorkBudget budget;
        EnergyAudit audit;
        auto const initial = s;
        long double scale = 0, residual = 0;
        for (int j = 0; j < N; ++j)
            budget.propose(s[j], j, c[j], audit, predictor);
        budget.finish(m, s, 0, audit);
        for (int j = 0; j < N; ++j) {
            auto u = s[j];
            check(u, "inadmissible output");
            require(u[E] >= budget.floor[j], "energy reserve");
            long double const w = m.geo[j].w;
            residual += w * (static_cast<long double>(u[E]) - initial[j][E] - c[j]);
            scale += w * (std::abs(initial[j][E]) + std::abs(c[j]));
            u[E] = initial[j][E];
            require(u == initial[j], "nonenergy field changed");
        }
        require(std::abs(residual) <= 4 * std::numeric_limits<double>::epsilon() * scale,
            "element balance");
        return audit;
    };
    require(std::abs(m.geo[21].w / m.geo[0].w - 125) < 1.e-12, "quadrature ratio");
    std::array<double, N> c{};
    c[0] = -0.61;
    c[1] = -0.43;
    c[2] = 0.02;
    auto a = apply(c);
    require(a.blocks == 1 && a.deficits == 2 && a.nonpositive == 1 && s[2] == U{} &&
            s[21][E] < old[21][E] && s[22][E] < old[22][E],
        "weighted repair");
    s = old;
    c = {};
    c[3] = 0.05;
    a = apply(c);
    require(a.blocks == 1 && s[3] == U{} && s[21][E] > old[21][E], "dry surplus");
    s = old;
    c[3] = -0.05;
    a = apply(c);
    require(a.blocks == 1 && s[3] == U{} && s[21][E] < old[21][E], "dry deficit");
    c = {};
    s = old;
    s[0][E] = std::nextafter(0.125, 1.);
    auto const cold = s;
    require(apply(c).blocks == 0 && s == cold, "inactive cold state changed");
    c[0] = -1.e-8;
    require(apply(c).blocks == 1 && s[0][E] > 0.125, "cold recovery");
    c = {};
    s = old;
    s[0][E] = 0.12;
    require(apply(c, true).nonpositive == 1 && s[0][E] > 0.125, "transport rescue");
    for (int k = 0; k < 3; ++k) {
        c = {};
        s = old;
        if (k == 0)
            c[21] = -20;
        if (k == 1)
            c[2] = std::numeric_limits<double>::quiet_NaN();
        if (k == 2)
            s[0][rho] = -1;
        bool rejected = false;
        try {
            apply(c);
        } catch (std::domain_error const &) {
            rejected = true;
        }
        require(rejected, "bad input or insufficient budget accepted");
    }
}

void testMix(Mesh &m) {
    Run sim(m, true, true, false);
    State a(m.n), b(m.n), out(m.n);
    a.u[21] = b.u[21] = gas(1.);
    b.u[0] = gas(0.1);
    b.phi[0] = -10.;
    b.g[0] = {0.125, 0.25, 1.};
    for (double t : {0.9, 0.4, 0.6}) {
        State inPlace = b;
        sim.mix(a, b, t, out);
        sim.mix(a, inPlace, t, inPlace);
        require(inPlace.u == out.u && inPlace.phi == out.phi && inPlace.g == out.g, "mix alias");
        Totals const start(m, a, a), end(m, b, a), combined(m, out, a);
        long double const err = combined.etot - ((1 - t) * start.etot + t * end.etot);
        require(std::abs(err) < 4.e-16L * std::abs(start.etot), "RK energy identity");
    }
    require(sim.stats.mixing.blocks == 6, "mix limiter bypassed");
}
}    // namespace
int main() {
    globalOptions.hydro.dualEnergy.pressureSwitch = 0;
    Mesh m(4);
    testBudget(m);
    testMix(m);
    std::cout << "Passed weighted transfers, dry and cold states, rejection, predictor, RK energy "
                 "and aliasing.\n";
}
