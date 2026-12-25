// Focused FV transport tests. Compile this file on its own.
#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <stdexcept>

#define main nodal_star_main
#include "nodal_star_3d.cpp"
#undef main

namespace {
void require(bool pass, char const *why) {
    if (!pass)
        throw std::runtime_error(why);
}

void packetTest(Mesh &m, Transport mode) {
    Run run(m, false, true, false);
    run.transport = mode;
    State s(m.n);
    for (int j = 0; j < N - 1; ++j) {
        auto &u = s.u[j];
        u = gas(.5 + .1 * std::cos(.2 * j));
        u[0] = .2 * u[rho];
        u[1] = -.4 * u[rho];
        u[E] += .5 * norm2(u) / u[rho];
        s.phi[j] = .2 * m.geo[j].x[0] - .8 * m.geo[j].x[1] - .3 * m.geo[j].x[2];
    }
    // Unequal LGL weights, both uphill and downhill travel, near saturation.
    TransportBudget dummy;
    run.collect(s, s, 0, {}, dummy);
    V const miss{
        .995 * double(dummy.right[0]), -.99 * double(dummy.left[1]), .98 * double(dummy.right[2])};
    run.surface.clear();
    State out = s;
    TransportBudget sum;
    run.collect(s, out, 0, miss, sum);
    run.transportMass(s, out, sum);
    std::array<long double, 6> change{};
    Impulse moment{};
    for (int j = 0; j < N; ++j) {
        auto const &u = s.u[j], &v = out.u[j];
        long double const w = m.geo[j].w;
        check(v, "packet positivity");
        if (!u[rho])
            require(v == U{}, "dry node");
        else
            require(v.energyResidual(1 / v[rho]) >= 0.099999 * u.energyResidual(1 / u[rho]),
                "thermal budget");
        for (int d = 0; d < 6; ++d)
            change[d] += w * (v[d] - u[d]);
        change[E] += w * s.phi[j] * (v[rho] - u[rho]);
        for (int d = 0; d < 3; ++d)
            moment[d] += w * m.geo[j].x[d] * (v[rho] - u[rho]);
    }
    for (auto x : change)
        require(std::abs(x) < 1.e-14, "packet conservation");
    for (int d = 0; d < 3; ++d)
        require(std::abs(moment[d] - miss[d]) < 1.e-14, "first moment");
    bool rejected = false;
    sum.missing[0] = sum.fv[0] = 2 * sum.right[0];
    out = s;
    try {
        run.transportMass(s, out, sum);
    } catch (std::domain_error const &) {
        rejected = true;
    }
    require(rejected && s.u == out.u, "insufficient capacity");
}

void cancellation(Mesh &m) {
    Run run(m, false, true, false);
    run.transport = Transport::directed;
    State s(m.n);
    for (int j = 0; j < 2 * N; ++j)
        s.u[j] = gas(1.);
    for (double scale : {1., 0.95, 1.05}) {
        State out = s;
        run.surface.clear();
        TransportBudget sum;
        V const a{0.001, -0.001, 0.001}, b{-scale * a[0], -scale * a[1], -scale * a[2]};
        run.collect(s, out, 0, a, sum);
        run.collect(s, out, N, b, sum);
        run.transportMass(s, out, sum);
        if (scale == 1.)
            require(s.u == out.u, "counterflow at zero net defect");
        Totals const in(m, s, s), after(m, out, s);
        for (int d = 0; d < 3; ++d)
            require(std::abs(after.com[d] - in.com[d] - a[d] - b[d]) < 2.e-14, "opposed requests");
    }
}
void boundaryTest(Mesh &m, Transport mode, bool hllc) {
    Run run(m, hllc, true, false);
    run.transport = mode;
    run.conserveMomentum = true;
    long double worst = 0;
    for (int sign : {-1, 1}) {
        State s(m.n), out(m.n);
        int const b = m.center / N + ((sign > 0 ? m.M - 1 : 0) - m.M / 2) * m.step[0];
        int const i = N * b + 5 + (sign > 0 ? 3 : 0) * stride[0];
        for (int d = 0; d < 3; ++d)
            for (int k = 0; k < 2; ++k)
                for (int l = 0; l < 2; ++l) {
                    auto &u = s.u[i - sign * d * stride[0] + k * stride[1] + l];
                    u = gas(.6);
                    u[0] = sign * 1.25 * u[rho];
                    u[1] = -.13 * u[rho];
                    u[E] += .5 * norm2(u) / u[rho];
                }
        m.field(s);
        Totals const before(m, s, s);
        double const dt = 1.e-4;
        run.fe(s, out, dt);
        Totals const after(m, out, s);
        Impulse dx{}, dp{};
        long double dm = after.mass - before.mass, energy = after.etot - before.etot;
        for (int d = 0; d < 3; ++d) {
            dx[d] = after.com[d] - before.com[d] - dt * before.p[d];
            dp[d] = after.p[d] - before.p[d];
        }
        for (int k = 0; k < 2; ++k)
            for (int l = 0; l < 2; ++l) {
                int const j = i + k * stride[1] + l;
                auto const flux = s.u[j].flux(0);
                long double const area = sign * dt * std::pow(m.h * Line::weights[1] / 2, 2);
                dm += area * flux[rho];
                energy += area * (flux[E] + s.phi[j] * flux[rho]);
                for (int d = 0; d < 3; ++d) {
                    dx[d] += area * flux[rho] * m.geo[j].x[d];
                    dp[d] += area * flux[d];
                }
            }
        worst = std::max({worst, magnitude(dx), magnitude(dp), std::abs(dm), std::abs(energy)});
    }
    require(worst < 1.e-13, "outflow balances");
    std::cout << " outflow=" << worst;
}

void oblique(Mesh &m, Transport mode, bool hllc) {
    Run run(m, hllc, true, false);
    run.transport = mode;
    run.conserveMomentum = true;
    State s(m.n), a(m.n), b(m.n), anchor(m.n);
    LaneEmden le;
    initialize(m, s, le, false);
    V const velocity{-.04, .06, -.03};
    for (auto &u : s.u) {
        if (!u[rho])
            continue;
        for (int d = 0; d < 3; ++d)
            u[d] = velocity[d] * u[rho];
        u[E] += .5 * norm2(u) / u[rho];
    }
    State const start = s;
    Totals const before(m, s, start);
    long double maxLag = 0;
    for (int k = 1; k <= 5; ++k) {
        run.advance(s, .08, a, b, anchor);
        Totals const now(m, s, start);
        for (int d = 0; d < 3; ++d) {
            maxLag = std::max(maxLag,
                std::abs((now.com[d] - before.com[d]) / before.mass - k * .08 * velocity[d]));
            require(std::abs(now.p[d] - before.p[d]) < 1.e-14 * before.mass, "oblique momentum");
        }
        require(std::abs(now.etot / before.etot - 1) < 1.e-13, "oblique energy");
    }
    require(maxLag < 1.e-14, "oblique transport");
    std::cout << " oblique_max_dx=" << maxLag;
}
}    // namespace
int main() {
    globalOptions.hydro.dualEnergy.pressureSwitch = 0;
    Mesh small(4), larger(8);
    std::cout << std::scientific << std::setprecision(5);
    cancellation(small);
    for (auto mode : {Transport::directed, Transport::local, Transport::pooled}) {
        packetTest(small, mode);
        for (bool hllc : {false, true}) {
            std::cout << (mode == Transport::directed     ? "directed " :
                                 mode == Transport::local ? "local " :
                                                            "pooled ")
                      << (hllc ? "HLLC" : "LLF");
            boundaryTest(small, mode, hllc);
            oblique(larger, mode, hllc);
            std::cout << std::endl;
        }
    }
}
