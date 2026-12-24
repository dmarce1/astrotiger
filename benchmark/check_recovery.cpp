// Build standalone with the same headers and FFTW as the stellar experiment.
#include <algorithm>
#include <cmath>
#include <iostream>
#include <stdexcept>

#define main nodal_star_main
#include "nodal_star_3d.cpp"
#undef main

namespace {
void require(bool success, char const *message) {
    if (!success)
        throw std::runtime_error(message);
}
void dryFront() {
    for (int sign : {-1, 1}) {
        U packet = gas(.7);
        packet[1] = sign * .1;
        packet *= sign;
        U f = packet;
        limitOutflow(f, 1.01 * packet[rho], 0.);
        require(f == U{}, "dry node would donate");
        f = packet;
        limitOutflow(f, packet[rho] * (1 - 1.e-15), 1.e-14);
        require(f == U{}, "vacuum roundoff");
        f = packet;
        limitOutflow(f, packet[rho] * .75, 1.e-14);
        for (int d = 0; d < 6; ++d)
            require(std::abs(f[d] - .25 * packet[d]) < 1.e-15, "inconsistent packet");
        f = packet;
        limitOutflow(f, -packet[rho], 1.e-14);
        require(f == packet, "returning packet");
    }
}
void scaledStar(Mesh &m) {
    // The direct SCF fixes central enthalpy. Scale the result to change
    // the mass, entropy, binding energy and angular velocity together.
    State s(m.n), model(m.n), out(m.n), b(m.n), anchor(m.n);
    V const omega{-.0225, .045, -.045};
    initialize(m, s, LaneEmden{}, false, omega);
    double const factor = 1.7;
    for (auto &u : s.u) {
        u[rho] *= factor;
        u[E] *= factor * factor;
        u[tau] *= std::pow(factor, 2 / gammaGas);
        for (int d = 0; d < 3; ++d)
            u[d] *= factor * std::sqrt(factor);
    }
    m.field(s);
    StarIntegrals const integrals(m, s.u);
    auto const fit = recover(m, integrals, model);
    require(std::abs(fit.coefficient - std::pow(factor, 2 - gammaGas)) < 2.e-14,
        "wrong entropy constant");
    for (int d = 0; d < 3; ++d)
        require(
            std::abs(fit.spin[d] - std::sqrt(factor) * omega[d]) < 3.e-15, "wrong axis or spin");
    require(fit.dm < 1.e-14 && fit.dL < 5.e-13 && fit.residual < 2.e-14, "bad SCF residual");
    // Test the original gas, not the output of the recovery.
    double drho = 0;
    for (int i = 0; i < m.n; ++i)
        drho = std::max(drho, std::abs(s.u[i][rho] - model.u[i][rho]));
    require(drho < 3.e-14, "profile mismatch");
    std::cout << "Scaled oblique SCF iterations " << fit.iterations << " A " << fit.coefficient
              << " max density mismatch " << drho << '\n';
    for (bool hllc : {false, true}) {
        Run run(m, hllc, true, false);
        run.reference = &model;
        run.recovery = &fit;
        run.conserveAngular = run.conserveMomentum = run.neighborHeat = true;
        run.transport = Transport::directed;
        // The recovered discrete fixed point must have bitwise zero residual.
        State unperturbed = model;
        run.advance(unperturbed, .05, out, b, anchor);
        require(
            unperturbed.u == model.u && unperturbed.phi == model.phi && unperturbed.g == model.g,
            "nonzero discrete equilibrium residual");
        unperturbed = s;
        run.advance(unperturbed, .05, out, b, anchor);
        require(unperturbed.u == s.u && unperturbed.phi == s.phi && unperturbed.g == s.g,
            "nonzero recovered equilibrium residual");
        run.resolveRoundoff = false;
        run.advance(unperturbed, .05, out, b, anchor);
        run.resolveRoundoff = true;
        double drift = 0;
        for (int j = 0; j < m.n; ++j) {
            check(unperturbed.u[j], "recovery positivity");
            for (int d = 0; d < 6; ++d)
                drift = std::max(drift, std::abs(unperturbed.u[j][d] - s.u[j][d]));
        }
        require(drift < 3.e-14, "scaled equilibrium drift");
        require(!run.stats.fallbacks && !run.stats.retries, "equilibrium fallback");
        // An impulse at the origin leaves all five fitted integrals alone.
        // Only one element changes. Adjacent traces must see the same flux.
        State pulse = s;
        int const i = m.center;
        pulse.u[i][0] += 1.e-10 * pulse.u[i][rho];
        StarIntegrals const perturbed(m, pulse.u);
        require(perturbed.mass == integrals.mass && perturbed.angular == integrals.angular &&
                perturbed.tracer == integrals.tracer,
            "pulse changed inputs to SCF");
        run.fe(s, b, .01);
        auto const before = run.stats.matched;
        run.fe(pulse, out, .01);
        require(run.stats.matched - before == m.cells - 1, "suppressed a resolved perturbation");
        long double motion = 0;
        for (int j = 0; j < m.n; ++j) {
            check(out.u[j], "perturbed positivity");
            if (j / N != i / N)
                motion += m.geo[j].w * std::abs(out.u[j][rho] - b.u[j][rho]);
        }
        require(motion > 1.e-16 && !run.stats.fallbacks,
            "resolved perturbation did not cross interface");
        Totals const t0(m, pulse, pulse), t1(m, out, pulse);
        require(
            std::abs(t1.mass / t0.mass - 1) < 5.e-16 && std::abs(t1.etot / t0.etot - 1) < 1.e-15,
            "shared flux mismatch");
        for (int d = 0; d < 3; ++d)
            require(std::abs(t1.p[d] - t0.p[d]) < 2.e-14 &&
                    std::abs(t1.angular[d] - t0.angular[d]) < 2.e-14,
                "perturbed momenta");
        std::cout << (hllc ? "HLLC" : "LLF") << " unfiltered scaled drift " << drift
                  << " mass change outside perturbed element " << motion << '\n';
    }
    try {
        recover(m, StarIntegrals(m, Gas(m.n)), model);
        require(false, "accepted empty fit");
    } catch (std::domain_error const &) {
    }
}
void boundary(Mesh &m) {
    State s(m.n), a(m.n), b(m.n), anchor(m.n);
    for (int i = 0; i < m.n; ++i) {
        if (m.geo[i].x[0] < length / 2 - .1)
            continue;
        auto &u = s.u[i];
        u = gas(.8);
        u[0] = 1.25 * u[rho];
        u[E] += .5 * norm2(u) / u[rho];
    }
    m.field(s);
    State const start = s;
    Run run(m, true, true, false);
    run.conserveMomentum = run.conserveAngular = run.neighborHeat = true;
    run.advance(s, 1.e-5, a, b, anchor);
    Totals const t0(m, start, start), t1(m, s, start);
    require(s.escapedMass > 1.e-7 && std::abs(s.escapedEnergy) > 1.e-7, "empty boundary test");
    require(std::abs(t1.mass - t0.mass + s.escapedMass) < 3.e-15 * t0.mass, "boundary mass");
    require(std::abs(t1.etot - t0.etot + s.escapedEnergy) < 3.e-15 * std::abs(t0.etot),
        "boundary energy");
    std::cout << "Outward mass " << s.escapedMass << " outward energy " << s.escapedEnergy << '\n';
}
}    // namespace
int main() {
    globalOptions.dualEnergyPressureSwitch = 0;
    dryFront();
    Mesh m(8);
    scaledStar(m);
    boundary(m);
}
