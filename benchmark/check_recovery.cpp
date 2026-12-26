// Build standalone with the same headers and FFTW as the stellar experiment.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <iostream>
#include <limits>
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
        limitOutflow(f, 1.01 * packet[rho]);
        require(f == U{}, "dry node would donate");
        f = packet;
        limitOutflow(f, packet[rho]);
        require(f == U{}, "identical flux");
        f = packet;
        double const previous = std::nextafter(packet[rho], 0.);
        limitOutflow(f, previous);
        require(sign * f[rho] > 0. && std::abs(f[rho] / (packet[rho] - previous) - 1) < 1.e-15,
            "one-ulp excess did not reach the dry node");
        f = packet;
        limitOutflow(f, packet[rho] * .75);
        for (int d = 0; d < 6; ++d)
            require(std::abs(f[d] - .25 * packet[d]) < 1.e-15, "inconsistent packet");
        f = packet;
        limitOutflow(f, -packet[rho]);
        require(f == packet, "returning packet");
    }
}
#ifdef ASTROTIGER_NODAL_SIMD_GRAVITY
void compareFields(State const &actual, State const &expected);

// One incoming trace must survive line compaction, including the short final
// pack. Reusing a completely dry cell must erase the previous density and heat.
void dryReceiver(Mesh &m) {
    State s(m.n), out(m.n);
    int const base = m.center;
    int const receiver = base + 5;
    int const donor = receiver - m.step[0] * N + 3 * stride[0];
    for (bool balanced : {false, true}) {
        for (bool simd : {false, true}) {
            Run run(m, true, balanced, true);
            run.simdSurface = simd;
            HeatExchange heat(&out.phi);
            Impulse impulse{}, torque{};
            TransportBudget sum;
            for (bool incoming : {true, false}) {
                s.u[donor] = incoming ? gas(.7) : U{};
                out.u = s.u;
                run.predictor(s, out, base / N, 1.e-4, impulse, torque, sum, heat);
                double const expected = 1.e-4 * (run.invWidth[0] * fan(gas(.7), 0, 1)[rho]);
                for (int i = base; i < base + N; ++i) {
                    bool const wet = incoming && i == receiver;
                    require(out.u[i][rho] == (wet ? expected : 0.), "dry receiver mass");
                    require(run.predicted[i] == out.u[i][rho], "dry predictor scratch");
                    require(wet ? out.phi[i] > 0. : out.phi[i] == 0., "dry heat scratch");
                }
            }
        }
    }
}

void surfaceFluxes() {
    namespace sim = nodal::stellar::surface_simd;
    using P = Run::Pack;
    using Packed = sim::Gas<P>;
    // An absolute tolerance sized for the core would accept all-zero dilute fluxes.
    auto const close = [](double x, double y) {
        return std::abs(x - y) <= 64 * std::numeric_limits<double>::epsilon() * std::abs(y) +
                8 * std::numeric_limits<double>::denorm_min();
    };
    auto const compare = [&](Packed const &value, std::size_t lane, U const &expected,
                             char const *message) {
        for (int f = 0; f < U::kFields; ++f)
            require(close(value[f][lane], expected[f]), message);
    };
    struct Trace {
        U l, r;
        double rise;
    };
    for (int a = 0; a < 3; ++a) {
        auto const wet = [a](double speed, double h = 1.) {
            return shiftNormal(shiftNormal(gas(h), (a + 1) % 3, .125), a, speed);
        };
        // Interleave both orientations of each vacuum fan branch with wet pairs.
        // The dilute fan has unresolved squared momentum. The subnormal states
        // also require rescaling before a reciprocal density can be formed.
        constexpr double tiny = 0x1p-1030;
        std::array<Trace, 16> const cases{{
            {wet(.4), wet(-.2, .5), .25},
            {{}, wet(0), .5},
            {wet(1.5), {}, 1.5},
            {{}, {}, .25},
            {wet(-4), {}, -.25},
            {wet(-.1, .5), wet(.2), 0},
            {{}, wet(-1.5), .25},
            {0x1p-720 * wet(0), {}, .5},
            {tiny * wet(.4), tiny * wet(-.2, .5), .25},
            {{}, wet(4), 0},
            {tiny * wet(.125), {}, .25},
            {{}, tiny * wet(-.125), .5},
            // A normal input can still produce a subnormal sonic state.
            {0x1p-1022 * wet(0), {}, .25},
            {wet(.125, .5), wet(.125), .125},
            {{}, 0x1p-1022 * wet(0), .5},
            {wet(-.1), wet(.2, .5), .75},
        }};
        for (std::size_t i = 0; i < cases.size(); i += P::size()) {
            auto const trace = [&](std::size_t lane) -> Trace const & {
                return cases[(i + lane) % cases.size()];
            };
            Packed l, r;
            for (int f = 0; f < U::kFields; ++f) {
                l[f] = P([&](auto k) { return trace(k).l[f]; });
                r[f] = P([&](auto k) { return trace(k).r[f]; });
            }
            P const rise([&](auto k) { return trace(k).rise; });
            P const p = sim::pressure(l);
            Packed const lifted = sim::lift(l, rise);
            auto const shock = sim::normalShock(l, r, a);
            for (std::size_t k = 0; k < P::size(); ++k) {
                auto const &t = trace(k);
                require(close(p[k], pressure(t.l)), "SIMD surface pressure");
                compare(lifted, k, lift(t.l, t.rise), "SIMD surface lift");
                require(shock[k] == normalShock(t.l, t.r, a).active, "SIMD surface shock flag");
            }
            // A lifted or model face must honor a different live shock decision.
            auto const forced = !shock;
            Packed const llf = sim::riemann(l, r, a, false);
            Packed const hllc = sim::riemann(l, r, a, true);
            Packed const shared = sim::riemann(l, r, a, true, &forced);
            for (std::size_t k = 0; k < P::size(); ++k) {
                auto const &t = trace(k);
                compare(llf, k, riemann(t.l, t.r, a, false), "SIMD surface LLF");
                compare(hllc, k, riemann(t.l, t.r, a, true), "SIMD surface HLLC");
                compare(shared, k, riemann(t.l, t.r, a, true, Face::NormalShock{forced[k]}),
                    "SIMD surface HLLC shared shock");
            }
        }
    }
}
#endif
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
        run.setReference(model, fit.spin);
        require(run.conserveMomentum && run.conserveAngular && run.transport == Transport::directed,
            "stellar conservation defaults");
        run.neighborHeat = true;
        // The recovered discrete fixed point must have bitwise zero residual.
        State unperturbed = model;
        run.advance(unperturbed, .05, out, b, anchor);
        require(
            unperturbed.u == model.u && unperturbed.phi == model.phi && unperturbed.g == model.g,
            "nonzero discrete equilibrium residual");
        unperturbed = s;
        run.advance(unperturbed, .05, out, b, anchor);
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
        run.fe(pulse, out, .01);
        long double motion = 0;
        for (int j = 0; j < m.n; ++j) {
            check(out.u[j], "perturbed positivity");
            if (j / N != i / N)
                motion += m.geo[j].w * std::abs(out.u[j][rho] - b.u[j][rho]);
        }
        require(motion > 1.e-16 && !run.stats.fallbacks,
            "resolved perturbation did not cross interface");
        Totals const t0(m, pulse, pulse), t1(m, out, pulse);
#ifdef ASTROTIGER_NODAL_MULTIGRID
        // Separate the shared flux from reciprocity roundoff in the two
        // field solves. The sum is the change in gas plus binding energy.
        long double flux = 0, reciprocity = 0, binding = 0;
        for (int j = 0; j < m.n; ++j) {
            long double const r = pulse.u[j][rho], p = pulse.phi[j], e = pulse.u[j][E];
            long double const dr = out.u[j][rho] - r, dp = out.phi[j] - p;
            long double const w = m.geo[j].w;
            flux += w * ((out.u[j][E] - e) + dr * (p + dp / 2));
            reciprocity += w * (r * dp - dr * p) / 2;
            binding += w * r * p / 2;
        }
        require(std::abs(t1.mass / t0.mass - 1) < 5.e-16, "shared mass flux mismatch");
        if (m.gravity.reciprocal()) {
            require(std::abs(flux / t0.etot) < 5.e-16, "shared flux mismatch");
            require(std::abs(reciprocity / binding) < 1.e-15, "gravity reciprocity mismatch");
        } else {
            require(std::abs((flux + reciprocity) / t0.etot) < 1.e-15, "Hermite binding work");
        }
        require(std::abs(t1.etot / t0.etot - 1) < 3.e-15, "perturbed total energy mismatch");
#else
        require(
            std::abs(t1.mass / t0.mass - 1) < 5.e-16 && std::abs(t1.etot / t0.etot - 1) < 1.e-15,
            "shared flux mismatch");
#endif
        for (int d = 0; d < 3; ++d)
            require(std::abs(t1.p[d] - t0.p[d]) < 2.e-14 &&
                    std::abs(t1.angular[d] - t0.angular[d]) < 2.e-14,
                "perturbed momenta");
        std::cout << (hllc ? "HLLC" : "LLF") << " scaled drift " << drift
                  << " mass change outside perturbed element " << motion << '\n';
        // The momentum at the origin is initially zero. Inject a
        // perturbation well below the former 128-epsilon mask and
        // measure the momentum at the opposite trace of the x face.
        int const neighbor = i - m.step[0] * N + 3 * stride[0];
        auto response = [&](double kick) {
            pulse = model;
            pulse.u[i][0] += kick * pulse.u[i][rho];
            run.fe(pulse, out, .01);
            return out.u[neighbor][0] - model.u[neighbor][0];
        };
        double const plus = response(1.e-14), minus = response(-1.e-14);
        double const twice = response(2.e-14);
        std::cout << (hllc ? "HLLC" : "LLF") << " sub-threshold neighbor response " << plus << ' '
                  << minus << ' ' << twice << '\n';
        require(plus > 0 && minus < 0 && std::abs(minus / plus + 1) < .1 &&
                std::abs(twice / plus - 2) < .15,
            "suppressed a signed small perturbation");
        // Refit the reference translation and exercise both signs of swept mass.
        pulse = model;
        for (auto &u : pulse.u)
            u = shiftNormal(shiftNormal(u, 0, .04), 1, -.02);
        run.setReference(model, fit.spin);
        constexpr double dt = 1.e-4;
        run.fe(pulse, out, dt);
        Totals const before(m, pulse, pulse), after(m, out, pulse);
        for (int d = 0; d < 3; ++d) {
            require(std::abs(after.com[d] - before.com[d] - dt * before.p[d]) < 1.e-14 * before.mass,
                "translating star first mass moment");
            require(std::abs(after.angular[d] - before.angular[d]) < 2.e-14,
                "translating star angular momentum");
        }
#ifdef ASTROTIGER_NODAL_SIMD_GRAVITY
        run.simdSurface = false;
        run.fe(pulse, b, dt);
        compareFields(out, b);
#endif
        require(!run.moving.empty() && !run.stats.fallbacks, "lost moving surface reference");
    }
    try {
        recover(m, StarIntegrals(m, Gas(m.n)), model);
        require(false, "accepted empty fit");
    } catch (std::domain_error const &) {
    }
}
#ifdef ASTROTIGER_NODAL_SIMD_GRAVITY
// Conservation alone would miss a redistribution to the wrong nodes.
void compareFields(State const &actual, State const &expected) {
    for (std::size_t i = 0; i < actual.u.size(); ++i) {
        for (int f = 0; f < U::kFields; ++f)
            require(std::abs(actual.u[i][f] - expected.u[i][f]) < 3.e-14, "SIMD gas mismatch");
        require(std::abs(actual.phi[i] - expected.phi[i]) < 3.e-14, "SIMD potential mismatch");
        for (int d = 0; d < 3; ++d)
            require(std::abs(actual.g[i][d] - expected.g[i][d]) < 3.e-14, "SIMD force mismatch");
    }
}
#endif

// Use a live self-gravitating star with no equilibrium profile supplied.
void liveStar(Mesh &m) {
    State s(m.n), a(m.n), b(m.n), anchor(m.n);
    initialize(m, s, LaneEmden{}, false);
    State const star = s;
    for (bool hllc : {false, true}) {
        for (bool expand : {false, true}) {
            s = star;
            if (expand) {
                for (int i = 0; i < m.n; ++i) {
                    auto &u = s.u[i];
                    if (u[rho] == 0)
                        continue;
                    for (int d = 0; d < 3; ++d)
                        u[d] = .01 * m.geo[i].x[d] * u[rho];
                    u[E] += .5 * norm2(u) / u[rho];
                }
            }
            Run run(m, hllc, true, false);
            run.neighborHeat = true;
            State const start = s;
            Totals const initial(m, s, start);
            run.advance(s, .05, a, b, anchor);
            Metrics metrics;
            metrics.update(m, s, Totals(m, s, start), start, initial);
            require(metrics.massBalance < 1.e-14 && metrics.energyBalance < 1.e-14,
                "live star mass or total energy drift");
            if (expand) {
#ifdef ASTROTIGER_NODAL_MULTIGRID
                if (m.gravity.reciprocal())
                    require(run.stats.peakBindingCorrection == 0, "unexpected thermal correction");
                else
                    require(run.stats.peakBindingCorrection > 0, "missing Hermite binding work");
#endif
                require(metrics.drho > 1.e-5 && metrics.dphi > 1.e-5 && run.stats.limited > 0,
                    "expansion did not exercise limited mass transport and live gravity");
            } else {
                require(metrics.drho < 3.e-14 && metrics.v < 3.e-14,
                    "unforced star left hydrostatic equilibrium");
            }
#ifdef ASTROTIGER_NODAL_SIMD_GRAVITY
            require(Run::width > 1 && run.stats.simdElements > 0, "no multi-lane stellar DG work");
            Evolution<Mesh> scalar(m, hllc, true, false);
            scalar.conserveAngular = scalar.conserveMomentum = scalar.neighborHeat = true;
            scalar.transport = Transport::directed;
            State expected = start;
            scalar.advance(expected, .05, a, b, anchor);
            compareFields(s, expected);
            if (expand) {
                require(run.simdSurface, "SIMD surface disabled by default");
                run.simdSurface = false;
                expected = start;
                run.advance(expected, .05, a, b, anchor);
                compareFields(s, expected);
            }
#endif
        }
#ifdef ASTROTIGER_NODAL_SIMD_GRAVITY
        // A large local density contrast takes just one central element
        // out of the DG set. Its neighbors now span a partial final pack.
        s = star;
        s.u[m.center] *= .01;
        m.field(s);
        Run packed(m, hllc, true, false);
        Evolution<Mesh> scalar(m, hllc, true, false);
        packed.fe(s, a, 1.e-5);
        scalar.fe(s, b, 1.e-5);
        require(packed.stats.interior % Run::width != 0 &&
                packed.stats.simdElements == packed.stats.interior / Run::width * Run::width,
            "incomplete SIMD pack count");
        compareFields(a, b);
#endif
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
    // Isolate boundary escape on a single plane with no resolved stellar surface.
    run.transport = Transport::original;
    run.neighborHeat = true;
    run.advance(s, 1.e-5, a, b, anchor);
    Totals const t0(m, start, start), t1(m, s, start);
    require(s.escapedMass > 1.e-7 && std::abs(s.escapedEnergy) > 1.e-7, "empty boundary test");
    require(std::abs(t1.mass - t0.mass + s.escapedMass) < 3.e-15 * t0.mass, "boundary mass");
    require(std::abs(t1.etot - t0.etot + s.escapedEnergy) < 3.e-15 * std::abs(t0.etot),
        "boundary energy");
#ifdef ASTROTIGER_NODAL_SIMD_GRAVITY
    run.simdSurface = false;
    State expected = start;
    run.advance(expected, 1.e-5, a, b, anchor);
    compareFields(s, expected);
    require(std::abs(s.escapedMass - expected.escapedMass) < 3.e-14 * s.escapedMass &&
            std::abs(s.escapedEnergy - expected.escapedEnergy) < 3.e-14 * std::abs(s.escapedEnergy),
        "SIMD boundary escape mismatch");
    for (int d = 0; d < 3; ++d)
        require(std::abs(s.escaped[d] - expected.escaped[d]) < 3.e-14 * s.escapedMass &&
                std::abs(s.escapedL[d] - expected.escapedL[d]) < 3.e-14 * length * s.escapedMass,
            "SIMD boundary impulse mismatch");
#endif
    std::cout << "Outward mass " << s.escapedMass << " outward energy " << s.escapedEnergy << '\n';
}
}    // namespace
int main() {
#ifdef ASTROTIGER_NODAL_SIMD_GRAVITY
    if constexpr (Run::width == 1) {
        std::cout << "No native multi-lane SIMD double type on this target\n";
        return 77;
    }
#endif
    globalOptions.hydro.dualEnergy.pressureSwitch = 0;
#ifdef ASTROTIGER_NODAL_SIMD_GRAVITY
    surfaceFluxes();
#endif
    dryFront();
    Mesh m(8);
#ifdef ASTROTIGER_NODAL_SIMD_GRAVITY
    dryReceiver(m);
#endif
    liveStar(m);
    scaledStar(m);
    boundary(m);
}
