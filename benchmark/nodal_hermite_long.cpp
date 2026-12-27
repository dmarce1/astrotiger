// Long recovered-spin comparison. See nodal_hermite_long.md for the two
// header sets, fixed CPU library and first-step reference checks.
#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <limits>
#include <numbers>
#include <stdexcept>
#include <string>

#include "nodal_hermite_long.hpp"

// Redirect just the nodal caller in this benchmark. The original serial
// implementation is already included above for the startup check.
#define reciprocalGravity long_star::evaluate
#include "nodal_gravity.hpp"
#undef reciprocalGravity
#define main nodal_star_main
#include "nodal_star_3d.cpp"
#undef main

namespace {
struct Faces {
    long long hits = 0, zero = 0, one = 0, eight = 0, sixtyFour = 0;
    long double mass = 0;
    double peak = 0;

    void observe(Run const &run, Patch const &patch, int edge, int i, int step, int j, double dt,
        double theta) {
        double const amount = std::abs(patch.anti[edge][rho]) * dt * (1 - theta);
        double ulp = 0;
        for (int side : {0, 1}) {
            double const q = run.predicted[patch.base + i + side * step];
            if (!(q > 0 && std::isfinite(q)))
                throw std::runtime_error("Invalid DG predictor");
            double const spacing = std::nextafter(q, std::numeric_limits<double>::infinity()) - q;
            ulp = std::max(ulp, amount * run.invWidth[j + side] / spacing);
        }
        ++hits;
        zero += theta == 0;
        one += ulp <= 1;
        eight += ulp <= 8;
        sixtyFour += ulp <= 64;
        peak = std::max(peak, ulp);
        mass += .6L * run.m.geo[patch.base + i].w * run.invWidth[j] * amount;
    }
};

struct Difference {
    double peak = 0;
    long double l1 = 0, p1 = 0, lost = 0, absolute = 0, heat = 0, relative = 0, motion = 0;

    // x is the measured state, y is its reference. Positive lost is
    // kinetic energy removed, positive heat is internal energy added.
    Difference(Mesh const &m, State const &x, State const &y, V const &omega, Totals const &init,
        long double momentum) {
        for (int i = 0; i < m.n; ++i) {
            auto const &u = x.u[i], &v = y.u[i];
            if (!u[rho] && !v[rho])
                continue;
            auto const rotation = cross(omega, m.geo[i].x);
            long double const w = m.geo[i].w, dr = static_cast<long double>(v[rho]) - u[rho];
            peak = std::max(peak, double(std::abs(dr)));
            l1 += w * std::abs(dr);
            long double dk = 0, dp2 = 0;
            for (int d = 0; d < 3; ++d) {
                long double const dp = static_cast<long double>(v[d]) - u[d];
                long double const a = u[rho] ? static_cast<long double>(u[d]) / u[rho] : 0;
                long double const b = v[rho] ? static_cast<long double>(v[d]) / v[rho] : 0;
                dk += .5L * ((a + b) * dp - a * b * dr);
                long double const ar = a - rotation[d], br = b - rotation[d];
                motion += .5L * w * ((ar + br) * (dp - rotation[d] * dr) - ar * br * dr);
                relative += .5L * w * u[rho] * ar * ar;
                dp2 += dp * dp;
            }
            p1 += w * std::sqrt(dp2);
            lost += w * dk;
            absolute += w * std::abs(dk);
            heat += w * (dk - (static_cast<long double>(v[E]) - u[E]));
        }
        l1 /= init.mass;
        p1 /= momentum;
        for (auto *x : {&lost, &absolute, &heat, &relative, &motion})
            *x /= init.ke;
    }
    void print() const {
        std::cout << ',' << peak << ',' << l1 << ',' << p1 << ',' << lost << ',' << absolute << ','
                  << heat << ',' << relative << ',' << motion;
    }
};

// Compare signed spin and inertia changes at fixed cylindrical radii.
// Difference the nodal values before summation to resolve small drifts.
void rotation(Mesh const &m, State const &s, State const &start, Totals const &init,
    double radius) {
    struct Ring {
        long double L = 0, I = 0, dL = 0, dI = 0;

        long double spinChange() const {
            return (dL / L - dI / I) / (1 + dI / I);
        }
    };
    Ring inner, outer;
    long double gravity = 0;
    for (int i = 0; i < m.n; ++i) {
        auto const &u = s.u[i], &v = start.u[i];
        if (!u[rho] && !v[rho])
            continue;
        auto const &node = m.geo[i];
        long double const x = node.x[0], y = node.x[1], w = node.w, r2 = x * x + y * y;
        auto &ring = r2 < .25 * radius * radius ? inner : outer;
        long double const dr = static_cast<long double>(u[rho]) - v[rho];
        long double const dx = static_cast<long double>(u[0]) - v[0];
        long double const dy = static_cast<long double>(u[1]) - v[1];
        ring.L += w * (x * v[1] - y * v[0]);
        ring.I += w * r2 * v[rho];
        ring.dL += w * (x * dy - y * dx);
        ring.dI += w * r2 * dr;
        auto const dphi = static_cast<long double>(s.phi[i]) - start.phi[i];
        gravity += .5L * w * (dr * start.phi[i] + u[rho] * dphi);
    }
    Ring const all{inner.L + outer.L, inner.I + outer.I, inner.dL + outer.dL, inner.dI + outer.dI};
    std::cout << ',' << all.dL / all.L << ',' << all.dI / all.I << ',' << all.spinChange()
              << ',' << inner.spinChange() << ',' << outer.spinChange() << ',' << gravity / init.ke
              << ',' << (s.escapedL[2] - start.escapedL[2]) / all.L
              << ',' << (s.escapedEnergy - start.escapedEnergy) / init.ke;
}

struct Trajectory {
    Run run;
    State state;
    Faces faces;
    Trajectory(Mesh &m, State const &start, State const &model, V const &omega, bool bypass)
      : run(m, true, true, false)
      , state(start) {
        run.transport = Transport::directed;
        run.conserveMomentum = run.conserveAngular = run.neighborHeat = run.simdSurface = true;
        run.policy = EnergyPolicy::positive;
        run.setReference(model, omega);
        run.densityAudit = [this, bypass](Patch const &patch, int edge, int i, int step, int j,
                               double dt, double theta) {
            if (bypass)
                return 1.;
            faces.observe(run, patch, edge, i, step, j, dt, theta);
            return theta;
        };
    }

    void advance(double dt, State &a, State &b, State &anchor) {
        faces = {};
        run.stats = {};
        run.advance(state, dt, a, b, anchor);
        auto const &z = run.stats;
        if (!z.retries && !z.fallbacks && faces.hits != z.limited)
            throw std::runtime_error("Face count mismatch");
    }

    void print(Mesh const &m, State const &start, Totals const &init) const {
        auto const &z = run.stats;
        Metrics now;
        now.update(m, state, Totals(m, state, start), start, init);
        std::cout << ',' << z.stages << ',' << z.retries << ',' << z.fallbacks << ',' << z.cuts
                  << ',' << z.shortfalls << ',' << z.interior << ',' << z.active << ',' << z.limited
                  << ',' << now.massBalance << ',' << now.energyBalance << ','
                  << now.angular / magnitude(init.angular);
    }
};
}    // namespace

int main(int argc, char **argv) try {
    bool const full = argc == 3 && std::string(argv[2]) == "--rotation";
    if (argc != 2 && !full)
        throw std::invalid_argument("Expected projection [--rotation]");
    auto const opts = hermiteOptions();
    if (!opts.independent || !opts.james || opts.degree != 3 || !useSimdSmoother())
        throw std::invalid_argument("Expected jet3 and the SIMD smoother");
    globalOptions.hydro.dualEnergy.pressureSwitch = 0;
    Mesh m(16);
    LaneEmden le;
    V const spin{0., 0., .09};
    State start(m.n), model(m.n);
    initialize(m, start, le, false, spin);
    std::cerr << "Serial field matched. Initial SCF complete.\n";
    auto const fit = recover(m, StarIntegrals(m, start.u), model);
    Totals const init(m, start, start);
    double vmax = 0;
    long double momentum = 0;
    for (int i = 0; i < m.n; ++i) {
        auto const &u = start.u[i];
        if (u[rho])
            vmax = std::max(vmax, std::sqrt(norm2(u)) / u[rho]);
        momentum += m.geo[i].w * std::sqrt(norm2(u));
    }
    double const tdyn = std::sqrt(std::pow(le.surface, 3) / (G * double(init.mass)));
    int const count = int(std::ceil(tdyn * 3 * (std::sqrt(gm) + vmax) / (m.h * .24)));
    double const period = 2 * std::numbers::pi / spin[2];
    int const steps = full ? int(std::ceil(period * count / tdyn)) : 3 * count;
    std::cerr << "Recovered model, steps per dynamical time " << count << ", tdyn "
              << std::setprecision(17) << tdyn << ", fit residual " << fit.residual << '\n';
    if (full)
        std::cerr << "Period " << period << ", t_dyn units " << period / tdyn << ", steps "
                  << steps << '\n';
    State a(m.n), b(m.n), anchor(m.n);
    std::cout << std::setprecision(17)
              << "projection,phase,step,t_dyn,paired,trace_valid,zero,le_one,le_eight,le_64,"
                 "max_ulp,rejected_mass";
    for (auto prefix : {"on_", "off_"})
        for (auto name : {"stages", "retries", "fallbacks", "cuts", "shortfalls", "interior",
                 "active", "limited", "mass_err", "energy_err", "L_err"})
            std::cout << ',' << prefix << name;
    for (auto prefix : {"on_", "off_", "pair_"})
        for (auto name : {"drho_max", "drho_l1", "dp_l1", "kinetic_loss", "abs_kinetic_change",
                 "thermal_gain", "relative_motion", "relative_motion_loss"})
            std::cout << ',' << prefix << name;
    if (full) {
        std::cout << ",time,turns";
        for (auto prefix : {"on_", "off_"})
            for (auto name : {"dLz", "dIz", "dOmega", "dOmega_inner", "dOmega_outer",
                     "gravity_change", "escaped_Lz", "escaped_energy"})
                std::cout << ',' << prefix << name;
    }
    std::cout << '\n';
    // A separate short trial reproduces the prior audit. Start the full
    // evolution afresh with the natural CFL step, with no output clipping.
    for (bool check : {true, false}) {
        Trajectory on(m, start, model, fit.spin, false), off(m, start, model, fit.spin, true);
        bool paired = true;
        for (int k = 1; k <= (check ? 1 : steps); ++k) {
            bool const last = full && !check && k == steps;
            double const dt = check ? std::min(tdyn / count, .01 * tdyn) :
                last ? period - (k - 1) * (tdyn / count) : tdyn / count;
            double const elapsed = check ? dt : last ? period : k * (tdyn / count);
            on.advance(dt, a, b, anchor);
            if (paired) {
                try {
                    off.advance(dt, a, b, anchor);
                } catch (std::domain_error const &error) {
                    if (check)
                        throw;
                    std::cerr << "Bypass failed at step " << k << " " << error.what() << '\n';
                    paired = false;
                }
            }
            auto const &z = on.run.stats;
            bool const valid = !(z.retries || z.fallbacks || z.cuts || z.shortfalls);
            std::cout << argv[1] << ',' << (check ? "check" : "run") << ',' << k << ','
                      << (check || last ? elapsed / tdyn : double(k) / count)
                      << ',' << paired << ',' << valid;
            if (valid)
                std::cout << ',' << on.faces.zero << ',' << on.faces.one << ',' << on.faces.eight
                          << ',' << on.faces.sixtyFour << ',' << on.faces.peak << ','
                          << on.faces.mass / init.mass;
            else
                std::cout << std::string(6, ',');
            on.print(m, start, init);
            if (paired)
                off.print(m, start, init);
            else
                std::cout << std::string(11, ',');
            Difference(m, on.state, start, spin, init, momentum).print();
            if (paired) {
                Difference(m, off.state, start, spin, init, momentum).print();
                Difference(m, on.state, off.state, spin, init, momentum).print();
            } else
                std::cout << std::string(16, ',');
            if (full) {
                std::cout << ',' << elapsed << ',' << elapsed / period;
                rotation(m, on.state, start, init, le.surface);
                if (paired)
                    rotation(m, off.state, start, init, le.surface);
                else
                    std::cout << std::string(8, ',');
            }
            std::cout << std::endl;
            if (!std::cout)
                throw std::runtime_error("Cannot write stellar history");
        }
    }
} catch (std::exception const &error) {
    std::cerr << error.what() << '\n';
    return 1;
}
