// Suggested adiabatic problems in Ensman (1994), ApJ 424, §3, p. 278.
// Dimensionless gas with gamma = 5/3. The box is a symmetric slab.
#pragma once

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <fstream>
#include <iomanip>
#include <limits>
#include <numbers>
#include <stdexcept>
#include <string>
#include <vector>

#include "literature_gravity.hpp"
#include "problems.hpp"

namespace problems::ensman_paper {
namespace adiabatic {

inline constexpr double gamma = 5.0 / 3;
inline constexpr double mode = 4.493409457909064; // first positive root of j0'(k) = 0
inline constexpr double amplitude = 1.e-5;

struct State {
    double rho, m, energy;

    double velocity() const { return rho ? m / rho : 0; }
    double pressure() const { return (gamma - 1) * (energy - .5 * velocity() * m); }

    State mirror() const { return {rho, -m, energy}; }
};

inline State rest(double rho, double p) { return {rho, 0, p / (gamma - 1)}; }

struct Gas {
    State q;
    double speed, p, c;

    explicit Gas(State state) : q(state), speed(q.velocity()), p(q.pressure()),
        c(q.rho ? std::sqrt(gamma * (p / q.rho)) : 0) {}

    State flux() const { return {q.m, q.m * speed + p, (q.energy + p) * speed}; }
};

// The gas-vacuum Riemann solution is a centered fan. Sample it at x/t=0
// without inserting a density floor. See Ketcheson, LeVeque & del Razo,
// Riemann Problems and Jupyter Solutions, Euler chapter, "Vacuum states".
inline State intoVacuum(Gas const &g) {
    if (g.speed >= g.c) return g.flux();
    double const sonic = .25 * (g.speed + 3 * g.c);
    if (sonic <= 0) return {};
    double const ratio = sonic / g.c;
    double const m = g.q.rho * ratio * ratio * ratio * sonic;
    // At the sonic point the specific total enthalpy is 2 c^2.
    return {m, m * sonic * (1 + 1 / gamma), 2 * m * sonic * sonic};
}

inline State face(Gas const &a, Gas const &b, bool symmetric = false) {
    if (!b.q.rho) return intoVacuum(a);
    if (!a.q.rho) {
        auto const f = intoVacuum(Gas(b.q.mirror()));
        return {-f.rho, f.m, -f.energy};
    }
    // Harten, Lax & van Leer (1983), two-wave conservative flux.
    double l = std::min(a.speed - a.c, b.speed - b.c);
    double r = std::max(a.speed + a.c, b.speed + b.c);
    // Symmetric HLL speeds (local Lax-Friedrichs) in the wind
    // avoid evacuating the central shell into supersonic flow.
    if (symmetric) { r = std::max(-l, r); l = -r; }
    auto const fa = a.flux(), fb = b.flux();
    if (l >= 0) return fa;
    if (r <= 0) return fb;
    double const wl = r / (r - l), wr = -l / (r - l);
    auto const hll = [&](double State::*v) {
        return wl * (fa.*v) + wr * (fb.*v) + l * wl * (b.q.*v - a.q.*v);
    };
    return {hll(&State::rho), hll(&State::m), hll(&State::energy)};
}

struct Setup {
    double dx;
    bool box, blowoff, sound, wind, exponential;

    explicit Setup(Run const &run) : dx(1. / run.width),
        box(run.name == "ensman_blowoff_box"),
        blowoff(box || run.name == "ensman_blowoff_sphere"),
        sound(run.name == "ensman_sound_sphere"), wind(run.name == "ensman_sedov_wind"),
        exponential(run.name == "ensman_sedov_exp") {
        if (!blowoff && !sound && !wind && !exponential && run.name != "ensman_sedov_uniform")
            throw std::invalid_argument("Unknown adiabatic Ensman problem");
    }

    double area(double r) const { return box ? 1. : r * r; }
    double volume(double a, double b) const {
        return box ? b - a : (b - a) * (a * a + a * b + b * b) / 3;
    }
    double scale() const { return box ? 1. : 4 * std::numbers::pi; }

    // Three-point Gauss integration in r with the shell Jacobian.
    double average(double a, double b, auto const &f) const {
        double const r = .5 * (a + b), h = .5 * (b - a) * std::sqrt(.6);
        auto const term = [&](double x) { return x * x * f(x); };
        return (5 * (term(r - h) + term(r + h)) + 8 * term(r)) *
            (b - a) / (18 * volume(a, b));
    }

    double acoustic(double a, double b) const {
        // Rigid spherical cavity, l=0. Kuttruff, Acoustics, ch. 9.
        return amplitude * average(a, b, [](double r) { return std::sin(mode * r) / (mode * r); });
    }

    State initial(double a, double b) const {
        if (sound) {
            double const dp = acoustic(a, b);
            return rest(1 + dp, 1 / gamma + dp);
        }
        if (blowoff) {
            if (a >= .5) return {};
            double const rho = volume(a, std::min(.5, b)) / volume(a, b);
            return rest(rho, rho / gamma);
        }
        // For rho=r^-2 the cell-integrated mass per steradian is exactly
        // dr, including the first shell. No central density cutoff.
        double const rho = wind ? (b - a) / volume(a, b) : exponential ?
            average(a, b, [](double r) { return std::exp(-r); }) : 1.;
        auto q = rest(rho, 1.e-8);
        if (a == 0) q.energy += 1 / (scale() * volume(a, b));
        return q;
    }

    double reference(double a, double b, double t) const {
        if (sound) return 1 + acoustic(a, b) * std::cos(mode * t);
        // Exact cell average of the planar rarefaction before its head
        // reaches the symmetry plane.
        double const start = .5 - t, end = .5 + 3 * t;
        if (b <= start) return 1;
        if (a >= end) return 0;
        double const u = std::max(a, start), v = std::min(b, end);
        double const x = (end - u) / (4 * t), y = (end - v) / (4 * t);
        return (u - a + .25 * (v - u) * (x + y) * (x * x + y * y)) / (b - a);
    }
};

} // namespace adiabatic

// Cold homogeneous collapse before shell crossing (Tohline 1982,
// §3.5). With G=M=R=1, mass inside initial radius x equals x^3.
// All shell radii x*a obey the same equation, a'' = -1/a^2. Evolve
// this single degree of freedom independently of the parametric check.
inline void collapse(Run const &run) {
    if (!(run.finalTime < self_gravity::fallTime))
        throw std::invalid_argument("Stop before the free-fall singularity");
    double time = 0, a = 1, v = 0;
    std::size_t steps = 0;
    double const fraction = std::min(.005, .5 / run.width);
    auto const acceleration = [](double r) { return -1 / (r * r); };
    while (time < run.finalTime) {
        double const h = std::min(run.finalTime - time, fraction * a * std::sqrt(a));
        if (!(time + h > time)) throw std::runtime_error("Collapse timestep stalled");
        double const k1 = acceleration(a);
        double const v2 = v + h * .5 * k1;
        double const k2 = acceleration(a + h * .5 * v);
        double const v3 = v + h * .5 * k2;
        double const k3 = acceleration(a + h * .5 * v2);
        double const v4 = v + h * k3;
        double const k4 = acceleration(a + h * v3);
        a += (h / 6) * (v + 2 * (v2 + v3) + v4);
        v += (h / 6) * (k1 + 2 * (k2 + k3) + k4);
        time += h;
        ++steps;
    }
    double const rho = 3 / (4 * std::numbers::pi * a * a * a);
    double const ref = self_gravity::freeFallDensity(time);
    double const energy = .3 * v * v - .6 / a;
    double const residual = std::abs(energy + .6) / .6;
    if (!(a > 0 && residual < 1.e-8)) throw std::runtime_error("Collapse energy budget failed");
    if (run.output) {
        std::ofstream csv;
        csv.exceptions(std::ios::failbit | std::ios::badbit);
        csv.open(std::string(run.name) + ".csv");
        csv << "r,rho,v,p,r_lower,r_upper,m_enclosed,rho_exact\n" << std::setprecision(17);
        for (int i = 0; i < run.width; ++i) {
            double const x = (i + .5) / run.width, edge = double(i + 1) / run.width;
            csv << x * a << ',' << rho << ',' << x * v << ",0," << a * i / run.width << ','
                << edge * a << ',' << edge * edge * edge << ',' << ref << '\n';
        }
        csv.close();
    }
    std::printf("steps=%zu energy=%.17g energy_residual=%.12g density_relative_error=%.12g\n",
        steps, energy, residual, std::abs(rho / ref - 1));
}

inline void hydro(Run const &run) {
    using namespace adiabatic;
    Setup const s(run);
    int const n = run.width;
    std::vector<State> u(n);
    long double mass0 = 0, energy0 = 0;
    double wave = 0;
    auto const signal = [](Gas const &g) { return std::abs(g.speed) + g.c; };
    for (int i = 0; i < n; ++i) {
        double const a = i * s.dx, b = (i + 1) * s.dx;
        u[i] = s.initial(a, b);
        mass0 += s.volume(a, b) * u[i].rho;
        energy0 += s.volume(a, b) * u[i].energy;
        wave = std::max(wave, signal(Gas(u[i])));
    }

    double time = 0;
    long double escapedMass = 0, escapedEnergy = 0;
    std::size_t steps = 0;
    while (time < run.finalTime) {
        // At the innermost radial cell, area / volume = 3 / dx.
        double const dt = std::min(run.finalTime - time, .24 * s.dx / wave);
        if (!(time + dt > time)) throw std::runtime_error("Adiabatic timestep stalled");
        wave = 0;
        Gas current(u.front());
        State left = s.box ? face(Gas(current.q.mirror()), current) : State{};
        for (int i = 0; i < n; ++i) {
            double const a = i * s.dx, b = (i + 1) * s.dx;
            double const weight = dt / s.volume(a, b);
            Gas const next(i + 1 < n ? u[i + 1] : s.blowoff ? State{} : current.q.mirror());
            State const right = face(current, next, s.wind);
            auto &q = u[i];
            q.rho += weight * (s.area(a) * left.rho - s.area(b) * right.rho);
            // Include the spherical pressure source as matching face
            // differences, so a uniform pressure produces no acceleration.
            q.m += weight * (s.area(a) * (left.m - current.p) - s.area(b) * (right.m - current.p));
            q.energy += weight * (s.area(a) * left.energy - s.area(b) * right.energy);
            if (q.rho > 0 && q.rho < std::numeric_limits<double>::min())
                q = {}; // A subnormal vacuum tail cannot carry resolved specific energy.
            Gas const updated(q);
            if (!(q.rho >= 0 && updated.p >= 0))
                throw std::runtime_error("Nonphysical adiabatic update");
            wave = std::max(wave, signal(updated));
            left = right;
            current = next;
        }
        escapedMass += dt * left.rho;
        escapedEnergy += dt * left.energy;
        time += dt;
        ++steps;
    }

    std::ofstream csv;
    if (run.output) {
        csv.exceptions(std::ios::badbit | std::ios::failbit);
        csv.open(std::string(run.name) + ".csv");
        csv << "r,rho,v,p,energy,rho_initial,p_initial,volume\n" << std::setprecision(17);
    }
    long double mass = 0, energy = 0, error = 0;
    bool const reference = s.sound || (s.box && time <= .5);
    double front = 0, jump = 0, previous = 0;
    for (int i = 0; i < n; ++i) {
        double const a = i * s.dx, b = (i + 1) * s.dx, v = s.volume(a, b);
        auto const &q = u[i];
        double const p = q.pressure();
        mass += v * q.rho;
        energy += v * q.energy;
        if (reference) error += v * std::abs(q.rho - s.reference(a, b, time));
        if (previous - p > jump) {
            jump = previous - p;
            front = a;
        }
        previous = p;
        if (run.output) {
            auto const ref = s.initial(a, b);
            csv << .5 * (a + b) << ',' << q.rho << ',' << q.velocity() << ',' << p << ','
                << q.energy << ',' << ref.rho << ',' << ref.pressure() << ',' << v * s.scale() << '\n';
        }
    }
    if (run.output) csv.close();

    auto const dm = std::abs(mass + escapedMass - mass0) / mass0;
    auto const de = std::abs(energy + escapedEnergy - energy0) / energy0;
    if (!(dm < 1.e-10L && de < 1.e-10L)) throw std::runtime_error("Adiabatic budget failed");
    std::printf("steps=%zu mass=%.17Lg energy=%.17Lg mass_residual=%.8Lg energy_residual=%.8Lg",
        steps, mass * s.scale(), energy * s.scale(), dm, de);
    if (reference) std::printf(" density_l1=%.12Lg", error / s.volume(0, 1));
    if (!s.sound && !s.blowoff) {
        std::printf(" front_r=%.12g", front);
        // Sedov and Primakoff shock radii for gamma=5/3 and E=1,
        // from Kamm (2000) §3, j=3, omega=0 or 2.
        if (!s.exponential) {
            double const shock = s.wind ? std::cbrt(1.5 * time * time / std::numbers::pi) :
                1.15167 * std::pow(time, .4);
            std::printf(" shock_exact=%.12g", shock);
        }
    }
    std::printf("\n");
}

} // namespace problems::ensman_paper
