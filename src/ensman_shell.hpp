// Ensman (1994), ApJ 424, §§5.1–5.3. Evolve lab-frame moments on
// spherical shells. The moving faces use the ALE flux F-wU (Springel
// 2010, MNRAS 401, §3), with the project's moving HLLC gas solver.
#pragma once

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <fstream>
#include <iomanip>
#include <limits>
#include <numbers>
#include <optional>
#include <stdexcept>
#include <string>
#include <vector>

#include "amr_ensman.hpp"
#include "amr_radiating_blast.hpp"
#include "benchmark_slab.hpp"
#include "ensman.hpp"
#include "ensman_diffusion.hpp"
#include "opacities.hpp"
#include "options.hpp"
#include "problems.hpp"

namespace problems::ensman_paper::shell {

using radial_ensman::Scale;
using slab::Cell;
using slab::Gas;

constexpr double sphere = 4 * std::numbers::pi;
constexpr double gasGamma = ensman::kGamma;

inline double meanArea(double a, double b) { return (a * a + a * b + b * b) / 3; }
inline double volume(double a, double b) { return (b - a) * meanArea(a, b); }
inline double velocity(Gas const &g) { return g[0] / g[1]; }
inline double kinetic(Gas const &g) { return .5 * g[0] * velocity(g); }

struct Wall {
    double radius, speed;
    double at(double t) const { return std::fma(t, speed, radius); }
    double area(double t, double dt) const {
        // Exact swept volume = speed * dt * area, per unit solid angle.
        return speed ? meanArea(at(t), at(t + dt)) : radius * radius;
    }
};

struct Setup {
    Scale scale{false};
    int n;
    bool blast, fast;
    double piston, inner, outer;
    std::vector<Wall> faces;

    explicit Setup(Run const &run)
      : n(run.width), blast(run.name.starts_with("ensman_blast_")),
        fast(run.name.starts_with("ensman_supercritical_")),
        piston(blast ? 0. : fast ? 2.e6 : 6.e5), inner(blast ? 1.e12 : 8.e11),
        outer(blast ? 1.e13 : 8.7e11) {
        if (piston * run.finalTime >= outer - inner)
            throw std::invalid_argument("Ensman piston would reach the outer boundary");
        faces.reserve(n + 1);
        for (int i = 0; i <= n; ++i) {
            double const f = double(i) / n;
            // Equal initial masses in the piston problem. Place 40% of
            // blast zones outside tau=1, close to the reported 140/350.
            double const r = i == 0 ? inner : i == n ? outer : blast ? blastRadius(f) :
                inner * std::cbrt(1 + f * (ipow(outer / inner, 3) - 1));
            faces.push_back({r * scale.distance,
                (piston / scale.speed) * ((outer - r) / (outer - inner))});
        }
    }

    double blastRadius(double f) const {
        double const edge = std::pow(ipow(inner / outer, 6) +
            6 / (ensman::kAbsorption * 1.e-6 * inner), -1. / 6);
        return f <= .6 ? inner * std::pow(edge, f / .6) :
            inner * edge * std::pow(outer / (inner * edge), (f - .6) / .4);
    }

    ensman::Initial initial(int i) const {
        auto const cgs = getCgsConstants();
        double const cv = scale.cv * sqr(scale.speed);
        if (!blast) {
            // Exactly 0.25 K per zone for Ensman's 300 equal masses.
            double const t = 10 + (n - 1 - i) * (75. / n);
            constexpr double rho = 7.78e-10;
            return {rho, 0, rho * cv * t, cgs.aR * ipow(t, 4), 0, 0};
        }
        double const a = faces[i].radius / scale.distance, b = faces[i + 1].radius / scale.distance;
        // Integrate rho proportional to r^-7 and F=L/(4 pi r^2)
        // analytically. Seed LTE from diffusion inside and the free
        // streaming term L/(4 pi c r^2) in the transparent atmosphere.
        double const v = volume(a, b);
        double const rho = 1.e-6 * ipow(inner / a, 7) *
            (ipow(a, 3) / 4) * (1 - ipow(a / b, 4)) / v;
        double const power = 1.e34 / sphere;
        double const flux = power * (b - a) / v;
        double const mean8 = ipow(inner / a, 8) * ipow(a, 3) * (1 - ipow(a / b, 5)) / (5 * v);
        double const e = flux / cgs.c + 3 * ensman::kAbsorption * 1.e-6 * power /
            (8 * cgs.c * inner) * (mean8 - ipow(inner / outer, 8));
        double const t = std::sqrt(std::sqrt(e / cgs.aR));
        return {rho, 0, rho * cv * t + (i == 0 ? 1.e47 / (sphere * v) : 0), e, flux, 0};
    }
};

// Split the diffusion-limit equations into pressure work/advection
// and an implicit radiation diffusion/material solve (Zhang et al. 2011,
// ApJS 196, 20, §3). All input/output of the latter is physical CGS.
class Diffusion {
    diffusion_detail::Model model;
    std::vector<diffusion_detail::Shell> mesh;
public:
    explicit Diffusion(int n) : mesh(n) {}

    void apply(Setup const &s, std::vector<Cell> &u, double time, double dt, bool lte) {
        auto const &scale = s.scale;
        for (int i = 0; i < s.n; ++i) {
            auto &m = mesh[i];
            auto const &g = u[i].gas;
            double const rho = g[1] / scale.density;
            double const a = s.faces[i].at(time) / scale.distance;
            double const b = s.faces[i + 1].at(time) / scale.distance;
            m.volume = sphere * volume(a, b);
            m.r = .5 * (a + b);
            m.capacity = rho * model.cv;
            m.chi = rho * ensman::kAbsorption;
            m.old = {u[i].u.e / scale.energy, (g[2] - kinetic(g)) / (scale.energy * m.capacity)};
        }
        double const c = scale.speed;
        for (int i = 0; i < s.n; ++i) {
            auto &m = mesh[i];
            double const b = s.faces[i + 1].at(time) / scale.distance;
            double const inner = 3 * m.chi * (b - m.r) / (b * m.r);
            double const outer = i + 1 == s.n ? std::numbers::sqrt3 / (b * b) :
                3 * mesh[i + 1].chi * (mesh[i + 1].r - b) / (b * mesh[i + 1].r);
            m.conductance = sphere * c / (inner + outer);
        }
        double remaining = dt / scale.time, step = remaining, escaped = 0;
        while (remaining > 0) {
            double const change = model.attempt(mesh, lte, 1, 0, step,
                std::numeric_limits<double>::max());
            if (!std::isfinite(change)) {
                step *= .5;
                if (!(remaining - step < remaining))
                    throw std::runtime_error("Ensman shock diffusion failed to converge");
                continue;
            }
            for (auto &m : mesh) m.old = m.trial;
            escaped += step * mesh.back().conductance * mesh.back().old.e;
            remaining -= step;
            step = std::min(remaining, 2 * step);
        }
        loss += escaped * scale.energy * ipow(scale.distance, 3) / sphere;
        double left = 0;
        for (int i = 0; i < s.n; ++i) {
            auto const &m = mesh[i];
            double const right = m.conductance * (m.old.e - (i + 1 < s.n ? mesh[i + 1].old.e : 0));
            auto &g = u[i].gas;
            double const internal = m.capacity * m.old.t * scale.energy;
            g[2] = kinetic(g) + internal;
            g[3] = Gas::entropyTracer(internal);
            double const e = m.old.e * scale.energy;
            double const h = .5 * (left + right) / (sphere * m.r * m.r) * scale.energy / c;
            u[i].u = {e, h, e / 3};
            left = right;
        }
    }
    long double loss = 0;
};

struct Flux {
    slab::Face face{};
    double pressure = 0, speed = 0;
};

inline Flux pistonFlux(Cell const &cell, double w, double fourth, bool moments) {
    auto const &gas = cell.gas;
    auto reflected = gas;
    reflected[0] = 2 * w * gas[1] - gas[0];
    reflected[2] += kinetic(reflected) - kinetic(gas);
    // Neither mass nor comoving luminosity crosses the piston. Both
    // stresses do work. To first order lab F/c=w(E+P), relative F/c=wP.
    Flux f;
    f.speed = w;
    double const p = solveRiemannProblem(reflected, gas, 0, false, w)[0];
    f.face.gas[0] = p;
    f.face.gas[2] = w * p;
    f.pressure = cell.u.p;
    // Aberration and the D^2 angular weight give Q = w(3P-R) for
    // reflection symmetry in the wall frame. Subtract wP for ALE.
    if (moments) f.face.rad = {w * cell.u.p, cell.u.p, w * (2 * cell.u.p - fourth), fourth};
    return f;
}

template <int N>
Flux interface(Cell const &a, Cell const &b, double ra, double rb, double dx, double w, bool last) {
    Flux f;
    f.face.gas = last ? a.gas.movingFlux(0, 0.) : solveRiemannProblem(a.gas, b.gas, 0, false, w);
    if constexpr (N > 0) {
        auto &rad = f.face.rad;
        if (last) {
            rad = slab::vacuumFace<N>(a.u).rad;
        } else {
            rad = slab::face<N>(a, b, ra, rb, dx, false, false).rad;
            // Outward nonnegative mesh speed, so -wU takes the right state.
            rad.e -= w * b.u.e;
            rad.h -= w * b.u.h;
            if constexpr (N >= 2) rad.p -= w * b.u.p;
            if constexpr (N == 3) rad.q -= w * b.u.q;
        }
    } else if constexpr (N < 0) {
        auto const &upwind = f.face.gas[1] >= 0 ? a : b;
        f.speed = w + f.face.gas[1] / upwind.gas[1];
        f.pressure = (a.u.e + b.u.e) / 6;
        f.face.rad.e = (f.speed - w) * upwind.u.e;
    }
    return f;
}

// N=0 gas only, N=-1/-2 one/two temperature diffusion, N=1..3 moments.
template <int N>
void update(Cell &cell, Flux const &left, Flux const &right, double a, double b,
    double ratio, double fourth, std::optional<slab::GrayStage> const &stage) {
    auto &g = cell.gas;
    auto &u = cell.u;
    double const pressure = g.getPressure();
    auto const &fl = left.face, &fr = right.face;
    for (int k = 0; k < Gas::kFields; ++k)
        g[k] = ratio * g[k] + (a * fl.gas[k] - b * fr.gas[k]);
    g[0] += (b - a) * pressure;
    if constexpr (N > 0) {
        double const transverse = .5 * (u.e - u.p), angular = u.h - u.q;
        u.e = ratio * u.e + (a * fl.rad.e - b * fr.rad.e);
        u.h = ratio * u.h + a * (fl.rad.h - transverse) - b * (fr.rad.h - transverse);
        if constexpr (N == 3) {
            double const radial = 1.5 * (u.p - fourth);
            u.q = ratio * u.q + a * (fl.rad.q - radial) - b * (fr.rad.q - radial);
        }
        if constexpr (N >= 2)
            u.p = ratio * u.p + a * (fl.rad.p - angular) - b * (fr.rad.p - angular);
        slab::exchange<N>(cell, shockOpacities(g[1]), *stage);
    } else {
        if constexpr (N < 0) {
            // Radiation work -P div v and the corresponding matter work
            // sum to a shared pressure flux on each moving face.
            double const dl = a * (left.pressure - u.p), dr = b * (right.pressure - u.p);
            g[0] += dl - dr;
            g[2] += dl * left.speed - dr * right.speed;
            u.e = ratio * u.e + a * (fl.rad.e + u.p * left.speed) -
                b * (fr.rad.e + u.p * right.speed);
        }
        double const internal = g[2] - kinetic(g);
        if (!(internal > 0 && g[1] > 0 && (N == 0 || u.e > 0)))
            throw std::runtime_error("Invalid Ensman piston state");
        g[3] = Gas::entropyTracer(internal);
    }
}

template <int N>
double closure(Cell &cell) {
    if constexpr (N > 0) return slab::close<N>(cell);
    cell.u.p = cell.u.e / 3;
    return 0;
}

template <int N>
void evolve(Run const &run) {
    Setup const s(run);
    auto const &units = s.scale;
    auto const &faces = s.faces;
    std::vector<Cell> cells(s.n);
    Diffusion diffusion(N < 0 ? s.n : 0);
    for (int i = 0; i < s.n; ++i) {
        auto const initial = s.initial(i);
        auto &cell = cells[i];
        cell = units.cell(initial, shockOpacities(initial.rho * units.density).chi);
        if constexpr (N == 0) cell.u = {};
        if constexpr (N >= 2)
            if (s.blast) radial_blast::margin(cell);
        if constexpr (N == 3) cell.u.q = radiation::closeM2Slab(cell.u.tensor()).q[0];
    }
    auto const total = [&](double time) {
        long double sum = 0;
        for (int i = 0; i < s.n; ++i)
            sum += volume(faces[i].at(time), faces[i + 1].at(time)) * (cells[i].gas[2] + cells[i].u.e);
        return sum;
    };
    auto const begin = total(0);
    double const end = run.finalTime * units.time;
    long double work = 0, out = 0;
    double time = 0;
    std::size_t steps = 0;
    while (time < end) {
        double dt = end - time;
        for (int i = 0; i < s.n; ++i) {
            auto const &g = cells[i].gas;
            double const c = std::sqrt(gasGamma * g.getPressure() / g[1]);
            double const speed = std::max(N > 0 ? 1. : 0., std::abs(velocity(g)) + c) + faces[i].speed;
            double const width = faces[i + 1].at(time) - faces[i].at(time);
            dt = std::min(dt, .35 * width / speed);
        }
        if (!(time + dt > time)) throw std::runtime_error("Ensman shell timestep stalled");
        std::optional<slab::GrayStage> stage;
        if constexpr (N > 0) stage.emplace(units.mu, gasGamma, dt, 1.);
        double r = faces[0].at(time), rn = faces[0].at(time + dt);
        double a = faces[0].area(time, dt);
        double fourth = closure<N>(cells.front());
        auto left = pistonFlux(cells.front(), faces.front().speed, fourth, N > 0);
        auto const power = [](Flux const &f) {
            return f.face.gas[2] + f.face.rad.e + (N < 0 ? f.pressure * f.speed : 0.);
        };
        work += dt * a * power(left);
        for (int i = 0; i < s.n; ++i) {
            bool const last = i + 1 == s.n;
            auto &cell = cells[i];
            auto &next = last ? cell : cells[i + 1];
            double const rr = last ? fourth : closure<N>(next);
            auto const &edge = faces[i + 1];
            double const x = edge.at(time), xn = edge.at(time + dt);
            double const b = edge.area(time, dt);
            auto const right = interface<N>(cell, next, fourth, rr, x - r, edge.speed, last);
            double const v = volume(rn, xn);
            update<N>(cell, left, right, dt * a / v, dt * b / v, volume(r, x) / v, fourth, stage);
            r = x;
            rn = xn;
            a = b;
            fourth = rr;
            left = right;
        }
        out += dt * a * power(left);
        time += dt;
        if constexpr (N < 0) diffusion.apply(s, cells, time, dt, N == -1);
        ++steps;
    }
    auto const after = total(time);
    out += diffusion.loss;
    auto const residual = std::abs(after - begin - work + out) / std::max(begin, after);
    if (!(residual < 1.e-8L && after > 0)) throw std::runtime_error("Ensman shell energy budget failed");
    std::ofstream csv;
    if (run.output) {
        csv.exceptions(std::ios::badbit | std::ios::failbit);
        csv.open(std::string(run.name) + ".csv");
        csv << "r,E,F,P,rho,v,gas_energy,Tgas,Trad,luminosity,E_initial,F_initial,Tgas_initial,"
               "r_lower,r_upper,rho_initial,r_lower_initial,r_upper_initial,comoving_luminosity\n"
            << std::setprecision(17);
    }
    double peak = 0;
    for (int i = 0; i < s.n; ++i) {
        auto &cell = cells[i];
        closure<N>(cell);
        auto const &g = cell.gas;
        auto const &u = cell.u;
        double const t = g.getPressure() / ((gasGamma - 1) * g[1] * units.cv);
        if (!(t > 0 && g[1] > 0 && u.e >= 0 && (N <= 0 || std::abs(u.h) <= (1 + 1.e-12) * u.e)))
            throw std::runtime_error("Invalid Ensman shell profile");
        peak = std::max(peak, t);
        if (!run.output) continue;
        auto ref = s.initial(i);
        if constexpr (N >= 2) {
            if (s.blast) {
                auto initial = units.cell(ref, 0);
                radial_blast::margin(initial);
                ref.energy = initial.u.e / units.energy;
            }
        }
        double const lo = faces[i].at(time) / units.distance, hi = faces[i + 1].at(time) / units.distance;
        double const radius = .5 * (lo + hi), area = sphere * sqr(radius);
        double const speed = velocity(g) * units.speed;
        double const e = u.e / units.energy, p = u.p / units.energy;
        double const fc = u.h * units.speed / units.energy;
        double const lab = N < 0 ? fc + speed * (e + p) : fc;
        double const comoving = N < 0 ? fc : fc - speed * (e + p);
        csv << radius << ',' << e << ',' << lab << ',' << p << ',' << g[1] / units.density
            << ',' << speed << ',' << g[2] / units.energy << ',' << t << ','
            << (N == 0 ? 0. : std::sqrt(std::sqrt(u.e / units.aR))) << ',' << area * lab
            << ',' << (N == 0 ? 0. : ref.energy) << ',' << ref.flux << ','
            << ref.heat / (ref.rho * units.cv * sqr(units.speed)) << ',' << lo << ',' << hi
            << ',' << ref.rho << ',' << faces[i].radius / units.distance << ','
            << faces[i + 1].radius / units.distance << ',' << area * comoving << '\n';
    }
    if (run.output) csv.close();
    double const factor = sphere / (units.energy * ipow(units.distance, 3));
    std::printf("steps=%zu energy_residual=%.12Lg max_Tgas=%.12g piston=%.17g inner_radius=%.17g "
                "initial_energy=%.17Lg energy=%.17Lg wall_work=%.17Lg escaped=%.17Lg\n",
        steps, residual, peak, s.piston, faces.front().at(time) / units.distance,
        begin * factor, after * factor, work * factor, out * factor);
}

}    // namespace problems::ensman_paper::shell
