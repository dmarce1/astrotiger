// Ensman (1994), ApJ 424, §§4.1–4.2, Figs. 1 and 6–7.
// Static hydrogen, gray Eddington diffusion, CGS throughout.
#pragma once

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <iomanip>
#include <limits>
#include <numbers>
#include <stdexcept>
#include <string>
#include <vector>

#include "constants.hpp"
#include "ensman.hpp"
#include "problems.hpp"

namespace problems::ensman_paper {
namespace diffusion_detail {

inline constexpr double inner = 1.e6;
inline constexpr double outer = ensman::detail::sphereRadius;
inline constexpr double bulb = 1.e38;
inline constexpr double fourPi = 4 * std::numbers::pi;

struct State {
    double e, t;
};

struct Shell {
    double r, volume, conductance;
    State old, trial;
    double capacity, chi;
    double base, fraction, intercept, slope;
};

// With 297 zones, make 290 equal masses then bisect the outer shell
// seven times, as in §4.1. The outermost optical depth is about 0.021.
inline double radius(int face, int n) {
    if (!face) return inner;
    if (face == n) return outer;
    int const coarse = n - std::min(7, n / 32);
    double const f = face < coarse ? double(face) / coarse :
        1 - std::ldexp(1. / coarse, coarse - 1 - face);
    return std::cbrt(std::lerp(inner * inner * inner, outer * outer * outer, f));
}

struct Model {
    Constants const cgs = getCgsConstants();
    double const cv = cgs.kB / (ensman::kMu * ensman::kHydrogenMass * (ensman::kGamma - 1));
    double const conductivity = fourPi * cgs.c / (3 * ensman::kSphereChi);
    // Ensman Eq. 12 at tau=0 with the exact gray-atmosphere Hopf value.
    // Apply the Robin condition at the face, not the final cell center.
    double const surface = std::numbers::sqrt3 * bulb / (fourPi * outer * outer * cgs.c);

    double temperature(double e) const {
        return std::sqrt(std::sqrt(e / cgs.aR));
    }

    double equilibrium(double r) const {
        return surface + (bulb / conductivity) * ((outer - r) / (r * outer));
    }

    State initial(double r, bool heating) const {
        double const e = heating ? cgs.aR * (800. * 800. * 800. * 800.) +
            (3.16e36 / conductivity) * ((outer - r) / (r * outer)) : equilibrium(r);
        return {e, temperature(e)};
    }

    void setup(std::vector<Shell> &mesh, bool heating) const {
        double lo = inner;
        int const n = int(mesh.size());
        for (int i = 0; i < n; ++i) {
            double const hi = radius(i + 1, n);
            auto &cell = mesh[i];
            // r^{-1} averaged in 4 pi r^2 dr. Integrating Fick's law
            // between these radii preserves Eq. 9 on any shell spacing.
            double const s = hi * hi + lo * (hi + lo);
            cell.r = (2. / 3) * s / (lo + hi);
            cell.volume = (fourPi / 3) * (hi - lo) * s;
            cell.capacity = ensman::kSphereDensity * cv;
            cell.chi = ensman::kSphereChi;
            cell.old = initial(cell.r, heating);
            if (i) {
                auto &prev = mesh[i - 1];
                prev.conductance = conductivity * prev.r * cell.r / (cell.r - prev.r);
            }
            lo = hi;
        }
        mesh.back().conductance = bulb / equilibrium(mesh.back().r);
    }

    long double total(std::vector<Shell> const &mesh) const {
        long double value = 0;
        for (auto const &cell : mesh)
            value += cell.volume * std::fma(cell.capacity, cell.old.t, cell.old.e);
        return value;
    }

    // Material elimination in backward Euler (Zhang et al. 2013,
    // doi:10.1088/0067-0049/204/1/7, §3.2). Linearize a T^4 at the last
    // iterate. Delta T = base + slope E_new relative to the accepted T.
    // In LTE replace the material equation by E_new = a T_new^4.
    // Solve the sum of the energy equations so the exchange cancels,
    // including when a preceding hydro step left E_old != a T_old^4.
    double attempt(std::vector<Shell> &mesh, bool lte, double fraction,
        double power, double dt, double maxChange = .05) const {
        constexpr double retry = std::numeric_limits<double>::infinity();
        double const scale = dt * cgs.c * fraction;
        for (int iteration = 0; iteration < 32; ++iteration) {
            // Tridiagonal elimination in luminosity form. After each row
            // dt L_out = b - a E_next. Carry the positive conductance
            // directly to avoid subtracting two large diagonal terms.
            double a = 0, b = dt * power;
            for (auto &cell : mesh) {
                double const t = iteration ? cell.trial.t : cell.old.t;
                double const q = (4 * cgs.aR) * t * t * t;
                double const z = scale * cell.chi;
                cell.slope = lte ? 1 / q : z / (cell.capacity + z * q);
                cell.base = cell.slope * q * std::fma(.75, t, -cell.old.t);
                a += cell.volume * std::fma(cell.capacity, cell.slope, 1.);
                b += cell.volume * std::fma(-cell.capacity, cell.base, cell.old.e);
                double const k = dt * cell.conductance;
                double const inv = 1 / (a + k);
                cell.intercept = b * inv;
                cell.fraction = k * inv;
                a *= cell.fraction;
                b *= cell.fraction;
            }
            double next = 0, error = 0, change = 0;
            bool positive = true;
            for (auto i = mesh.rbegin(); i != mesh.rend(); ++i) {
                auto &cell = *i;
                auto const old = cell.old;
                auto const last = iteration ? cell.trial : old;
                double const e = std::fma(cell.fraction, next, cell.intercept);
                double const t = old.t + std::fma(cell.slope, e, cell.base);
                if (!(t > 0 && std::isfinite(e) && std::isfinite(t))) return retry;
                positive &= e > 0;
                cell.trial = {e, t};
                next = e;
                change = std::max({change, std::abs(t - old.t) / old.t, std::abs(e - old.e) / old.e});
                error = std::max({error, std::abs(t - last.t) / t, std::abs(e - last.e) / std::max(e, old.e)});
            }
            if (change > maxChange) return change;
            if ((!lte && !fraction) || error < 2.e-13) return positive ? change : retry;
        }
        return retry;
    }
};

inline void write(Run const &run, Model const &model, std::vector<Shell> const &mesh,
    bool heating, double power) {
    std::ofstream csv;
    csv.exceptions(std::ios::failbit | std::ios::badbit);
    csv.open(std::string(run.name) + ".csv");
    csv << "r,E,F,P,rho,v,gas_energy,Tgas,Trad,luminosity,E_initial,F_initial,Tgas_initial,"
           "r_lower,r_upper,luminosity_outer,E_equilibrium\n"
        << std::setprecision(17);
    double lo = inner, in = power;
    for (int i = 0; i < run.width; ++i) {
        auto const &cell = mesh[i];
        double const hi = radius(i + 1, run.width);
        auto const [e, t] = cell.old;
        double const out = cell.conductance * (i + 1 < run.width ? e - mesh[i + 1].old.e : e);
        double const r = cell.r;
        double const area = fourPi * r * r;
        double const f = (fourPi / 3) * (r - lo) * (r * r + lo * (r + lo)) / cell.volume;
        double const luminosity = std::lerp(in, out, f);
        auto const initial = model.initial(r, heating);
        csv << r << ',' << e << ',' << luminosity / area << ',' << e / 3 << ','
            << ensman::kSphereDensity << ",0," << cell.capacity * t << ',' << t << ','
            << model.temperature(e) << ',' << luminosity << ',' << initial.e << ','
            << (heating ? 3.16e36 : bulb) / area << ',' << initial.t << ',' << lo << ',' << hi
            << ',' << out << ',' << model.equilibrium(r) << '\n';
        in = out;
        lo = hi;
    }
    csv.close();
}

}    // namespace diffusion_detail

inline void diffusion(Run const &run, bool heating, bool oneTemperature, double absorptionFraction) {
    using namespace diffusion_detail;
    if (run.width < 4 || run.width > 1000000 || !(run.finalTime > 0 && std::isfinite(run.finalTime)) ||
        !(absorptionFraction >= 0 && absorptionFraction <= 1))
        throw std::invalid_argument("Invalid Ensman diffusion parameters");
    Model const model;
    std::vector<Shell> mesh(run.width);
    model.setup(mesh, heating);
    long double const begin = model.total(mesh);
    double const power = heating ? bulb : 0;
    long double escaped = 0;
    double time = 0, step = 1;
    int steps = 0, retries = 0;
    while (time < run.finalTime) {
        double const dt = std::min(step, run.finalTime - time);
        if (!(time + dt > time) || steps >= 1000000)
            throw std::runtime_error("Ensman diffusion step stalled");
        double const change = model.attempt(mesh, oneTemperature, absorptionFraction, power, dt);
        if (change > .05) {
            step = .25 * dt;
            if (++retries > 32) throw std::runtime_error("Ensman diffusion solve did not converge");
            continue;
        }
        for (auto &cell : mesh) {
            cell.old = cell.trial;
            if (oneTemperature) cell.old.t = model.temperature(cell.old.e);
        }
        auto const &last = mesh.back();
        escaped += dt * (last.conductance * last.old.e);
        time += dt;
        ++steps;
        retries = 0;
        // Resolve even the late exponential decay of the scattering case.
        step = dt * (.002 / std::max(.002 / 1.5, change));
    }
    auto const end = model.total(mesh);
    long double const injected = run.finalTime * power;
    long double const residual = std::abs((end - begin) + (escaped - injected)) / (begin + injected);
    if (!(residual < 1.e-8L))
        throw std::runtime_error("Ensman diffusion energy budget failed");
    if (run.output) write(run, model, mesh, heating, power);
    double error = 0;
    for (auto const &cell : mesh)
        error = std::max(error, std::abs(cell.old.e / model.equilibrium(cell.r) - 1));
    auto const &last = mesh.back();
    std::printf("steps=%d energy_residual=%.17Lg heating=%d temperatures=%d absorption_fraction=%.17g "
                "inner_luminosity=%.17g outer_luminosity=%.17g initial_energy=%.17Lg energy=%.17Lg "
                "injected=%.17Lg escaped=%.17Lg equilibrium_linf=%.17g\n",
        steps, residual, int(heating), oneTemperature ? 1 : 2, absorptionFraction, power,
        last.conductance * last.old.e, begin, end, injected, escaped, error);
}

}    // namespace problems::ensman_paper
