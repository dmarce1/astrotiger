#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <numbers>
#include <span>
#include <stdexcept>
#include <vector>

#include "dust_phase.hpp"
#include "dust_phase_mixture.hpp"
#include "dust_phase_newton.hpp"

namespace dust {
namespace {

using phase_detail::Array;
using phase_detail::Real;
using Vec = std::array<Real, 3>;
using Light = RadiationPressure::Light;

Real cube(Real x) { return x * x * x; }

void require(bool ok) {
    if (!ok) throw std::invalid_argument("Invalid dust phase material, state or overlap");
}

void checkLight(Light const &u) {
    if (u[3] || u[0] || u[1] || u[2]) RadiationPressure::check(u);
}

void coverage(std::vector<PhaseSystem::Link> const &links, std::size_t n, std::size_t other) {
    Array left(n), right(other);
    for (auto const &l : links) {
        require(l.dustCell < n && l.partner < other && l.dustFraction > 0 &&
            l.partnerFraction > 0 && l.dustFraction <= 1 && l.partnerFraction <= 1);
        left[l.dustCell] += l.dustFraction;
        right[l.partner] += l.partnerFraction;
    }
    for (auto w : left) require(std::abs(w - 1) < 1.e-12L);
    for (auto w : right) require(std::abs(w - 1) < 1.e-12L);
}

// Five unknowns per population and per gas cell. Radiation energy and
// momentum are eliminated analytically for each set of trial temperatures,
// vapor densities, radii and material velocities.
struct Row {
    Real mass, temperature, velocity, heat;
    Vec old;
};

struct Trial {
    Real amount, t, rho;
    Vec v;
    Real incoming, speed;
    bool depleted;
};

struct Photons {
    Real absorption, pressure, emission, work;
};

// Only material data are shared between light links. Refill every
// active row for each Newton residual, including both GMRES probes.
struct PhaseBand {
    Real absorption, pressure, black{};
};

std::size_t spectrumSize(std::size_t populations, std::size_t groups) {
    // Cover up to eight fine cells with four bins and eight groups.
    // Stream larger components, including connected nonnested meshes.
    return populations <= 256 / groups ? populations * groups : 0;
}

class Exchange {
    PhaseSystem &s;
    ThermalModel const &law;
    PhaseMaterial const &mat;
    Real const gm, cv, factor;
    std::size_t const n, bins, groups;
    std::vector<Row> scale;
    std::vector<Trial> state;
    Array oldRadius;
    std::vector<Vec> kick;
    std::vector<Photons> photons;

    Real core(std::size_t k) const { return mat.core.empty() ? 0 : mat.core[k]; }

    Real capacity(PhaseGas const &g, Real vapor) const {
        return (Real(g.rho - g.vapor) * mat.gasConstant + vapor * mat.vaporConstant) / gm;
    }

    // Return the extinction per unit volume. The number of grains stays
    // fixed while the area changes as r^2. The original opacity is per
    // reference mass, so no division by a disappearing radius is needed.
    using Band = PhaseBand;
    std::vector<Band> spectrum;

    Band band(std::size_t i, std::size_t g) const {
        auto const &d = state[i];
        auto const k = i % bins;
        Real const area = s.seeds[i] * d.amount * d.amount;
        auto const sizes = law.grains();
        auto const sample = [&](std::size_t j) {
            auto const b = law.band(j, g, d.t);
            Real const w = area * sizes[j].radius / sizes[k].radius;
            return Band{w * b.absorption, w * b.pressure};
        };
        if (!mat.interpolateRadii || bins == 1) return sample(k);
        Real const a = sizes[k].radius * d.amount;
        auto const pos = std::upper_bound(sizes.begin(), sizes.end(), a,
            [](Real x, Grain const &grain) { return x < grain.radius; });
        auto const j = std::size_t(pos - sizes.begin());
        if (!j || j == bins) return sample(j ? bins - 1 : 0);
        Real const f = (a - sizes[j - 1].radius) / (sizes[j].radius - sizes[j - 1].radius);
        auto const lo = sample(j - 1), hi = sample(j);
        return {std::lerp(lo.absorption, hi.absorption, f), std::lerp(lo.pressure, hi.pressure, f)};
    }

    void visitLight(auto const &fn) const {
        for (auto const &l : s.lightLinks) {
            for (std::size_t k = 0; k < bins; ++k) {
                auto const i = l.dustCell * bins + k;
                if (!state[i].rho) continue;
                for (std::size_t g = 0; g < groups; ++g) {
                    auto const b = spectrum.empty() ? band(i, g) : spectrum[i * groups + g];
                    if (b.pressure) fn(l, i, l.partner * groups + g, b);
                }
            }
        }
    }

    Real emission(std::size_t i, std::size_t g) const {
        Real const t = state[i].t;
        if (!t) return 0;
        auto const b = radiation::planckBand(g ? double(law.upper(g - 1) / t) : 0.,
            double(law.upper(g) / t));
        return law.aR() * cube(t) * t * b.fraction;
    }

    // Rebuild from the unchanged incident field on every evaluation.
    // Accumulate all impulses before computing the midpoint radiation
    // work. Each band pays its own share exactly once.
    void radiation(Real dt, Array &f) {
        std::fill(kick.begin(), kick.end(), Vec{});
        if (s.light.empty()) return;
        if (!spectrum.empty()) {
            for (std::size_t i = 0; i < n; ++i) {
                if (!state[i].rho) continue;
                for (std::size_t g = 0; g < groups; ++g) {
                    auto &b = spectrum[i * groups + g];
                    b = band(i, g);
                    if (b.pressure && b.absorption) b.black = emission(i, g);
                }
            }
        }
        std::fill(photons.begin(), photons.end(), Photons{});
        Real const step = dt * law.c() / law.ratio();
        visitLight([&](auto const &l, auto i, auto j, Band b) {
            auto &p = photons[j];
            p.pressure += step * l.partnerFraction * b.pressure;
            if (b.absorption) {
                Real const w = step * l.partnerFraction * b.absorption;
                p.absorption += w;
                p.emission += w * (spectrum.empty() ? emission(i, j % groups) : b.black);
            }
        });
        visitLight([&](auto const &l, auto i, auto j, Band b) {
            Real const q = dt * l.dustFraction * b.pressure / (1 + photons[j].pressure);
            for (int a = 0; a < 3; ++a) kick[i][a] += q * s.light[j][a];
        });
        visitLight([&](auto const &l, auto i, auto j, Band b) {
            Real work = 0;
            for (int a = 0; a < 3; ++a)
                work += (scale[i].old[a] + .5L * kick[i][a] / s.dust[i].rho) * s.light[j][a];
            work *= dt / (1 + photons[j].pressure);
            photons[j].work += l.partnerFraction * (b.pressure - b.absorption) * work / law.ratio();
            f[5 * i + 1] += l.dustFraction * b.absorption * work;
        });
        visitLight([&](auto const &l, auto i, auto j, Band b) {
            if (!b.absorption) return;
            auto const &p = photons[j];
            Real const black = spectrum.empty() ? emission(i, j % groups) : b.black;
            Real const net = (s.light[j][3] - p.work - black +
                (p.emission - p.absorption * black)) / (1 + p.absorption);
            f[5 * i + 1] -= dt * law.c() * l.dustFraction * b.absorption * net;
        });
    }

    void evaluate(Array const &x, Array &f, Real dt) {
        std::fill(f.begin(), f.end(), 0);
        for (std::size_t i = 0; i < state.size(); ++i) {
            auto &d = state[i];
            auto const &r = scale[i];
            d.t = std::max(0.L, x[5 * i + 1]) * r.temperature;
            for (int a = 0; a < 3; ++a) d.v[a] = x[5 * i + a + 2] * r.velocity;
            if (i < n) {
                d.amount = x[5 * i];
                d.rho = s.seeds[i] * cube(d.amount);
                d.incoming = 0;
                if (s.seeds[i])
                    f[5 * i + 1] = d.rho * law.energy(i % bins, d.t) - s.dust[i].thermal;
            } else {
                auto const &g = s.gas[i - n];
                d.amount = x[5 * i] * r.mass;
                d.rho = Real(g.rho - g.vapor) + d.amount;
                d.incoming = d.amount * mat.vaporConstant * std::sqrt(d.t);
                d.speed = std::sqrt(std::max(0.L, gm * capacity(g, d.amount) * d.t / d.rho));
                f[5 * i] = d.amount - g.vapor;
                f[5 * i + 1] = capacity(g, g.vapor) * d.t - g.thermal;
            }
        }
        radiation(dt, f);
        for (std::size_t i = 0; i < state.size(); ++i) {
            Real const rho = i < n ? s.dust[i].rho : s.gas[i - n].rho;
            if (!rho) continue;
            // Relative to the pressure kick, donor momentum at the new
            // velocity converts the backward Euler kinetic defect to heat.
            for (int a = 0; a < 3; ++a) {
                Real const dp = rho * (state[i].v[a] - scale[i].old[a]) - (i < n ? kick[i][a] : 0);
                f[5 * i + 2 + a] = dp;
                f[5 * i + 1] -= .5L * dp * dp / rho;
            }
        }

        for (auto const &l : s.gasLinks) {
            Real const input = l.dustFraction * state[n + l.partner].incoming;
            for (std::size_t k = 0; k < bins; ++k)
                state[l.dustCell * bins + k].incoming += input;
        }
        for (std::size_t i = 0; i < n; ++i) {
            if (!s.seeds[i]) continue;
            auto const k = i % bins;
            auto &d = state[i];
            auto const &grain = law.grains()[k];
            d.speed = dt * factor / (Real(grain.radius) * grain.materialDensity);
            Real const out = d.t && d.speed ? mat.referencePressure * std::exp(mat.activationTemperature *
                (1.L / mat.referenceTemperature - 1 / d.t)) / std::sqrt(d.t) : 0;
            Real const target = oldRadius[i] + d.speed * (d.incoming - out);
            d.depleted = target <= core(k);
            f[5 * i] = d.amount - std::max(core(k), target);
        }

        // The surface flux is integrated over the exact swept area. The
        // evaporation term is common to all gas neighbors. Eliminate it
        // using the radius equation, including at the core constraint.
        for (auto const &l : s.gasLinks) {
            auto const j = n + l.partner;
            auto const &g = state[j];
            for (std::size_t k = 0; k < bins; ++k) {
                auto const i = l.dustCell * bins + k;
                if (!s.seeds[i]) continue;
                auto const &d = state[i];
                Real const a = oldRadius[i], b = d.amount;
                Real const swept = s.seeds[i] * (a * a + a * b + b * b);
                Real const dm = swept * ((b - a) + d.speed * (g.incoming - d.incoming));
                Real const cond = std::max(0.L, dm), evap = std::max(0.L, -dm);
                f[5 * j] += l.partnerFraction * dm;

                auto const &grain = law.grains()[k];
                Real const k0 = dt * std::sqrt(8.L / std::numbers::pi_v<Real>) * g.rho *
                    g.speed * (s.seeds[i] * b * b) / (Real(grain.radius) * grain.materialDensity);
                Real const drag = mat.drag ? k0 : 0;
                Real const heat = 1.5L * mat.accommodation * k0 * gm *
                    capacity(s.gas[l.partner], g.amount) / g.rho * (g.t - d.t);
                Real slip2 = 0;
                for (int q = 0; q < 3; ++q) {
                    Real const dv = g.v[q] - d.v[q];
                    slip2 += dv * dv;
                    f[5 * i + 2 + q] -= l.dustFraction * (drag + cond) * dv;
                    f[5 * j + 2 + q] += l.partnerFraction * (drag + evap) * dv;
                }
                // Subtract cv*Tg times the vapor equation from the gas
                // equation. The vapor energy zero L is carried by mass,
                // never charged a second time as an external heat source.
                f[5 * j + 1] += l.partnerFraction *
                    (evap * cv * (g.t - d.t) + heat - (drag + .5L * evap) * slip2);
                f[5 * i + 1] -= l.dustFraction * (cond * (cv * g.t + mat.latentHeat) -
                    evap * (cv * d.t + mat.latentHeat) + heat + .5L * cond * slip2);
            }
        }
        for (std::size_t i = 0; i < state.size(); ++i) {
            auto const &r = scale[i];
            if (i < n && !s.seeds[i]) {
                for (int a = 0; a < 5; ++a) f[5 * i + a] = x[5 * i + a];
                continue;
            }
            if (i >= n) f[5 * i] /= r.mass;
            f[5 * i + 1] /= r.heat;
            Real const rho = i < n ? s.dust[i].rho : s.gas[i - n].rho;
            for (int a = 0; a < 3; ++a) f[5 * i + 2 + a] /= rho * r.velocity;
        }
    }

    void project(Array &x) const {
        for (std::size_t i = 0; i < state.size(); ++i) {
            Real const lo = i < n && s.seeds[i] ? core(i % bins) : 0;
            x[5 * i] = std::max(lo, x[5 * i]);
            x[5 * i + 1] = std::max(0.L, x[5 * i + 1]);
        }
    }

    void finish(bool commit) const {
        for (std::size_t i = 0; i < n; ++i) {
            if (!s.seeds[i]) continue;
            auto const &d = state[i];
            State u;
            Real const rho = d.depleted ? s.seeds[i] * cube(core(i % bins)) : d.rho;
            if (rho > 0) {
                u.rho = double(rho);
                require(u.rho > 0);
                u.thermal = double(rho * law.energy(i % bins, d.t));
                for (int a = 0; a < 3; ++a) u.momentum[a] = double(rho * d.v[a]);
                validate(u);
            }
            if (commit) {
                s.dust[i] = u;
                if (!u.rho) s.seeds[i] = 0;
            }
        }
        for (std::size_t j = 0; j < s.gas.size(); ++j) {
            auto const &p = state[n + j];
            PhaseGas g{double(p.rho), double(p.amount), {}, double(capacity(s.gas[j], p.amount) * p.t)};
            require(g.rho > 0 && std::isfinite(g.rho) && g.vapor >= 0 && g.vapor <= g.rho &&
                g.thermal > 0 && std::isfinite(g.thermal));
            for (int a = 0; a < 3; ++a) {
                g.momentum[a] = double(p.rho * p.v[a]);
                require(std::isfinite(g.momentum[a]));
            }
            if (commit) s.gas[j] = g;
        }
        for (std::size_t j = 0; j < s.light.size(); ++j) {
            auto const &p = photons[j];
            auto u = s.light[j];
            u[3] = double((u[3] - p.work + p.emission) / (1 + p.absorption));
            for (int a = 0; a < 3; ++a) u[a] = double(u[a] / (1 + p.pressure));
            checkLight(u);
            if (commit) s.light[j] = u;
        }
    }

public:
    Exchange(PhaseSystem &system, ThermalModel const &m, PhaseMaterial const &p, double gamma)
      : s(system), law(m), mat(p), gm(gamma), cv(p.vaporConstant / gm),
        factor(p.sticking / std::sqrt(2 * std::numbers::pi_v<Real> * p.vaporConstant)),
        n(s.dust.size()), bins(m.bins()), groups(m.groups()), scale(n + s.gas.size()),
        state(scale.size()), oldRadius(n), kick(n), photons(s.light.size()),
        spectrum(s.light.empty() ? 0 : spectrumSize(n, groups)) {}

    void run(double dt) {
        Array x(5 * scale.size());
        // Scale the vapor equation by the local reservoir. Even a trace
        // of vapor can receive the entire overlapping grain mass.
        for (auto const &l : s.gasLinks) {
            Real solids = 0;
            for (std::size_t k = 0; k < bins; ++k)
                solids += s.dust[l.dustCell * bins + k].rho;
            scale[n + l.partner].mass += l.partnerFraction * solids;
        }
        for (std::size_t i = 0; i < scale.size(); ++i) {
            auto &r = scale[i];
            Real t, rho;
            if (i < n) {
                auto const &d = s.dust[i];
                if (!d.rho) continue;
                rho = d.rho;
                auto const k = i % bins;
                t = law.laws()[k].temperature(d.thermal / rho);
                oldRadius[i] = std::cbrt(rho / s.seeds[i]);
                require(oldRadius[i] >= core(k) * (1 - 1.e-14L));
                x[5 * i] = std::max(oldRadius[i], core(k));
                r.heat = d.thermal ? d.thermal : rho * law.energy(k, mat.referenceTemperature);
            } else {
                auto const &g = s.gas[i - n];
                rho = g.rho;
                t = g.thermal / capacity(g, g.vapor);
                r.heat = g.thermal;
                r.mass += g.vapor;
                if (!r.mass) r.mass = rho;
                x[5 * i] = g.vapor / r.mass;
            }
            r.temperature = t ? t : mat.referenceTemperature;
            x[5 * i + 1] = t / r.temperature;
            r.velocity = std::sqrt(mat.gasConstant * r.temperature);
            auto const &p = i < n ? s.dust[i].momentum : s.gas[i - n].momentum;
            for (int a = 0; a < 3; ++a) {
                r.old[a] = p[a] / rho;
                r.velocity = std::max(r.velocity, std::abs(r.old[a]));
            }
            for (int a = 0; a < 3; ++a) x[5 * i + 2 + a] = r.old[a] / r.velocity;
        }
        auto const initial = x;
        phase_detail::Newton solver(x.size());
        auto const solve = [&](Real step) {
            return solver.solve(x, [&](auto const &z, auto &f) { evaluate(z, f, step); },
                [&](auto &z) { project(z); });
        };
        // Continuation is only a way to obtain a better initial guess.
        // Every trial uses the same input state, including the last full dt.
        if (!solve(dt)) {
            Real step = dt;
            int cuts = 0;
            do {
                if (++cuts > 32) throw std::runtime_error("Dust phase iteration stalled");
                step *= .5L;
                x = initial;
            } while (!solve(step));
            while (step < dt) {
                step *= 2;
                if (!solve(step)) throw std::runtime_error("Dust phase continuation stalled");
            }
        }
        finish(false);
        finish(true);
    }
};

}    // namespace

PhaseSystem::PhaseSystem(ThermalModel const &law, PhaseMaterial const &p, double gm)
  : model_(law), material_(p), gammaMinusOne_(gm) {
    for (double v : {gm, p.gasConstant, p.vaporConstant, p.referenceTemperature,
             p.referencePressure, p.activationTemperature})
        require(v > 0 && std::isfinite(v));
    require(p.latentHeat >= 0 && std::isfinite(p.latentHeat) &&
        p.sticking >= 0 && p.sticking <= 1 && p.accommodation >= 0 && p.accommodation <= 1);
    require(p.core.empty() || p.core.size() == law.bins());
    for (double r : p.core) require(r >= 0 && r <= 1);
    for (std::size_t i = 1; i < law.bins(); ++i) {
        require(law.grains()[i].materialDensity == law.grains()[0].materialDensity);
        if (p.interpolateRadii) require(law.grains()[i].radius > law.grains()[i - 1].radius);
    }
}

void PhaseSystem::clear() {
    gas.clear();
    dust.clear();
    seeds.clear();
    light.clear();
    gasLinks.clear();
    lightLinks.clear();
}

double PhaseSystem::radius(std::size_t i) const {
    auto const mass = seeds.at(i);
    return mass ? model_.grains()[i % model_.bins()].radius * std::cbrt(dust.at(i).rho / mass) : 0;
}

void PhaseSystem::solve(double dt) {
    require(dt >= 0 && std::isfinite(dt) && !gas.empty() && !dust.empty() &&
        dust.size() % model_.bins() == 0 && light.size() % model_.groups() == 0 &&
        seeds.size() == dust.size());
    auto const cells = dust.size() / model_.bins();
    coverage(gasLinks, cells, gas.size());
    if (light.empty()) require(lightLinks.empty());
    else coverage(lightLinks, cells, light.size() / model_.groups());
    bool active = false;
    for (std::size_t i = 0; i < dust.size(); ++i) {
        validate(dust[i]);
        require(seeds[i] >= 0 && std::isfinite(seeds[i]) && bool(seeds[i]) == bool(dust[i].rho));
        active |= seeds[i] > 0;
    }
    for (auto const &g : gas) {
        require(g.vapor >= 0 && g.vapor <= g.rho && g.rho > 0 && g.thermal > 0);
        validate({g.rho, g.momentum, g.thermal});
    }
    for (auto const &u : light) checkLight(u);
    if (dt && active) Exchange(*this, model_, material_, gammaMinusOne_).run(dt);
}

}    // namespace dust

#include "dust_phase_mixture.ipp"
