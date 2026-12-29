#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <stdexcept>
#include <vector>

#include "dust_thermal.hpp"

namespace dust {

namespace {

// An initially empty band can receive thermal emission. M1 transport
// separately requires strictly positive energy in each transported band.
void checkSource(RadiationPressure::Light const &u) {
    if (u[3] == 0 && u[0] == 0 && u[1] == 0 && u[2] == 0) return;
    RadiationPressure::check(u);
}

}    // namespace

// Apply the total impulse before assigning work to individual bands.
// Every ray uses the same midpoint momentum for each grain population.
void ThermalSystem::pressure(double dt) {
    auto const bins = m_.bins(), groups = m_.groups();
    duration_.assign(light.size(), 0.);
    kick_.assign(dust.size(), Vector{});
    absorbedWork_.assign(dust.size(), 0.);
    auto const visit = [&](auto const &fn) {
        for (auto const &o : overlaps)
            for (std::size_t k = 0; k < bins; ++k) {
                auto const i = o.dustCell * bins + k;
                if (!dust[i].rho) continue;
                for (std::size_t g = 0; g < groups; ++g) {
                    double const a = m_.pressure(k, g);
                    if (a) fn(o, i, o.lightCell * groups + g, a);
                }
            }
    };
    visit([&](Overlap const &o, auto i, auto j, double a) {
        duration_[j] = std::fma(o.lightFraction * a, dust[i].rho, duration_[j]);
    });
    for (auto &chi : duration_) {
        if (!std::isfinite(chi)) throw std::overflow_error("Dust extinction overflow");
        chi = double(dt / (1.L + static_cast<long double>(dt) * m_.c() * chi / m_.ratio()));
    }
    visit([&](Overlap const &o, auto i, auto j, double a) {
        double const weight = o.dustFraction * duration_[j] * a * dust[i].rho;
        for (int d = 0; d < 3; ++d)
            kick_[i][d] = std::fma(weight, light[j][d], kick_[i][d]);
    });
    visit([&](Overlap const &o, auto i, auto j, double a) {
        double work = 0.;
        for (int d = 0; d < 3; ++d) {
            double const mid = std::fma(.5, kick_[i][d], dust[i].momentum[d]);
            work = std::fma(mid, light[j][d], work);
        }
        // Absorbed photon energy supplies both recoil and heat. Only
        // elastic scattering needs a separate debit from the light.
        double const absorb = m_.absorption(i % bins, j % groups);
        double const scatter = a - absorb;
        absorbedWork_[i] = std::fma(o.dustFraction * absorb * duration_[j], work, absorbedWork_[i]);
        light[j][3] = std::fma(-o.lightFraction * scatter * duration_[j] / m_.ratio(),
            work, light[j][3]);
    });
    for (std::size_t i = 0; i < dust.size(); ++i) {
        for (int d = 0; d < 3; ++d) dust[i].momentum[d] += kick_[i][d];
        validate(dust[i]);
    }
    for (std::size_t j = 0; j < light.size(); ++j) {
        auto &u = light[j];
        for (int d = 0; d < 3; ++d) u[d] *= duration_[j] / dt;
        checkSource(u);
    }
}

namespace {

using Real = long double;
using Array = std::vector<Real>;

Real dot(Array const &x, Array const &y) {
    Real sum = 0;
    for (std::size_t i = 0; i < x.size(); ++i) sum += x[i] * y[i];
    return sum;
}

// BiCGSTAB on the diagonally scaled Jacobian. For one dust cell or one
// radiation cell this is identity minus a low-rank matrix. Crossing cell
// boundaries on nonnested grids does not require a dense global matrix.
void linearSolve(Array const &rhs, Array &x, std::array<Array, 4> &work, auto const &apply) {
    auto const n = rhs.size();
    auto &[r, p, v, t] = work;
    r = rhs;
    p.assign(n, 0);
    v.assign(n, 0);
    t.resize(n);
    x.assign(n, 0);
    Real rho = 1, alpha = 1, omega = 1;
    Real const tol = 1.e-28L * dot(rhs, rhs);
    if (!tol) return;
    for (int iter = 0; iter < 256; ++iter) {
        Real const next = dot(rhs, r);
        if (!next || !omega) break;
        Real const beta = next / rho * alpha / omega;
        for (std::size_t i = 0; i < n; ++i)
            p[i] = r[i] + beta * (p[i] - omega * v[i]);
        rho = next;
        apply(p, v);
        Real const scale = dot(rhs, v);
        if (!scale) break;
        alpha = rho / scale;
        for (std::size_t i = 0; i < n; ++i) {
            r[i] -= alpha * v[i];
            x[i] += alpha * p[i];
        }
        if (dot(r, r) <= tol) return;
        apply(r, t);
        Real const norm = dot(t, t);
        if (!norm) break;
        omega = dot(t, r) / norm;
        for (std::size_t i = 0; i < n; ++i) {
            r[i] -= omega * t[i];
            x[i] += omega * r[i];
        }
        if (dot(r, r) <= tol) return;
    }
    throw std::runtime_error("Dust thermal linear solve stalled");
}

}    // namespace

void ThermalSystem::heat(double dt) {
    auto const bins = m_.bins(), groups = m_.groups();
    auto const n = dust.size(), r = light.size();
    Real const step = Real(dt) * m_.c(), ratio = m_.ratio();
    auto &[u, rhs, diag, delta, denominator, e, de, volume, radVolume] = fields_;
    u.resize(n);
    rhs.resize(n);
    diag.assign(n, 0);
    denominator.assign(r, 1);
    e.resize(r);
    de.resize(r);
    volume.assign(n / bins, 1);
    radVolume.assign(r / groups, 1);
    // Local meshes have uniform dust cells. On owner stars with one
    // coarse radiation cell, fine dust leaves can have unequal volumes.
    for (auto const &o : overlaps) {
        if (radVolume.size() == 1) volume[o.dustCell] = Real(o.lightFraction) / o.dustFraction;
        else radVolume[o.lightCell] = Real(o.dustFraction) / o.lightFraction;
    }
    for (std::size_t i = 0; i < n; ++i) u[i] = dust[i].thermal;

    // Reuse Planck integrals across overlaps and linear iterations if
    // the table fits within linear workspace. Stream wider tables.
    bool const cache = groups <= 2 * (n + r) / n;
    if (cache) bands_.resize(n * groups);
    bool refresh = true;
    if (cache) seen_.assign(n, 0);
    // B is the energy in the band. The slope is dB/dU with U = rho cv T.
    auto const visit = [&](auto const &fn) {
        for (auto const &o : overlaps)
            for (std::size_t k = 0; k < bins; ++k) {
                auto const i = o.dustCell * bins + k;
                if (!dust[i].rho) continue;
                Real const capacity = Real(dust[i].rho) * m_.cv(k);
                Real const temp = u[i] / capacity;
                Real const scale = m_.aR() * temp * temp * temp;
                radiation::PlanckBandSweep sweep;
                double lower = 0;
                bool const calculate = !cache || (refresh && !seen_[i]);
                for (std::size_t g = 0; g < groups; ++g) {
                    double const upper = calculate && temp ? double(m_.upper(g) / temp) : 0;
                    double const a = m_.absorption(k, g);
                    if (a) {
                        auto const band = calculate ? sweep.integrate(lower, upper) :
                            bands_[i * groups + g];
                        if (cache && calculate) bands_[i * groups + g] = band;
                        Real const q = step * dust[i].rho * a;
                        fn(i, o.lightCell * groups + g, q * o.dustFraction,
                            q * o.lightFraction / ratio, scale * temp * band.fraction,
                            scale * band.derivative / capacity);
                    }
                    lower = upper;
                }
                if (cache && refresh) seen_[i] = 1;
            }
        refresh = false;
    };
    // Transparent rows never contribute to a convergence scale. A spectral
    // gap may also disconnect two absorbing populations in the same cell.
    // Each connected set has its own energy invariant.
    constexpr auto none = std::size_t(-1);
    auto &parent = labels_;
    parent.assign(n + r, none);
    auto const root = [&](std::size_t a) {
        if (parent[a] == none) parent[a] = a;
        while (parent[a] != a) {
            parent[a] = parent[parent[a]];
            a = parent[a];
        }
        return a;
    };
    visit([&](auto i, auto j, Real, Real w, Real, Real) {
        denominator[j] += w;
        auto const a = root(i), b = root(n + j);
        parent[std::max(a, b)] = std::min(a, b);
    });
    auto &sets = sets_;
    sets.clear();
    for (std::size_t i = 0; i < parent.size(); ++i)
        if (parent[i] != none) parent[i] = root(i);
    for (std::size_t i = 0; i < parent.size(); ++i) {
        if (parent[i] == none) continue;
        if (parent[i] == i) {
            parent[i] = sets.size();
            sets.push_back({i});
        } else parent[i] = parent[parent[i]];
        sets[parent[i]].budget += i < n ? volume[i / bins] * dust[i].thermal :
            ratio * radVolume[(i - n) / groups] * light[i - n][3];
    }
    if (sets.empty()) return;

    for (int iter = 0; iter < 128; ++iter) {
        for (std::size_t j = 0; j < r; ++j) e[j] = light[j][3];
        refresh = cache && iter;
        if (refresh) seen_.assign(n, 0);
        std::fill(diag.begin(), diag.end(), 1);
        visit([&](auto i, auto j, Real q, Real w, Real b, Real slope) {
            e[j] += w * b;
            diag[i] += q * slope;
        });
        for (auto &set : sets) {
            set.balance = 0;
            set.scale = 1;
        }
        for (std::size_t j = 0; j < r; ++j) {
            e[j] /= denominator[j];
            if (parent[n + j] == none) continue;
            sets[parent[n + j]].balance += ratio * radVolume[j / groups] * (light[j][3] - e[j]);
        }
        for (std::size_t i = 0; i < n; ++i) {
            rhs[i] = (dust[i].thermal - u[i]) - absorbedWork_[i];
            if (parent[i] == none) continue;
            auto &set = sets[parent[i]];
            set.balance += volume[i / bins] * rhs[i];
            if (diag[i] > diag[set.pivot]) set.pivot = i;
        }
        // For stiff emission, replace a row by the sum of the equations. This
        // preserves the small heat-capacity term in the opaque limit.
        visit([&](auto i, auto j, Real q, Real, Real b, Real slope) {
            rhs[i] += q * (e[j] - b);
            auto &set = sets[parent[i]];
            if (i == set.pivot) set.scale += q * slope / denominator[j];
        });
        constexpr Real tolerance = 4.e-14L;
        bool done = true;
        for (std::size_t i = 0; i < n; ++i) {
            rhs[i] /= diag[i];
            if (!std::isfinite(rhs[i])) throw std::range_error("Nonfinite dust thermal residual");
            if (std::abs(rhs[i]) > tolerance * std::max(u[i], Real(dust[i].thermal)))
                done = false;
        }
        for (auto &set : sets) {
            if (std::abs(set.balance) > tolerance * set.budget) done = false;
            set.scale *= volume[set.pivot / bins];
            if (diag[set.pivot] >= 64) rhs[set.pivot] = set.balance / set.scale;
        }
        if (done) {
            for (std::size_t i = 0; i < n; ++i) {
                dust[i].thermal = double(u[i]);
                validate(dust[i]);
            }
            for (std::size_t j = 0; j < r; ++j) {
                light[j][3] = double(e[j]);
                checkSource(light[j]);
            }
            return;
        }
        linearSolve(rhs, delta, krylov_, [&](Array const &x, Array &y) {
            std::fill(de.begin(), de.end(), 0);
            visit([&](auto i, auto j, Real, Real w, Real, Real slope) {
                de[j] += w * slope * x[i];
            });
            for (auto &set : sets) set.response = 0;
            for (std::size_t j = 0; j < r; ++j) {
                de[j] /= denominator[j];
                if (parent[n + j] != none)
                    sets[parent[n + j]].response += ratio * radVolume[j / groups] * de[j];
            }
            for (std::size_t i = 0; i < n; ++i) {
                y[i] = x[i];
                if (parent[i] != none)
                    sets[parent[i]].response += volume[i / bins] * x[i];
            }
            visit([&](auto i, auto j, Real q, Real, Real, Real) {
                y[i] -= q * de[j] / diag[i];
            });
            for (auto const &set : sets)
                if (diag[set.pivot] >= 64) y[set.pivot] = set.response / set.scale;
        });
        Real damping = 1;
        for (std::size_t i = 0; i < n; ++i)
            if (delta[i] < -u[i] && u[i] > 0)
                damping = std::min(damping, -.9L * u[i] / delta[i]);
        for (std::size_t i = 0; i < n; ++i)
            u[i] = std::max(0.L, u[i] + damping * delta[i]);
    }
    throw std::runtime_error("Dust temperature did not converge");
}

void ThermalSystem::solve(double dt) {
    if (!(dt >= 0 && std::isfinite(dt)) || dust.empty() || light.empty() || overlaps.empty() ||
        dust.size() % m_.bins() || light.size() % m_.groups())
        throw std::invalid_argument("Invalid dust thermal source");
    for (auto const &o : overlaps)
        if (o.dustCell >= dust.size() / m_.bins() || o.lightCell >= light.size() / m_.groups() ||
            !(o.dustFraction > 0 && o.dustFraction <= 1 && o.lightFraction > 0 && o.lightFraction <= 1))
            throw std::invalid_argument("Invalid thermal overlap");
    for (auto const &u : dust) validate(u);
    for (auto const &u : light) checkSource(u);
    if (!dt || !m_.active()) return;
    pressure(dt);
    heat(dt);
}

}    // namespace dust
