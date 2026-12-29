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
    scattered_.resize(light.size());
    for (std::size_t j = 0; j < light.size(); ++j) scattered_[j] = light[j][3];
    auto const visit = [&](auto const &fn) {
        for (auto const &o : overlaps)
            for (std::size_t k = 0; k < bins; ++k) {
                auto const i = o.dustCell * bins + k;
                if (!dust[i].rho) continue;
                for (std::size_t g = 0; g < groups; ++g) {
                    double const a = opacity(i, g).pressure;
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
        double const absorb = opacity(i, j % groups).absorption;
        double const scatter = a - absorb;
        absorbedWork_[i] = std::fma(o.dustFraction * absorb * duration_[j], work, absorbedWork_[i]);
        scattered_[j] = std::fma(-o.lightFraction * scatter * duration_[j] / m_.ratio(),
            work, scattered_[j]);
    });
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
    denominator.resize(r);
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
    bool const variable = m_.varyingOpacity();
    bool const caloric = m_.varyingHeat();
    if (caloric || variable) temperature_.assign(n, 0);
    if (caloric) capacity_.assign(n, 0);
    if (variable) residualScale_.resize(n);
    if (cache && variable) opacity_.resize(n * groups);
    else opacity_.clear();
    // B is the band energy. dB/dU uses the local derivative rho cv(T).
    // Its cold limit is zero, including for cv proportional to T.
    auto const visit = [&](auto const &fn) {
        for (auto const &o : overlaps)
            for (std::size_t k = 0; k < bins; ++k) {
                auto const i = o.dustCell * bins + k;
                if (!dust[i].rho) continue;
                Real const capacity = caloric ? capacity_[i] : Real(dust[i].rho) * m_.cv(material(k));
                Real const temp = caloric || variable ? temperature_[i] : u[i] / capacity;
                Real const scale = m_.aR() * temp * temp * temp;
                radiation::PlanckBandSweep sweep;
                double lower = 0;
                bool const calculate = !cache || (refresh && !seen_[i]);
                for (std::size_t g = 0; g < groups; ++g) {
                    double const upper = calculate && temp ? double(m_.upper(g) / temp) : 0;
                    auto const coefficients = opacity(i, g);
                    double const a = coefficients.absorption;
                    if (a) {
                        auto const band = calculate ? sweep.integrate(lower, upper) :
                            bands_[i * groups + g];
                        if (cache && calculate) bands_[i * groups + g] = band;
                        Real const q = step * dust[i].rho * a;
                        fn(i, o.lightCell * groups + g, q * o.dustFraction,
                            q * o.lightFraction / ratio, scale * temp * band.fraction,
                            capacity ? scale * band.derivative / capacity : 0,
                            capacity ? coefficients.derivative / (a * capacity) : 0);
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
    auto &sets = sets_;
    auto const connect = [&] {
        std::fill(denominator.begin(), denominator.end(), 1);
        parent.assign(n + r, none);
        auto const root = [&](std::size_t a) {
            if (parent[a] == none) parent[a] = a;
            while (parent[a] != a) {
                parent[a] = parent[parent[a]];
                a = parent[a];
            }
            return a;
        };
        visit([&](auto i, auto j, Real, Real w, Real, Real, Real) {
            denominator[j] += w;
            auto const a = root(i), b = root(n + j);
            parent[std::max(a, b)] = std::min(a, b);
        });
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
                ratio * radVolume[(i - n) / groups] * scattered_[i - n];
        }
    };

    Real previous = std::numeric_limits<Real>::infinity();
    int halvings = 0;
    for (int iter = 0; iter < 192; ++iter) {
        if (caloric || variable) {
            for (std::size_t i = 0; i < n; ++i) {
                if (!dust[i].rho) continue;
                auto const &law = m_.laws()[material(i % bins)];
                auto const t = law.temperature(u[i] / dust[i].rho);
                temperature_[i] = t;
                if (caloric) capacity_[i] = dust[i].rho * law.cv(t);
                if (!opacity_.empty())
                    for (std::size_t g = 0; g < groups; ++g)
                        opacity_[i * groups + g] = m_.band(material(i % bins), g, t);
            }
        }
        refresh = cache;
        if (cache) seen_.assign(n, 0);
        if (!iter || variable) {
            // Recompute recoil from the unchanged incident field. Absorption
            // can switch on or off at a knot, changing the connected sets.
            pressure(dt);
            connect();
        }
        for (std::size_t j = 0; j < r; ++j) e[j] = scattered_[j];
        std::fill(diag.begin(), diag.end(), 1);
        visit([&](auto i, auto j, Real q, Real w, Real b, Real slope, Real) {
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
            sets[parent[n + j]].balance += ratio * radVolume[j / groups] * (scattered_[j] - e[j]);
        }
        for (std::size_t i = 0; i < n; ++i) {
            rhs[i] = (dust[i].thermal - u[i]) - absorbedWork_[i];
            if (parent[i] == none) continue;
            auto &set = sets[parent[i]];
            set.balance += volume[i / bins] * rhs[i];
            if (diag[i] > diag[set.pivot]) set.pivot = i;
        }
        // For the exchange coefficient q, the linearization at fixed E'
        // is -q [dB/dU + (B-E') d(log q)/dU]. Keep a monotone tangent
        // when strongly increasing absorption makes that bracket negative.
        // Only the tangent is limited. Convergence uses the full residual,
        // including the recomputed scattering work and absorption recoil.
        auto const tangent = [&](auto j, Real b, Real slope, Real logSlope) {
            if (!logSlope) return slope;
            return std::max(0.L, slope + (b - e[j]) * logSlope);
        };
        if (variable) {
            residualScale_ = diag;
            std::fill(diag.begin(), diag.end(), 1);
        }
        // For stiff emission, replace a row by the sum of the equations. This
        // preserves the small heat-capacity term in the opaque limit.
        visit([&](auto i, auto j, Real q, Real, Real b, Real slope, Real logSlope) {
            rhs[i] += q * (e[j] - b);
            slope = tangent(j, b, slope, logSlope);
            if (variable) diag[i] += q * slope;
            auto &set = sets[parent[i]];
            if (i == set.pivot) set.scale += q * slope / denominator[j];
        });
        constexpr Real tolerance = 4.e-14L;
        bool done = true;
        Real error = 0;
        for (std::size_t i = 0; i < n; ++i) {
            Real const residual = rhs[i] / (variable ? residualScale_[i] : diag[i]);
            if (variable) error = std::max(error, std::abs(residual));
            rhs[i] /= diag[i];
            if (!std::isfinite(rhs[i])) throw std::range_error("Nonfinite dust thermal residual");
            if (std::abs(residual) > tolerance * std::max(u[i], Real(dust[i].thermal)))
                done = false;
        }
        for (auto &set : sets) {
            if (std::abs(set.balance) > tolerance * set.budget) done = false;
            set.scale *= volume[set.pivot / bins];
            if (diag[set.pivot] >= 64) {
                rhs[set.pivot] = set.balance / set.scale;
                if (variable) error = std::max(error, std::abs(rhs[set.pivot]));
            }
        }
        if (done) {
            for (std::size_t i = 0; i < n; ++i) {
                for (int d = 0; d < 3; ++d) dust[i].momentum[d] += kick_[i][d];
                dust[i].thermal = double(u[i]);
                validate(dust[i]);
            }
            for (std::size_t j = 0; j < r; ++j) {
                for (int d = 0; d < 3; ++d) light[j][d] *= duration_[j] / dt;
                light[j][3] = double(e[j]);
                checkSource(light[j]);
            }
            return;
        }
        // A trial crossing a sharp transparency edge can simply undo
        // the previous step. Backtrack using the previous iterate kept
        // in otherwise idle Krylov storage. Limit retries since even a
        // good step can change the residual scaling or connected sets.
        if (variable && iter && error >= previous && halvings < 6) {
            for (std::size_t i = 0; i < n; ++i) u[i] = (u[i] + krylov_[0][i]) * .5L;
            ++halvings;
            continue;
        }
        previous = error;
        halvings = 0;
        linearSolve(rhs, delta, krylov_, [&](Array const &x, Array &y) {
            std::fill(de.begin(), de.end(), 0);
            visit([&](auto i, auto j, Real, Real w, Real b, Real slope, Real logSlope) {
                de[j] += w * tangent(j, b, slope, logSlope) * x[i];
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
            visit([&](auto i, auto j, Real q, Real, Real, Real, Real) {
                y[i] -= q * de[j] / diag[i];
            });
            for (auto const &set : sets)
                if (diag[set.pivot] >= 64) y[set.pivot] = set.response / set.scale;
        });
        if (variable) krylov_[0] = u;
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
    heat(dt);
}

}    // namespace dust
