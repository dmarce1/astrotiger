// Spherical Euler-Poisson benchmark for the AstroTiger nodal subcell limiter.
// Units are 4 pi G = 1, central density = central enthalpy = 1.
#include <algorithm>
#include <array>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

#include "nodal_hydro.hpp"

namespace {
using U = EulerState<double, 1>;
using DG = nodal::detail::Line<4>;
using Gas = std::vector<U>;
using Scalar = std::vector<double>;
constexpr int mom = 0, rho = 1, energy = 2, tau = 3;
constexpr double gam = U::kGamma, gm = U::kGammaMinusOne, radius = 3.64;
using Hllc = nodal::detail::FluxCorrection<1, 4, nodal::DensityBounds::sensor, RiemannSolver::hllc>;

struct State {
    Gas u;
    Scalar phi, g;
};
struct Stats {
    long long limited = 0, cuts = 0, flags = 0, retries = 0, stages = 0;
    double maxA = 0, maxLow = 0;
};
enum class Blend { automatic, fv, patterned, always };
enum class Model { local, raw };

double cube(double a) {
    return a * a * a;
}
double power32(double a) {
    return a * std::sqrt(a);
}
U gas(double y) {
    if (!(y > 0))
        throw std::domain_error("Nonpositive enthalpy");
    U u;
    u[rho] = power32(y);
    u[energy] = y * u[rho] / gam;
    u[tau] = U::entropyTracer(u[energy]);
    return u;
}

// Independent continuum initialization. Integrate theta and theta' in extended precision.
struct LaneEmden {
    long double r = 0, y = 1, v = 0;
    double at(double x) {
        auto const f = [](long double r, long double y, long double v) {
            return r == 0 ? -1.L / 3 : -2 * v / r - y * std::sqrt(y);
        };
        while (r < x) {
            long double const h = std::min(0.0001L, x - r);
            long double const a = v, b = f(r, y, v);
            long double const c = v + h * b / 2, d = f(r + h / 2, y + h * a / 2, c);
            long double const e = v + h * d / 2, j = f(r + h / 2, y + h * c / 2, e);
            long double const l = v + h * j, m = f(r + h, y + h * e, l);
            y += h * (a + 2 * c + 2 * e + l) / 6;
            v += h * (b + 2 * d + 2 * j + m) / 6;
            r += h;
        }
        return double(y);
    }
};

struct Run {
    int M, n;
    double h;
    Scalar x, w, area, inv, diagonal, partial;
    Stats stats;
    Model model;
    Blend blend;
    bool contact;
    Run(int elements, Model how, Blend mode, bool hllc)
      : M(elements)
      , n(4 * M)
      , h(radius / M)
      , x(n)
      , w(n)
      , area(n + 1)
      , inv(n)
      , diagonal(n)
      , partial(n)
      , model(how)
      , blend(mode)
      , contact(hllc) {
        // Positive volumes at the origin. Use four finite volumes in the innermost
        // element only. All outer elements use the LGL mass matrix times r^2.
        constexpr std::array<double, 5> edges{0., 1. / 6, 0.5, 5. / 6, 1.};
        for (int b = 0; b < n; b += 4) {
            std::array<U, 4> metric{};
            for (int j = 0; j < 4; ++j) {
                int const i = b + j;
                x[i] = h * (b / 4 + 0.5 * (1 + DG::nodes[j]));
                inv[i] = i ? 1 / x[i] : 1.5 / (edges[1] * h);
                metric[j][0] = x[i] * x[i];
                w[i] = b ? 0.5 * h * DG::weights[j] * metric[j][0] :
                           (cube(edges[j + 1] * h) - cube(edges[j] * h)) / 3;
            }
            auto const faces = nodal::detail::dgFluxes<1, 4>(metric);
            area[b] = metric[0][0];
            for (int j = 0; j < 3; ++j)
                area[b + j + 1] = b ? faces[j][0] : std::pow(edges[j + 1] * h, 2);
        }
        area[n] = x.back() * x.back();
        // Correct the shell quadrature diagonal for the kink at the field point.
        // Constant density gives Phi = -R^2/2 + r^2/6. The correction is zero
        // at DG interfaces. Never adjust the live solution to a stored star.
        State uniform;
        uniform.u.assign(n, gas(1));
        field(uniform);
        double vol = 0;
        for (int i = 0; i < n; ++i) {
            if (!i || (i % 4 != 0 && i % 4 != 3))
                diagonal[i] = -0.5 * radius * radius + x[i] * x[i] / 6 - uniform.phi[i];
            partial[i] = cube(x[i]) / 3 - vol;
            vol += w[i];
        }
    }

    // Isolated spherical Green function. Co-located endpoints have two masses
    // but exactly one potential. The map is linear and self-adjoint in w.
    void field(State &s) const {
        s.phi.resize(n);
        s.g.resize(n);
        long double exterior = 0, interior = 0;
        for (int i = n - 1; i >= 0; --i) {
            s.phi[i] = -double(exterior);
            exterior += w[i] * s.u[i][rho] * inv[i];
        }
        for (int i = 0; i < n; ++i) {
            double const r = s.u[i][rho];
            s.g[i] = i ? -(double(interior) + partial[i] * r) * inv[i] * inv[i] : 0.;
            interior += w[i] * r;
            s.phi[i] += diagonal[i] * r - double(interior) * inv[i];
            if (i % 4 == 0 && i) {
                s.phi[i] = s.phi[i - 1];
                s.g[i] = s.g[i - 1] = -double(interior - w[i] * r) * inv[i] * inv[i];
            }
        }
    }

    State initial(bool discrete) const {
        State s;
        s.u.resize(n);
        LaneEmden le;
        for (int i = 0; i < n; ++i)
            s.u[i] = gas(le.at(x[i]));
        field(s);
        if (!discrete)
            return s;
        for (int iter = 0; iter < 100; ++iter) {
            double change = 0;
            for (int i = 0; i < n; ++i) {
                U const u = gas(1 + (s.phi[0] - s.phi[i]));
                change = std::max(change, std::abs(u[rho] - s.u[i][rho]));
                s.u[i] = u;
            }
            field(s);
            if (change < 2.e-15)
                return s;
        }
        throw std::runtime_error("Hydrostatic iteration did not converge");
    }
    // At gamma=5/3 the three ratios are z^(3/2), z^(5/2), z^(3/2).
    std::array<U, 4> background(State const &s, int b) const {
        std::array<U, 4> e{};
        if (model == Model::raw)
            return e;
        int a = b;
        for (int i = b + 1; i < b + 4; i++)
            if (s.phi[i] > s.phi[a])
                a = i;
        double const r = s.u[a][rho], p = s.u[a].getPressure(), h = gam * p / (gm * r);
        double const t = U::entropyTracer(p / gm);
        for (int j = 0; j < 4; j++) {
            double const z = 1 + (s.phi[a] - s.phi[b + j]) / h;
            double const ratio = z * std::sqrt(z);
            e[j][rho] = r * ratio;
            e[j][energy] = p / gm * ratio * z;
            e[j][tau] = t * ratio;
        }
        return e;
    }
    static double speed(U const &u) {
        auto const v = u.eigenvalues(0);
        return std::max(-v.lower(), v.upper());
    }
    static void check(U const &u, char const *place) {
        if (!std::isfinite(u[energy]) || !std::isfinite(u[tau]) || !std::isfinite(u[rho]) ||
            !(u[rho] > 0 && u[tau] > 0 && u.energyResidual(1 / u[rho]) > 0))
            throw std::domain_error(place);
    }
    static double maxnorm(U const &u) {
        double a = 0;
        for (double v : u)
            a = std::max(a, std::abs(v));
        return a;
    }
    // The energy component of a face carries gas energy flux plus potential transport.
    static U scatter(U f, double phi) {
        f[energy] -= phi * f[rho];
        return f;
    }

    State fe(State const &s, double dt) {
        ++stats.stages;
        State out;
        out.u.resize(n);
        Gas low(n), anti(n);
        U surface{};
        for (int b = 0; b < n; b += 4) {
            auto e = background(s, b);
            // Largest common fraction in [0,1] leaving an admissible residual in the closed cone.
            // The residual itself is never used as a thermodynamic state.
            if (model == Model::local) {
                double scale = 1;
                for (int i = 0; i < 4; i++) {
                    auto const &v = s.u[b + i];
                    double const a = v[rho] * e[i][energy], d = e[i][rho] * v[energy];
                    double const disc =
                        (a - d) * (a - d) + 2 * e[i][rho] * e[i][energy] * v[mom] * v[mom];
                    double const cap =
                        2 * v[rho] * v.energyResidual(1 / v[rho]) / (a + d + std::sqrt(disc));
                    scale = std::min({scale, cap, v[tau] / e[i][tau]});
                }
                for (auto &v : e)
                    v *= scale;
            }
            auto const at = [&](int j) -> U const & { return s.u[b + j]; };
            std::array<U, 4> flux{}, highInput{}, pot{}, du{};
            for (int j = 0; j < 4; ++j) {
                int const i = b + j;
                du[j] = at(j) - e[j];
                flux[j] = at(j).flux(0);
                flux[j][mom] -= gm * e[j][energy];
                pot[j][0] = s.phi[i];
                highInput[j] = flux[j];
                highInput[j][energy] += s.phi[i] * at(j)[mom];
                highInput[j] *= x[i] * x[i];
            }
            auto const high = nodal::detail::dgFluxes<1, 4>(highInput);
            auto const ph = nodal::detail::dgFluxes<1, 4>(pot);
            U left = surface;
            left[mom] -= area[b] * gm * e[0][energy];
            for (int j = 0; j < 4; ++j) {
                int const i = b + j;
                U right;
                if (j == 3) {
                    U exterior;
                    if (i + 1 == n) {
                        exterior = at(j);
                        exterior[mom] *= -1;
                    } else
                        exterior = s.u[i + 1];
                    surface = Hllc::lowFlux(at(j), exterior, 0);
                    if (i + 1 == n) {
                        // Stationary reflecting wall. Retain the Riemann pressure.
                        surface[rho] = surface[energy] = surface[tau] = 0;
                    }
                    surface[energy] += s.phi[i] * surface[rho];
                    surface *= area[i + 1];
                    right = surface;
                    right[mom] -= area[i + 1] * gm * e[j][energy];
                } else {
                    if (contact) {
                        // Apply HLLC only to full states, never to a difference state.
                        right = Hllc::lowFlux(at(j), at(j + 1), 0);
                        if (e[j][rho] > 0 && e[j + 1][rho] > 0)
                            right -= Hllc::lowFlux(e[j], e[j + 1], 0);
                    } else {
                        double const speedMax = std::max(speed(at(j)), speed(at(j + 1)));
                        right = 0.5 * (flux[j] + flux[j + 1] - speedMax * (du[j + 1] - du[j]));
                    }
                    right[energy] += ph[j][0] * right[rho];
                    right *= area[i + 1];
                    if (b) {
                        anti[i] = high[j] - right;
                        stats.maxA = std::max(stats.maxA, maxnorm(anti[i]));
                    }
                }
                U rate = scatter(left - right, s.phi[i]) * (1 / w[i]);
                rate[mom] += du[j][rho] * s.g[i] +
                    (area[i + 1] - area[i]) * (at(j).getPressure() - gm * e[j][energy]) / w[i];
                stats.maxLow = std::max(stats.maxLow, maxnorm(rate));
                low[i] = at(j) + dt * rate;
                check(low[i], "FV predictor");
                left = right;
            }
        }
        std::copy_n(low.begin(), 4, out.u.begin());
        for (int b = 4; b < n; b += 4) {
            bool const local = blend == Blend::always ||
                nodal::detail::troubled<4>([&](int j) -> U const & { return s.u[b + j]; });
            stats.flags += local;
            std::array<nodal::detail::DensityBudget<double>, 4> budget{};
            std::array<U, 4> delta{};
            for (int j = 0; j < 3; j++) {
                int const i = b + j;
                budget[j].add(-dt / w[i] * anti[i][rho], local);
                budget[j + 1].add(dt / w[i + 1] * anti[i][rho], local);
            }
            for (int j = 0; j < 4; j++) {
                int const i = b + j;
                double const r = low[i][rho], l = low[i - 1][rho],
                             q = low[std::min(i + 1, n - 1)][rho];
                budget[j].limit(r, std::min({r, l, q}), std::max({r, l, q}));
            }
            for (int j = 0; j < 3; j++) {
                int const i = b + j;
                auto const &a = budget[j];
                auto const &z = budget[j + 1];
                double const f = anti[i][rho];
                double theta = f > 0 ? std::min(a.minus, z.plus) :
                    f < 0            ? std::min(a.plus, z.minus) :
                                       1;
                if (blend == Blend::fv)
                    theta = 0;
                if (blend == Blend::patterned)
                    theta = std::array{0., 0.37, 1.}[(j + b / 4) % 3];
                stats.limited += theta < 1;
                delta[j] -= (dt * theta / w[i]) * scatter(anti[i], s.phi[i]);
                delta[j + 1] += (dt * theta / w[i + 1]) * scatter(anti[i], s.phi[i + 1]);
            }
            double lambda = 1;
            for (int j = 0; j < 4; j++)
                lambda = nodal::detail::positivityFactor<1, double>(low[b + j], delta[j], lambda);
            if (blend == Blend::patterned && b % 8 == 0)
                lambda *= 0.41;
            stats.cuts += lambda < 1;
            for (int j = 0; j < 4; j++)
                out.u[b + j] = low[b + j] + lambda * delta[j];
        }
        // Correct the gas energy after the actual limited density is known.
        field(out);
        for (int i = 0; i < n; i++) {
            auto &u = out.u[i];
            u[energy] -= 0.5 * (u[rho] - s.u[i][rho]) * (out.phi[i] - s.phi[i]);
            check(u, "work");
            if (u[rho] < 0.1 * low[i][rho] || u[tau] < 0.1 * low[i][tau] ||
                u.energyResidual(1 / u[rho]) < 0.1 * low[i].energyResidual(1 / low[i][rho]))
                throw std::domain_error("post-work relative floor violation");
        }
        return out;
    }
    // Blend total energy E + rho*phi/2, then convert to gas energy.
    State mix(State const &a, State const &b, double t) const {
        State out = a;
        for (int i = 0; i < n; i++) {
            U const du = b.u[i] - a.u[i];
            double const dp = b.phi[i] - a.phi[i];
            out.u[i] += t * du;
            out.u[i][energy] += 0.5 * t * (1 - t) * du[rho] * dp;
            out.phi[i] += t * dp;
            out.g[i] += t * (b.g[i] - a.g[i]);
            check(out.u[i], "mix");
        }
        return out;
    }
    State rk(State const &orig, double dt) {
        State s = orig;
        State anchor;
        for (int j = 1; j <= 10; j++) {
            s = fe(s, dt / 6);
            if (j == 5) {
                anchor = mix(orig, s, 0.9);
                s = mix(orig, s, 0.4);
            }
            if (j == 10)
                s = mix(anchor, s, 0.6);
        }
        return s;
    }
    void advance(State &s, double dt, int level = 0) {
        auto const save = stats;
        try {
            s = rk(s, dt);
        } catch (std::domain_error const &) {
            if (level >= 12)
                throw;
            stats = save;
            ++stats.retries;
            advance(s, 0.5 * dt, level + 1);
            advance(s, 0.5 * dt, level + 1);
        }
    }
    std::array<long double, 2> totals(State const &s) const {
        std::array<long double, 2> sum{};
        for (int i = 0; i < n; ++i) {
            auto const &u = s.u[i];
            sum[0] += w[i] * u[rho];
            sum[1] += w[i] * (u[energy] + 0.5 * u[rho] * s.phi[i]);
        }
        return sum;
    }
    double gap(State const &s) const {
        double lo = 1e30, hi = -lo;
        for (int i = 0; i < n; ++i) {
            double const c = gam * s.u[i].getPressure() / (gm * s.u[i][rho]) + s.phi[i];
            lo = std::min(lo, c);
            hi = std::max(hi, c);
        }
        return hi - lo;
    }
};
struct Errors {
    double rhoMax = 0, pMax = 0, velocity = 0, mach = 0, central = 0, relRho = 0, relP = 0,
           mass = 0, etot = 0, phi = 0, kinetic = 0;
    void update(
        Run const &r, State const &s, State const &init, std::array<long double, 2> const &start) {
        auto const now = r.totals(s);
        mass = std::max(mass, double(std::abs((now[0] - start[0]) / start[0])));
        etot = std::max(etot, double(std::abs((now[1] - start[1]) / start[1])));
        central = std::max(central, std::abs(s.u[0][rho] - init.u[0][rho]));
        double ke = 0;
        for (int i = 0; i < r.n; ++i) {
            auto const &u = s.u[i];
            auto const &v = init.u[i];
            double const dr = std::abs(u[rho] - v[rho]);
            double const p = gm * u.energyResidual(1 / u[rho]);
            double const dp = std::abs(p - gm * v.energyResidual(1 / v[rho]));
            double const speed = std::abs(u[mom] / u[rho]);
            ke += 0.5 * r.w[i] * speed * std::abs(u[mom]);
            rhoMax = std::max(rhoMax, dr);
            pMax = std::max(pMax, dp);
            velocity = std::max(velocity, speed);
            mach = std::max(mach, speed / std::sqrt(gam * p / u[rho]));
            relRho = std::max(relRho, dr / v[rho]);
            relP = std::max(relP, dp / v.getPressure());
            phi = std::max(phi, std::abs(s.phi[i] - init.phi[i]));
        }
        kinetic = std::max(kinetic, ke);
    }
    void print() const {
        std::cout << ',' << rhoMax << ',' << pMax << ',' << velocity << ',' << mach << ','
                  << central << ',' << relRho << ',' << relP << ',' << mass << ',' << etot << ','
                  << phi << ',' << kinetic;
    }
};
}    // namespace

int main(int argc, char **argv) try {
    if (argc != 7)
        throw std::invalid_argument(
            "Usage: nodal_polytrope LLF|HLLC cells discrete|continuum|pulse wb|raw "
            "auto|mixed|fv|always dynamical_times");
    std::string const flux = argv[1], kind = argv[3], model = argv[4], mode = argv[5];
    int const m = std::stoi(argv[2]);
    double const duration = std::stod(argv[6]);
    if ((flux != "HLLC" && flux != "LLF") || m < 4 || m > 4096 ||
        (kind != "discrete" && kind != "continuum" && kind != "pulse") ||
        (model != "wb" && model != "raw") ||
        (mode != "auto" && mode != "mixed" && mode != "fv" && mode != "always") ||
        !(duration > 0 && duration <= 1000))
        throw std::invalid_argument("Invalid parameters");
    Run r(m, model == "wb" ? Model::local : Model::raw,
        mode == "mixed"      ? Blend::patterned :
            mode == "fv"     ? Blend::fv :
            mode == "always" ? Blend::always :
                               Blend::automatic,
        flux == "HLLC");
    State s = r.initial(kind != "continuum");

    if (kind == "pulse") {
        for (int i = 0; i < r.n; ++i) {
            auto &u = s.u[i];
            u[energy] *= 1 + 1.e-4 * std::exp(-r.x[i] * r.x[i]);
            u[tau] = U::entropyTracer(u[energy]);
        }
    }
    double const initialGap = r.gap(s);
    State const init = s;
    auto const start = r.totals(init);
    double const tdyn = std::sqrt(cube(radius) / double(start[0]));
    int const every = std::max(1, int(std::ceil(tdyn * std::sqrt(gm) / (1.6 * r.h))));
    double const dt = tdyn / (10 * every);
    int const steps = int(std::ceil(duration * 10 * every));
    Errors peak;
    std::cout << std::scientific << std::setprecision(12)
              << "flux,elements,initial,gravity,limiter,step,time_dyn,tdyn,dt,rho_edge,initial_gap,"
                 "final_gap,"
              << "peak_drho,peak_dp,peak_v,peak_mach,peak_center,peak_local_drho,peak_local_dp,"
                 "peak_dmass,peak_detot,peak_dphi,peak_ke,"
              << "final_drho,final_dp,final_v,final_mach,final_center,final_local_drho,final_local_"
                 "dp,final_dmass,final_detot,final_dphi,final_ke,"
              << "stages,flagged,limited,rescales,retries,peak_FV_rate,peak_anti\n";
    for (int j = 1; j <= steps; ++j) {
        try {
            r.advance(s, dt);
        } catch (std::domain_error const &e) {
            std::cerr << "rejected step " << j << " at t_dyn=" << double(j - 1) / (10 * every)
                      << " ";
            throw;
        }
        peak.update(r, s, init, start);
        if (j % every && j != steps)
            continue;
        State fresh = s;
        r.field(fresh);
        Errors now;
        now.update(r, fresh, init, start);
        auto const &a = r.stats;
        std::cout << flux << ',' << m << ',' << kind << ',' << model << ',' << mode << ',' << j
                  << ',' << j * dt / tdyn << ',' << tdyn << ',' << dt << ',' << init.u.back()[rho]
                  << ',' << initialGap << ',' << r.gap(fresh);
        peak.print();
        now.print();
        std::cout << ',' << a.stages << ',' << a.flags << ',' << a.limited << ',' << a.cuts << ','
                  << a.retries << ',' << a.maxLow << ',' << a.maxA << '\n';
    }
    return 0;
} catch (std::exception const &e) {
    std::cerr << e.what() << '\n';
    return 1;
}
