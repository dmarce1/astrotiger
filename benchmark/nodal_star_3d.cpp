// Full Cartesian Euler-Poisson experiment with a free boundary and no atmosphere.
// Build against AstroTiger's nodal headers and FFTW double precision.
#include <algorithm>
#include <array>
#include <bit>
#include <chrono>
#include <cmath>
#include <cstdlib>
#ifdef ASTROTIGER_STELLAR_LIMITER_AUDIT
#include <fstream>
#endif
#include <iomanip>
#include <iostream>
#include <limits>
#include <numbers>
#include <optional>
#include <stdexcept>
#include <string>
#include <vector>

#ifndef ASTROTIGER_NODAL_MULTIGRID
#include <fftw3.h>
#endif

#include "nodal_stellar.hpp"
#ifdef ASTROTIGER_NODAL_SIMD_GRAVITY
#include "nodal_simd_gravity.hpp"
#endif

namespace {
using namespace nodal::stellar;
constexpr double G = 1 / (4 * std::numbers::pi), length = 10;

#ifdef ASTROTIGER_NODAL_MULTIGRID
bool useSimdSmoother() {
    auto const * const env = std::getenv("ASTROTIGER_GRAVITY_SMOOTHER");
    std::string const mode = env ? env : "simd";
    if (mode != "simd" && mode != "scalar")
        throw std::invalid_argument("ASTROTIGER_GRAVITY_SMOOTHER must be scalar or simd");
    return mode == "simd";
}

nodal::HermiteOptions hermiteOptions() {
    auto const * const env = std::getenv("ASTROTIGER_GRAVITY_HERMITE");
    std::string const mode = env ? env : "0";
    if (mode == "0")
        return {};
    if ((mode.size() == 1 || (mode.size() == 3 && mode.starts_with("fv"))) && mode.back() >= '1' &&
        mode.back() <= '3')
        return {.degree = mode.back() - '0', .finiteVolume = mode.size() == 3};
    if (mode.size() == 6 && mode.starts_with("james") && mode.back() >= '1' && mode.back() <= '3')
        return {.degree = mode.back() - '0', .james = true};
    if (mode.size() == 4 && mode.starts_with("jet") && mode.back() >= '1' && mode.back() <= '3')
        return {.degree = mode.back() - '0', .james = true, .independent = true};
    throw std::invalid_argument(
        "ASTROTIGER_GRAVITY_HERMITE must be 0, 1..3, fv1..fv3, james1..james3 or jet1..jet3");
}

struct Mesh : IsolatedMesh {
    explicit Mesh(int side)
      : IsolatedMesh(side, length, G, 24, useSimdSmoother(), hermiteOptions()) {}
};
#else
int padded(int size) {
    for (int n = 2 * size;; ++n) {
        int k = n;
        for (int p : {2, 3, 5})
            while (k % p == 0)
                k /= p;
        if (k == 1)
            return n;
    }
}
// Deposit LGL masses onto a finer uniform mesh by trilinear interpolation.
// The transpose gathers Phi. Apply the centered gradient before gathering g.
struct Mesh : Geometry {
    std::vector<int> base;
    int P, nfft, nfreq;
    double dx;
    std::array<std::array<double, 8>, N> weights{};
    std::array<int, 8> shift{};
    Values data, kernel;
    fftw_complex *freq;
    fftw_plan forward, inverse;
    explicit Mesh(int side)
      : Geometry(side, length)
      , base(n)
      , P(padded(3 * M + 1))
      , nfft(P * P * P)
      , nfreq(P * P * (P / 2 + 1))
      , dx(h / 3)
      , data(nfft)
      , kernel(nfreq)
      , freq(fftw_alloc_complex(nfreq)) {
        if (!freq)
            throw std::bad_alloc();
        forward = fftw_plan_dft_r2c_3d(P, P, P, data.data(), freq, FFTW_ESTIMATE);
        inverse = fftw_plan_dft_c2r_3d(P, P, P, freq, data.data(), FFTW_ESTIMATE);
        if (!forward || !inverse)
            throw std::runtime_error("Cannot create FFTW plan");
        for (int d = 0; d < 8; ++d)
            shift[d] = (d / 4) * P * P + (d / 2 % 2) * P + d % 2;
        for (int i = 0; i < n; ++i) {
            base[i] = 0;
            V t{};
            for (int a = 0; a < 3; ++a) {
                int const j = (i / N) / step[a] % M, k = (i % N) / stride[a] % 4;
                double const u = 1.5 * (1 + Line::nodes[k]);
                int const b = std::min(int(u), 2);
                base[i] = P * base[i] + 3 * j + b;
                t[a] = u - b;
            }
            if (i < N)
                for (int d = 0; d < 8; ++d)
                    weights[i][d] = ((d & 4) ? t[0] : 1 - t[0]) * ((d & 2) ? t[1] : 1 - t[1]) *
                        ((d & 1) ? t[2] : 1 - t[2]);
        }
        // Doubled isolated Green function. Average 1/r over the central cube.
        for (int i = 0; i < nfft; ++i) {
            int r2 = 0;
            for (int b : {P * P, P, 1}) {
                int const l = i / b % P, d = std::min(l, P - l);
                r2 += d * d;
            }
            double const k = r2 ? 1 / std::sqrt(double(r2)) :
                                  3 * std::log(2 + std::sqrt(3.0)) - 0.5 * std::numbers::pi;
            data[i] = -G * k / (dx * nfft);
        }
        fftw_execute(forward);
        for (int i = 0; i < nfreq; i++)
            kernel[i] = freq[i][0];
    }
    Mesh(Mesh const &) = delete;
    Mesh &operator=(Mesh const &) = delete;
    ~Mesh() {
        fftw_destroy_plan(forward);
        fftw_destroy_plan(inverse);
        fftw_free(freq);
    }
    template <bool force = true>
    void field(State &s) {
        std::fill(data.begin(), data.end(), 0.);
        for (int i = 0; i < n; ++i) {
            auto const &q = geo[i];
            double const m = q.w * s.u[i][rho];
            if (!m)
                continue;
            for (int d = 0; d < 8; ++d)
                data[base[i] + shift[d]] += m * weights[i % N][d];
        }
        fftw_execute(forward);
        for (int i = 0; i < nfreq; ++i) {
            freq[i][0] *= kernel[i];
            freq[i][1] *= kernel[i];
        }
        fftw_execute(inverse);
        for (int i = 0; i < n; ++i) {
            double phi = 0;
            V g{};
            for (int d = 0; d < 8; ++d) {
                double const w = weights[i % N][d];
                if (!w)
                    continue;
                int const id = base[i] + shift[d];
                phi += w * data[id];
                if constexpr (!force)
                    continue;
                int stepGrid = P * P;
                for (int a = 0; a < 3; ++a) {
                    int const prev = (id / stepGrid) % P ? id - stepGrid : id + stepGrid * (P - 1);
                    g[a] += w * (data[prev] - data[id + stepGrid]);
                    stepGrid /= P;
                }
            }
            s.phi[i] = phi;
            if constexpr (force)
                for (int a = 0; a < 3; ++a)
                    s.g[i][a] = g[a] / (2 * dx);
        }
    }
};
#endif

#ifdef ASTROTIGER_NODAL_SIMD_GRAVITY
using Run = nodal::SimdHydro<3, 4>::SelfGravity;
#else
using Run = Evolution<Mesh>;
#endif

// An isolated, centered, uniformly rotating polytrope. Only these five
// volume integrals enter the reconstruction. No field or point values
// from the live solution survive this reduction.
struct StarIntegrals {
    long double mass = 0, tracer = 0;
    Impulse angular{};
    StarIntegrals(Mesh const &m, Gas const &gas) {
        for (int i = 0; i < m.n; ++i) {
            auto const &u = gas[i];
            if (!u[rho])
                continue;
            long double const w = m.geo[i].w;
            mass += w * u[rho];
            tracer += w * u[tau];
            addMoment(angular, m.geo[i].x, Impulse{w * u[0], w * u[1], w * u[2]});
        }
    }
};
struct Recovery {
    V spin{};
    double coefficient = 0, bernoulli = 0, residual = 0, dm = 0, dL = 0;
    int iterations = 0;
};
Recovery recover(Mesh &m, StarIntegrals const &target, State &model) {
    if (!(target.mass > 0 && target.tracer > 0))
        throw std::domain_error("empty or invalid SCF constraints");
    Recovery fit;
    double const mean = double(target.tracer / target.mass);
    double const A = gammaGas * std::pow(mean, gammaGas);
    fit.coefficient = A;
    // Cold start from a compact spherical polynomial on the box, even
    // for a perturbed or oblique star. This seed carries no spin data.
    long double seed = 0;
    for (int i = 0; i < m.n; ++i) {
        double const z = std::max(0., 1 - 4 * norm2(m.geo[i].x) / (length * length));
        auto &u = model.u[i];
        u = U{};
        u[rho] = (z * z) * (z * z);
        seed += m.geo[i].w * u[rho];
    }
    for (auto &u : model.u)
        u[rho] *= double(target.mass / seed);
    double level = 0;
    for (int step = 1; step <= 160; ++step) {
        m.field<false>(model);
        // Full inertia about the box center, including the off-diagonal
        // terms for a tilted axis. Solve J Omega = L at fixed total L.
        RotationFit::Tensor j{};
        for (int i = 0; i < m.n; ++i) {
            double const density = model.u[i][rho];
            if (!density)
                continue;
            V const &x = m.geo[i].x;
            long double const mass = m.geo[i].w * density;
            for (int d = 0; d < 3; ++d) {
                int const b = (d + 1) % 3, c = (d + 2) % 3;
                j[d][d] += mass * (x[b] * x[b] + x[c] * x[c]);
                j[b][c] -= mass * x[b] * x[c];
                j[c][b] = j[b][c];
            }
        }
        auto const omega = RotationFit::solve(j, target.angular, magnitude(target.angular), 0);
        for (int a = 0; a < 3; ++a)
            fit.spin[a] = double(omega[a]);
        // Enforce point symmetry of the isolated model, never of the
        // gas. Opposite nodes have equal weights on this centered mesh.
        double upper = -std::numeric_limits<double>::infinity();
        for (int i = 0; i < m.n / 2; ++i) {
            int const k = m.n - 1 - i;
            double const psi =
                .5 * (model.phi[i] + model.phi[k] - norm2(cross(fit.spin, m.geo[i].x)));
            model.u[i][E] = psi;
            upper = std::max(upper, psi);
        }
        // The mass is monotone and convex in the Bernoulli constant.
        // Newton from the previous level, with a guaranteed upper restart.
        upper += A * std::pow(double(target.mass) / (length * length * length), gm);
        if (step == 1)
            level = upper;
        for (int iter = 0;; ++iter) {
            if (iter == 32)
                throw std::domain_error("SCF mass iteration failed");
            long double mass = 0, derivative = 0;
            for (int i = 0; i < m.n / 2; ++i) {
                double const z = (level - model.u[i][E]) / A;
                if (z <= 0)
                    continue;
                double const w = 2 * m.geo[i].w * std::sqrt(z);
                mass += w * z;
                derivative += w;
            }
            if (std::abs(mass - target.mass) <= 4.e-15L * target.mass)
                break;
            level = derivative > 0 ?
                std::min(upper, level + double((target.mass - mass) * gm * A / derivative)) :
                upper;
        }
        double delta = 0, peak = 0;
        for (int i = 0; i < m.n / 2; ++i) {
            auto &u = model.u[i];
            double const h = std::max(0., level - u[E]);
            double const density = power32(h / A);
            delta = std::max(delta, std::abs(density - u[rho]));
            peak = std::max(peak, density);
            u[rho] = density;
            u[E] = density * h / gammaGas;
            u[tau] = mean * density;
            model.u[m.n - 1 - i] = u;
        }
        if (!(peak > 0 && std::isfinite(peak)))
            throw std::domain_error("invalid fitted stellar density");
        if (delta > 3.e-15 * peak)
            continue;
        fit.iterations = step;
        fit.bernoulli = level;
        m.field(model);
        for (int i = 0; i < m.n; ++i) {
            auto &u = model.u[i];
            auto const &x = m.geo[i].x;
            auto const v = cross(fit.spin, x);
            double const h = u[rho] ? gammaGas * u[E] / u[rho] : 0.;
            fit.residual = std::max(
                fit.residual, std::abs(h - std::max(0., level - model.phi[i] + .5 * norm2(v))));
            if (!u[rho])
                continue;
            for (int d = 0; d < 3; ++d) {
                if (std::abs(x[d]) >= length / 2)
                    throw std::domain_error("recovered star touches the box boundary");
                u[d] = v[d] * u[rho];
            }
            u[E] += .5 * norm2(v) * u[rho];
        }
        StarIntegrals const check(m, model.u);
        fit.dm = double(std::abs(check.mass / target.mass - 1));
        Impulse diff{};
        for (int a = 0; a < 3; ++a)
            diff[a] = check.angular[a] - target.angular[a];
        fit.dL = double(magnitude(diff));
        return fit;
    }
    throw std::domain_error(
        "SCF did not converge for the measured mass, tracer and angular momentum");
}

// Lane-Emden n=3/2 integrated independently, interpolated from a fine table.
struct LaneEmden {
    Values y{1.};
    static constexpr double dr = 0.0001;
    double surface = 0;
    LaneEmden() {
        double v = 0;
        auto const f = [](double r, double t, double u) {
            return r == 0 ? -1. / 3 : -2 * u / r - power32(std::max(t, 0.));
        };
        for (int i = 0; i < 50000; ++i) {
            double const r = i * dr, t = y.back(), a = v, b = f(r, t, v);
            double const c = v + dr * b / 2, d = f(r + dr / 2, t + dr * a / 2, c);
            double const e = v + dr * d / 2, j = f(r + dr / 2, t + dr * c / 2, e);
            double const l = v + dr * j, m = f(r + dr, t + dr * e, l);
            y.push_back(t + (a + 2 * c + 2 * e + l) * (dr / 6));
            v += dr * (b + 2 * d + 2 * j + m) / 6;
            if (y.back() <= 0) {
                surface = r + dr * t / (t - y.back());
                return;
            }
        }
        throw std::runtime_error("Lane-Emden failed");
    }
    double operator()(double r) const {
        if (r >= surface)
            return 0.;
        int const i = int(r / dr);
        return y[i] + (r / dr - i) * (y[i + 1] - y[i]);
    }
};
double equilibriumH(State const &s, Mesh const &m, int i, V const &omega) {
    return 1 + (s.phi[m.center] - s.phi[i]) + .5 * norm2(cross(omega, m.geo[i].x));
}
double defect(State const &s, Mesh const &m, V const &omega = {}) {
    double result = 0;
    for (int i = 0; i < m.n; ++i) {
        auto const &u = s.u[i];
        double const h = u[rho] ? gammaGas * internalEnergy(u) / u[rho] : 0;
        result = std::max(result, std::abs(h - std::max(0., equilibriumH(s, m, i, omega))));
    }
    return result;
}
void initialize(Mesh &m, State &s, LaneEmden const &le, bool continuum, V const &omega = {}) {
    for (int i = 0; i < m.n; ++i)
        s.u[i] = gas(le(std::sqrt(norm2(m.geo[i].x))));
    m.field(s);
    if (continuum)
        return;
    for (int k = 0; k < 100; ++k) {
        for (int i = 0; i < m.n; ++i)
            s.u[i] = gas(equilibriumH(s, m, i, omega));
        m.field(s);
        if (defect(s, m, omega) < 3.e-15) {
            if (norm2(omega) > 0)
                for (int i = 0; i < m.n; ++i) {
                    auto &u = s.u[i];
                    if (!u[rho])
                        continue;
                    auto const &x = m.geo[i].x;
                    for (double t : x)
                        if (std::abs(t) >= length / 2)
                            throw std::runtime_error("rotating SCF reaches box boundary");
                    auto const velocity = cross(omega, x);
                    for (int d = 0; d < 3; ++d)
                        u[d] = u[rho] * velocity[d];
                    u[E] += .5 * norm2(u) / u[rho];
                }
            return;
        }
    }
    throw std::runtime_error("SCF failed to converge");
}
struct Totals {
    long double mass = 0, etot = 0, r2 = 0, ke = 0, external = 0;
    std::array<long double, 3> com{}, p{}, angular{};
    double edge = 0;
    int wet = 0;
    Totals(Mesh const &m, State const &s, State const &start) {
        for (int i = 0; i < m.n; i++) {
            auto const &u = s.u[i];
            if (!u[rho])
                continue;
            ++wet;
            auto const &q = m.geo[i];
            double const dm = q.w * u[rho], rr = norm2(q.x);
            if (!start.u[i][rho])
                external += dm;
            mass += dm;
            etot += q.w * (u[E] + 0.5 * u[rho] * s.phi[i]);
            r2 += dm * rr;
            if (u[rho] >= 1.e-6)
                edge = std::max(edge, std::sqrt(rr));
            ke += 0.5 * q.w * norm2(u) / u[rho];
            addMoment(angular, q.x, Impulse{q.w * u[0], q.w * u[1], q.w * u[2]});
            for (int j = 0; j < 3; ++j) {
                com[j] += dm * q.x[j];
                p[j] += q.w * u[j];
            }
        }
    }
};
struct Metrics {
    long double massBalance = 0, energyBalance = 0;
    long double balance = 0, escaped = 0, angular = 0, angularOut = 0;
    double drho = 0, dp = 0, v = 0, mach = 0, center = 0, dm = 0, de = 0, dphi = 0, external = 0,
           drms = 0, ke = 0, com = 0, mom = 0, vAll = 0, edgeShift = 0, changeL1 = 0;
    void update(
        Mesh const &m, State const &s, Totals const &now, State const &ref, Totals const &init) {
        long double l1 = 0;
        for (int i = 0; i < m.n; ++i) {
            auto const &u = s.u[i], &u0 = ref.u[i];
            l1 += m.geo[i].w * std::abs(u[rho] - u0[rho]);
            drho = std::max(drho, std::abs(u[rho] - u0[rho]));
            dp = std::max(dp, std::abs(pressure(u) - pressure(u0)));
            dphi = std::max(dphi, std::abs(s.phi[i] - ref.phi[i]));
            if (u[rho] > 0) {
                V const velocity{u[0] / u[rho], u[1] / u[rho], u[2] / u[rho]};
                double const speed = std::sqrt(norm2(velocity));
                vAll = std::max(vAll, speed);
                if (u[rho] >= 1.e-6) {
                    v = std::max(v, speed);
                    mach = std::max(mach, speed / std::sqrt(gammaGas * pressure(u) / u[rho]));
                }
            }
        }
        changeL1 = std::max(changeL1, double(l1 / init.mass));
        edgeShift = std::max(edgeShift, std::abs(now.edge - init.edge));
        center = std::max(center, std::abs(s.u[m.center][rho] - ref.u[m.center][rho]));
        massBalance = std::max(massBalance,
            std::abs((now.mass - init.mass + s.escapedMass - ref.escapedMass) / init.mass));
        energyBalance = std::max(energyBalance,
            std::abs((now.etot - init.etot + s.escapedEnergy - ref.escapedEnergy) / init.etot));
        dm = std::max(dm, double(std::abs(now.mass / init.mass - 1)));
        de = std::max(de, double(std::abs(now.etot / init.etot - 1)));
        external = std::max(external, double(now.external / init.mass));
        drms = std::max(
            drms, double(std::abs(std::sqrt((now.r2 / now.mass) / (init.r2 / init.mass)) - 1)));
        ke = std::max(ke, double(now.ke / std::abs(init.etot)));
        V dx{}, dP{};
        Impulse error{}, spinError{};
        for (int a = 0; a < 3; ++a) {
            dx[a] = double(now.com[a] / now.mass - init.com[a] / init.mass);
            dP[a] = double((now.p[a] - init.p[a]) / init.mass);
            error[a] = now.p[a] - init.p[a] + s.escaped[a] - ref.escaped[a];
            spinError[a] = now.angular[a] - init.angular[a] + s.escapedL[a] - ref.escapedL[a];
        }
        com = std::max(com, std::sqrt(norm2(dx)));
        mom = std::max(mom, std::sqrt(norm2(dP)));
        balance = std::max(balance, magnitude(error) / init.mass);
        escaped = std::max(escaped, magnitude(s.escaped) / init.mass);
        angular = std::max(angular, magnitude(spinError));
        angularOut = std::max(angularOut, magnitude(s.escapedL));
    }
    void print() const {
        for (auto z : {drho, dp, v, mach, center, dm, de, dphi, external, drms, ke, com, mom, vAll,
                 edgeShift, changeL1})
            std::cout << ',' << z;
    }
};
// Interpolate initial potential rather than density across the free surface.
// The comparison profile is diagnostic only. It never enters the update.
struct TranslationError {
    long double comoving = 0, referenceMass = 0, velocity2 = 0;
    TranslationError(Mesh const &m, State const &start, State const &s, double dx, double speed) {
        // Translation is in x. The four basis weights repeat in every element.
        std::array<int, 4> shift{};
        std::array<std::array<double, 4>, 4> coefficients{};
        for (int j = 0; j < 4; ++j) {
            double const f = .5 * (1 + Line::nodes[j]) - dx / m.h;
            shift[j] = int(std::floor(f));
            double const y = 2 * (f - shift[j]) - 1;
            for (int k = 0; k < 4; ++k) {
                double z = 1;
                for (int l = 0; l < 4; ++l)
                    if (k != l)
                        z *= (y - Line::nodes[l]) / (Line::nodes[k] - Line::nodes[l]);
                coefficients[j][k] = z;
            }
        }
        for (int i = 0; i < m.n; ++i) {
            int const j = i / stride[0] % 4, b = (i / N) / m.step[0] + shift[j];
            auto const &u = s.u[i];
            if (!(u[rho] || start.u[i][rho]) && (b < 0 || b >= m.M))
                continue;
            double target = 0;
            if (b >= 0 && b < m.M) {
                int const base = i - j * stride[0] + shift[j] * m.step[0] * N;
                double phi = 0;
                for (int k = 0; k < 4; ++k)
                    phi += coefficients[j][k] * start.phi[base + k * stride[0]];
                target = power32(std::max(0., 1 + start.phi[m.center] - phi));
            }
            double const w = m.geo[i].w;
            comoving += w * std::abs(u[rho] - target);
            referenceMass += w * target;
            if (u[rho]) {
                V dv{u[0] / u[rho] - speed, u[1] / u[rho], u[2] / u[rho]};
                velocity2 += w * u[rho] * norm2(dv);
            }
        }
    }
};

#ifdef ASTROTIGER_STELLAR_LIMITER_AUDIT
// Evaluate both corrections from identical floating-point data. Bypass only
// the face density bound. Element positivity and all other repairs stay on.
void auditLimiter(std::string const &path, Mesh &m, State &s, State const &start, State &a,
    State &b, State &anchor, Run const &setup, Totals const &init, V const &omega, bool recovered,
    int steps, auto const &stepSize) {
    std::ofstream faces;
    faces.exceptions(std::ios::failbit | std::ios::badbit);
    faces.open(path);
    faces << std::setprecision(17)
          << "kernel,reference,stage,element,edge,theta,ulp,same_endpoints,rejected_mass\n";
    std::cout
        << std::setprecision(17)
        << "kernel,reference,reference_drho,reference_dp,steps,stages,interior,active,limited,"
           "packed,peak_drho,peak_mass_balance,peak_energy_balance,free_peak_drho,"
           "free_peak_mass_balance,free_peak_energy_balance,changed_rho,drho_max,drho_l1,"
           "dp_l1,kinetic_loss,abs_kinetic_change,thermal_gain,relative_motion_loss,relative_"
           "motion\n";
    auto const pair = [&](auto &run, char const *kernel, bool useFit) {
        run.transport = setup.transport;
        run.conserveMomentum = setup.conserveMomentum;
        run.conserveAngular = setup.conserveAngular;
        run.neighborHeat = setup.neighborHeat;
        run.policy = setup.policy;
        auto const &profile = (useFit || !recovered) ? *setup.reference : start;
        char const *reference = useFit ? "auto" : "spinwb";
        long long recorded = 0;
        bool bypass = false;
        run.densityAudit = [&](Patch const &patch, int edge, int i, int step, int j, double dt,
                               double theta) {
            if (bypass)
                return 1.;
            ++recorded;
            auto const &scale = run.invWidth;
            double const f = patch.anti[edge][rho];
            double const withheld = std::abs(f) * dt * (1 - theta);
            double ulp = 0;
            bool same = true;
            for (int side : {0, 1}) {
                double const q = run.predicted[patch.base + i + side * step];
                double const h = scale[j + side];
                if (!(q > 0 && std::isfinite(q)))
                    throw std::runtime_error("Invalid DG predictor in limiter trace");
                double const spacing =
                    std::nextafter(q, std::numeric_limits<double>::infinity()) - q;
                ulp = std::max(ulp, withheld * h / spacing);
                double const flux = side ? f : -f;
                same &= q + (dt * theta * h) * flux == q + (dt * h) * flux;
            }
            // One face, one area. Each SSPRK(10,4) Euler increment enters
            // the final combination with weight 0.6, including stages 1-5.
            double const area = m.geo[patch.base + i].w * scale[j];
            faces << kernel << ',' << reference << ',' << run.stats.stages << ',' << patch.base / N
                  << ',' << edge << ',' << theta << ',' << ulp << ',' << same << ','
                  << .6 * area * withheld / init.mass << '\n';
            return theta;
        };
        auto const evolve = [&]() {
            run.setReference(profile, useFit ? setup.spin : omega);
            s = start;
            run.stats = {};
            Metrics peak;
            for (int step = 1; step <= steps; ++step) {
                run.advance(s, stepSize(step), a, b, anchor);
                peak.update(m, s, Totals(m, s, start), start, init);
            }
            auto const &z = run.stats;
            // Never interpret a rejected trial or a rescaled correction as
            // a measurement of the density limiter alone.
            if (z.retries || z.fallbacks || z.shortfalls || z.cuts || z.stages != 10 * steps ||
                z.limited != (bypass ? 0 : recorded))
                throw std::runtime_error("Ambiguous stellar limiter trace");
            return peak;
        };
        Metrics const peak = evolve();
        Stats const stats = run.stats;
        bypass = true;
        Gas const limited = s.u;
        Metrics const control = evolve();
        long double mass = 0, momentum = 0, scale = 0, lost = 0, absolute = 0, heat = 0, motion = 0;
        int changed = 0;
        long double relative = 0;
        double maxDensity = 0, refDensity = 0, refMomentum = 0;
        for (int i = 0; i < m.n; ++i) {
            auto const &u = limited[i], &v = s.u[i];
            auto const rotation = cross(omega, m.geo[i].x);
            long double const w = m.geo[i].w, dr = static_cast<long double>(v[rho]) - u[rho];
            changed += dr != 0;
            mass += w * std::abs(dr);
            maxDensity = std::max(maxDensity, std::abs(double(dr)));
            scale += w * std::sqrt(norm2(start.u[i]));
            auto const &ref = profile.u[i];
            refDensity = std::max(refDensity, std::abs(start.u[i][rho] - ref[rho]));
            // Difference K(v)-K(u) about the mean velocity. Avoid subtracting
            // two nearly equal integrated kinetic energies.
            long double dk = 0, dp2 = 0;
            for (int d = 0; d < 3; ++d) {
                refMomentum = std::max(refMomentum, std::abs(start.u[i][d] - ref[d]));
                long double const du = static_cast<long double>(v[d]) - u[d];
                long double const x = u[rho] ? static_cast<long double>(u[d]) / u[rho] : 0;
                long double const y = v[rho] ? static_cast<long double>(v[d]) / v[rho] : 0;
                dk += .5L * ((x + y) * du - x * y * dr);
                long double const aRel = x - rotation[d], bRel = y - rotation[d];
                motion += .5L * w * ((aRel + bRel) * (du - rotation[d] * dr) - aRel * bRel * dr);
                relative += .5L * w * u[rho] * aRel * aRel;
                dp2 += du * du;
            }
            momentum += w * std::sqrt(dp2);
            lost += w * dk;
            absolute += w * std::abs(dk);
            heat += w * (dk - (static_cast<long double>(v[E]) - u[E]));
        }
        std::cout << kernel << ',' << reference << ',' << refDensity << ',' << refMomentum << ','
                  << steps << ',' << stats.stages << ',' << stats.interior << ',' << stats.active
                  << ',' << stats.limited << ',' << stats.simdElements << ',' << peak.drho << ','
                  << peak.massBalance << ',' << peak.energyBalance << ',' << control.drho << ','
                  << control.massBalance << ',' << control.energyBalance << ',' << changed << ','
                  << maxDensity << ',' << mass / init.mass << ',' << momentum / scale << ','
                  << lost / init.ke << ',' << absolute / init.ke << ',' << heat / init.ke << ','
                  << motion / init.ke << ',' << relative / init.ke << std::endl;
        run.densityAudit = {};
        faces.flush();
    };
    auto const compare = [&](auto &run, char const *kernel) {
        pair(run, kernel, recovered);
        if (recovered)
            pair(run, kernel, false);
    };
    {
        Run run(m, setup.hllc, true, false);
        run.simdSurface = setup.simdSurface;
#ifdef ASTROTIGER_NODAL_SIMD_GRAVITY
        compare(run, "simd");
#else
        compare(run, "scalar");
#endif
    }
#ifdef ASTROTIGER_NODAL_SIMD_GRAVITY
    Evolution<Mesh> scalar(m, setup.hllc, true, false);
    compare(scalar, "scalar");
#endif
}
#endif

}    // namespace
int main(int argc, char **argv) try {
    if (argc < 7 || argc > 11)
        throw std::invalid_argument(
            "Expected LLF|HLLC elements discrete|continuum|kick|boost|spin|pulse|tilt|bar|tiny "
            "wb|spinwb|auto|unfiltered|raw|fv dyn_times CFL [neighbor|positive|quadratic|original] "
            "[angular|momentum|unprojected] [directed|local|pooled|original] [omega]");
    std::string const flux = argv[1], initial = argv[3], mode = argv[4];
    int const M = std::stoi(argv[2]);
    double const duration = std::stod(argv[5]), cfl = std::stod(argv[6]);
    bool const rotating = initial == "spin" || initial == "pulse" || initial == "tilt" ||
        initial == "bar" || initial == "tiny";
    double const frequency = argc == 11 ? std::stod(argv[10]) : .09;
    V const omega = !rotating ? V{} :
        initial == "tilt"     ? V{frequency / 3, 2 * frequency / 3, 2 * frequency / 3} :
                                V{0., 0., frequency};
    if ((flux != "HLLC" && flux != "LLF") || M % 2 || M < 4 || M > 32 ||
        !(duration > 0 && duration <= 200) || !(cfl > 0 && cfl <= 2) ||
        (initial != "discrete" && initial != "continuum" && initial != "kick" &&
            initial != "boost" && !rotating) ||
        (argc == 11 && !rotating) || !std::isfinite(frequency) ||
        (mode != "wb" && mode != "auto" && mode != "unfiltered" && mode != "raw" && mode != "fv" &&
            !(mode == "spinwb" && rotating)))
        throw std::invalid_argument("Invalid arguments");
    // Use raw thermal pressure consistently in both the lift and the Riemann solver.
    globalOptions.hydro.dualEnergy.pressureSwitch = 0;
    std::string const policy = argc >= 8 ? argv[7] : "positive";
    if (policy != "neighbor" && policy != "positive" && policy != "original" &&
        policy != "quadratic")
        throw std::invalid_argument("Invalid work policy");
    std::string const momentum = argc >= 9 ? argv[8] : "angular";
    if (momentum != "momentum" && momentum != "angular" && momentum != "unprojected")
        throw std::invalid_argument("Invalid momentum policy");
    std::string const transport = argc >= 10 ? argv[9] : "directed";
    if (transport != "original" && transport != "local" && transport != "pooled" &&
        transport != "directed")
        throw std::invalid_argument("Invalid transport");
    Mesh m(M);
    LaneEmden le;
    State s(m.n), a(m.n), b(m.n), anchor(m.n);
    initialize(m, s, le, initial == "continuum", omega);
    double const gap = defect(s, m, omega);
    double vmax = initial == "boost" ? 0.08 : initial == "kick" ? 0.06 : 0.;
    if (vmax)
        for (int i = 0; i < m.n; ++i) {
            auto &u = s.u[i];
            if (!u[rho])
                continue;
            if (initial == "kick")
                for (int d = 0; d < 3; ++d)
                    u[d] = vmax * m.geo[i].x[d] * u[rho] / le.surface;
            else
                u[0] = vmax * u[rho];
            u[E] += 0.5 * norm2(u) / u[rho];
        }
    // Only the supplied-profile control gets the unperturbed star.
    std::optional<State> model;
    if (mode == "spinwb")
        model.emplace(s);
    if (rotating)
        for (int i = 0; i < m.n; ++i) {
            auto &u = s.u[i];
            if (!u[rho])
                continue;
            if (initial == "pulse" || initial == "tiny") {
                double const amplitude = initial == "tiny" ? 1.e-9 : .02;
                double const thermal = internalEnergy(u);
                for (int d = 0; d < 3; ++d)
                    u[d] += amplitude * m.geo[i].x[d] * u[rho] / le.surface;
                u[E] = thermal + .5 * norm2(u) / u[rho];
            }
            if (initial == "bar") {
                V const &x = m.geo[i].x;
                double const factor =
                    1 + .04 * (x[0] * x[0] - x[1] * x[1]) / (le.surface * le.surface);
                double const heat = internalEnergy(u);
                u *= factor;
                u[E] = heat * std::pow(factor, gammaGas) + .5 * norm2(u) / u[rho];
            }
            vmax = std::max(vmax, std::sqrt(norm2(u)) / u[rho]);
        }
    if (initial == "bar")
        m.field(s);
    // The former unfiltered diagnostic is now an alias. Neither path masks deviations.
    bool const automatic = mode == "auto" || mode == "unfiltered";
    Recovery fit;
    double fitDensity = 0, fitMomentum = 0;
    if (automatic) {
        fit = recover(m, StarIntegrals(m, s.u), model.emplace(m.n));
        for (int i = 0; i < m.n; ++i) {
            auto const &u = s.u[i], &e = model->u[i];
            fitDensity = std::max(fitDensity, std::abs(u[rho] - e[rho]));
            for (int d = 0; d < 3; ++d)
                fitMomentum = std::max(fitMomentum, std::abs(u[d] - e[d]));
        }
    }
    // Store the actual initial state for diagnostics only.
    State const start = s;
    Totals const init(m, s, start);
    double const tdyn = std::sqrt(std::pow(le.surface, 3) / (G * double(init.mass)));
    int const count = int(std::ceil(tdyn * 3 * (std::sqrt(gm) + vmax) / (m.h * cfl)));
    double const dt = tdyn / count;
    int const steps = int(std::ceil(duration * count));
    Run run(m, flux == "HLLC", mode != "raw", mode == "fv");
#ifdef ASTROTIGER_NODAL_SIMD_GRAVITY
    if (auto const * const choice = std::getenv("ASTROTIGER_SURFACE")) {
        std::string const surface = choice;
        if (surface != "scalar" && surface != "simd")
            throw std::invalid_argument("ASTROTIGER_SURFACE must be scalar or simd");
        run.simdSurface = surface == "simd";
    }
#endif
    run.transport = transport == "directed" ? Transport::directed :
        transport == "local"                ? Transport::local :
        transport == "pooled"               ? Transport::pooled :
                                              Transport::original;
    run.conserveMomentum = momentum != "unprojected";
    run.conserveAngular = momentum == "angular";
    if (model)
        run.setReference(*model, automatic ? fit.spin : omega);
    run.neighborHeat = policy == "neighbor";
    run.policy = run.neighborHeat || policy == "positive" ? EnergyPolicy::positive :
        policy == "quadratic"                             ? EnergyPolicy::quadratic :
                                                            EnergyPolicy::original;
#ifdef ASTROTIGER_STELLAR_LIMITER_AUDIT
    if (auto const *path = std::getenv("ASTROTIGER_LIMITER_TRACE")) {
        if (!model || !rotating || (automatic && initial != "spin") || !(init.ke > 0))
            throw std::invalid_argument("Limiter audit needs spin auto or a rotating spinwb case");
        auditLimiter(path, m, s, start, a, b, anchor, run, init, omega, automatic, steps,
            [&](int step) { return std::min(dt, tdyn * (duration - double(step - 1) / count)); });
        return 0;
    }
#endif
    std::cout << std::scientific << std::setprecision(12)
              << "flux,M,initial,mode,duration,cfl,step,t_dyn,tdyn,dt,initial_mass,initial_edge,"
                 "initial_wet,initial_gap,edge,wet";
    for (auto prefix : {"peak_", "now_"})
        for (auto name : {"drho", "dp", "v", "mach", "center", "dm", "de", "dphi", "ext_mass",
                 "drms", "ke", "com", "mom", "v_all", "edge_shift", "drho_l1"})
            std::cout << ',' << prefix << name;
    std::cout << ",stages,retries,interior,surface,active,limited,rescales,com_x,dx_exact,signed_"
                 "drms,policy";
    for (auto prefix : {"work_", "mix_", "transport_"})
        for (auto name : {"blocks", "deficits", "nonpositive", "moved", "imbalance", "min_thermal",
                 "min_fraction", "max_deficit_density"})
            std::cout << ',' << prefix << name;
    std::cout
        << ",shortfalls,momentum,peak_balance,peak_escaped,now_balance,now_escaped,"
           "peak_stage_defect,peak_usage,project_min_thermal,project_min_fraction,dpx,dpy,"
           "dpz,out_x,out_y,out_z,scheme,fv_gap,dg_gap,remaining,delivered,usage,moved_mass,"
           "transfer_min_heat,lag,lag_relative,comoving_l1,reference_dm,velocity_rms,"
           "transport_rejects,work_rejects,mix_rejects,work_exchanges,work_shared,work_unmatched,"
           "mix_exchanges,mix_shared,mix_unmatched,transport_exchanges,transport_shared,transport_"
           "unmatched,"
           "omega_x,omega_y,omega_z,L0_x,L0_y,L0_z,dL_x,dL_y,dL_z,outL_x,outL_y,outL_z,"
           "peak_dL,now_dL,peak_outL,peak_stage_torque,spin_rms,initial_kinetic,initial_binding,"
           "fit_steps,fit_A,fit_C,fit_x,fit_y,fit_z,fit_residual,fit_dm,fit_dL,fit_drho,fit_dmomt,"
           "bar_c,bar_s,fallbacks,out_mass,out_energy,peak_mass_balance,now_mass_balance,"
           "peak_energy_balance,now_energy_balance";
#ifdef ASTROTIGER_NODAL_SIMD_GRAVITY
    std::cout << ",simd_width,simd_elements";
#endif
#ifdef ASTROTIGER_NODAL_TIMING
#ifdef ASTROTIGER_NODAL_MULTIGRID
    if (!m.gravity.reciprocal())
        std::cout << ",peak_binding_correction,outside_expansion";
#endif
    std::cout << ",field_solves,hydro_s,gravity_s,advance_s";
    using Clock = std::chrono::steady_clock;
    Clock::duration advanceTime{};
#ifdef ASTROTIGER_SURFACE_TIMING
    std::cout << ",surface_width,surface_packs,surface_s";
    stellar_profile::surfaceTime = {};
    stellar_profile::surfacePacks = 0;
#endif
#ifdef ASTROTIGER_SMOOTHER_TIMING
    std::cout << ",smoother_width,smoother_calls,smoother_s";
    stellar_profile::smootherTime = {};
    stellar_profile::smootherCalls = 0;
#endif
#endif
#ifdef ASTROTIGER_NODAL_PROFILE
    auto const finest = std::bit_ceil(2u * unsigned(M));
    stellar_profile::start(std::cout, finest);
#endif
    std::cout << '\n';
    Metrics peak;
    for (int step = 1; step <= steps; ++step) {
        try {
            double const stepSize = std::min(dt, tdyn * (duration - double(step - 1) / count));
#ifdef ASTROTIGER_NODAL_TIMING
            auto const startStep = Clock::now();
#endif
            STELLAR_REGION(hydro_other);
            run.advance(s, stepSize, a, b, anchor);
            STELLAR_REGION(idle);
#ifdef ASTROTIGER_NODAL_TIMING
            advanceTime += Clock::now() - startStep;
#endif
        } catch (std::domain_error const &) {
            std::cerr << "step " << step << " t_dyn=" << double(step - 1) / count << " ";
            throw;
        }
        Totals const t(m, s, start);
        peak.update(m, s, t, start, init);
        if (step > 1 && step % std::max(1, count / 10) && step % count && step != steps)
            continue;
        Metrics now;
        now.update(m, s, t, start, init);
        std::cout << flux << ',' << M << ',' << initial << ',' << mode << ',' << duration << ','
                  << cfl << ',' << step << ',' << std::min(duration, double(step) / count) << ','
                  << tdyn << ',' << dt << ',' << init.mass << ',' << init.edge << ',' << init.wet
                  << ',' << gap << ',' << t.edge << ',' << t.wet;
        peak.print();
        now.print();
        auto const &z = run.stats;
        std::cout << ',' << z.stages << ',' << z.retries << ',' << z.interior << ',' << z.surface
                  << ',' << z.active << ',' << z.limited << ',' << z.cuts << ','
                  << t.com[0] / t.mass - init.com[0] / init.mass << ','
                  << (initial == "boost" ? vmax * tdyn * std::min(duration, double(step) / count) :
                                           0.)
                  << ',' << std::sqrt((t.r2 / t.mass) / (init.r2 / init.mass)) - 1 << ',' << policy;
        for (auto const *q : {&z.work, &z.mixing, &z.transport}) {
            std::cout << ',' << q->blocks << ',' << q->deficits << ',' << q->nonpositive << ','
                      << q->moved / std::abs(init.etot) << ',' << q->imbalance / std::abs(init.etot)
                      << ',';
            if (std::isfinite(q->minThermal))
                std::cout << q->minThermal << ',' << q->minFraction;
            else
                std::cout << ',';
            std::cout << ',' << q->maxDeficitDensity;
        }
        std::cout << ',' << z.shortfalls << ',' << momentum << ',' << peak.balance << ','
                  << peak.escaped << ',' << now.balance << ',' << now.escaped;
        auto const &q = z.momentum;
        if (run.conserveMomentum)
            std::cout << ',' << q.peakDefect / init.mass << ',' << q.peakUsage << ','
                      << q.minThermal << ',' << q.minFraction;
        else
            std::cout << ",,,,";
        for (int d = 0; d < 3; ++d)
            std::cout << ',' << (t.p[d] - init.p[d]) / init.mass;
        for (auto x : s.escaped)
            std::cout << ',' << x / init.mass;
        auto const &f = z.flux;
        std::cout << ',' << transport << ',' << f.before[0] / init.mass << ','
                  << f.dg[0] / init.mass << ',' << f.remaining[0] / init.mass << ','
                  << f.sent[0] / init.mass << ',' << f.peakShare << ',' << f.exchanged / init.mass
                  << ',';
        if (std::isfinite(f.minHeat))
            std::cout << f.minHeat;
        if (initial == "boost") {
            double const target = vmax * tdyn * std::min(duration, double(step) / count);
            long double const lag = target - (t.com[0] / t.mass - init.com[0] / init.mass);
            TranslationError const error(m, start, s, target, vmax);
            std::cout << ',' << lag << ',' << lag / target << ',' << error.comoving / init.mass
                      << ',' << error.referenceMass / init.mass - 1 << ','
                      << std::sqrt(error.velocity2 / t.mass);
        } else
            std::cout << ",,,,,";
        std::cout << ',' << z.transport.rejected << ',' << z.work.rejected << ','
                  << z.mixing.rejected;
        for (auto const *p : {&z.work, &z.mixing, &z.transport})
            std::cout << ',' << p->exchanges << ',' << p->shared / std::abs(init.etot) << ','
                      << p->unmatched / std::abs(init.etot);
        for (double x : omega)
            std::cout << ',' << x;
        for (auto x : init.angular)
            std::cout << ',' << x;
        for (int d = 0; d < 3; ++d)
            std::cout << ',' << t.angular[d] - init.angular[d];
        for (auto x : s.escapedL)
            std::cout << ',' << x;
        long double error = 0, binding = 0, cosine = 0, sine = 0;
        for (int i = 0; i < m.n; ++i) {
            auto const &u = s.u[i];
            auto const &p = m.geo[i];
            binding += .5L * p.w * start.u[i][rho] * start.phi[i];
            if (!u[rho])
                continue;
            cosine += p.w * u[rho] * (p.x[0] * p.x[0] - p.x[1] * p.x[1]);
            sine += 2 * p.w * u[rho] * p.x[0] * p.x[1];
            auto dv = cross(omega, p.x);
            for (int d = 0; d < 3; ++d)
                dv[d] -= u[d] / u[rho];
            error += p.w * u[rho] * norm2(dv);
        }
        std::cout << ',' << peak.angular << ',' << now.angular << ',' << peak.angularOut << ','
                  << q.peakTorque << ',' << std::sqrt(error / t.mass) << ',' << init.ke << ','
                  << binding;
        if (model && automatic)
            std::cout << ',' << fit.iterations << ',' << fit.coefficient << ',' << fit.bernoulli
                      << ',' << fit.spin[0] << ',' << fit.spin[1] << ',' << fit.spin[2] << ','
                      << fit.residual << ',' << fit.dm << ',' << fit.dL << ',' << fitDensity << ','
                      << fitMomentum;
        else
            std::cout << ",,,,,,,,,,,";
        std::cout << ',' << cosine / init.r2 << ',' << sine / init.r2 << ',' << z.fallbacks << ','
                  << s.escapedMass / init.mass << ',' << s.escapedEnergy / std::abs(init.etot)
                  << ',' << peak.massBalance << ',' << now.massBalance << ',' << peak.energyBalance
                  << ',' << now.energyBalance;
#ifdef ASTROTIGER_NODAL_SIMD_GRAVITY
        std::cout << ',' << Run::width << ',' << z.simdElements;
#endif
#ifdef ASTROTIGER_NODAL_TIMING
#ifdef ASTROTIGER_NODAL_MULTIGRID
        if (!m.gravity.reciprocal())
            std::cout << ',' << z.peakBindingCorrection / std::abs(init.etot) << ','
                      << m.outsideExpansion;
#endif
        using Seconds = std::chrono::duration<double>;
        std::cout << ',' << run.fieldSolves << ',' << Seconds(advanceTime - run.fieldTime).count()
                  << ',' << Seconds(run.fieldTime).count() << ',' << Seconds(advanceTime).count();
#ifdef ASTROTIGER_SURFACE_TIMING
        std::cout << ',' << (run.simdSurface ? Run::width : 1) << ',' << stellar_profile::surfacePacks
                  << ',' << Seconds(stellar_profile::surfaceTime).count();
#endif
#ifdef ASTROTIGER_SMOOTHER_TIMING
        std::cout << ',' << m.gravity.smootherWidth() << ',' << stellar_profile::smootherCalls
                  << ',' << Seconds(stellar_profile::smootherTime).count();
#endif
#endif
#ifdef ASTROTIGER_NODAL_PROFILE
        stellar_profile::print(std::cout, finest);
#endif
        std::cout << '\n';
    }
#ifdef ASTROTIGER_NODAL_PROFILE
    stellar_profile::stop();
#endif
    return 0;
} catch (std::exception const &e) {
    std::cerr << e.what() << '\n';
    return 1;
}
