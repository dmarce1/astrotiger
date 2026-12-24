// Full Cartesian Euler-Poisson experiment with a free boundary and no atmosphere.
// Build against AstroTiger's nodal headers and FFTW double precision.
#include <algorithm>
#include <array>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <limits>
#include <numbers>
#include <optional>
#include <stdexcept>
#include <string>
#include <vector>

#include <fftw3.h>

#include "nodal_hydro.hpp"

namespace {
using U = EulerState<double, 3>;
using V = std::array<double, 3>;
using I = std::array<int, 3>;
using Line = nodal::detail::Line<4>;
using HLLC = nodal::detail::FluxCorrection<3, 4, nodal::DensityBounds::sensor, RiemannSolver::hllc>;
using LLF = nodal::detail::FluxCorrection<3, 4>;
using Values = std::vector<double>;
using Gas = std::vector<U>;
constexpr int rho = 3, E = 4, tau = 5, N = 64;
constexpr double gammaGas = U::kGamma, gm = U::kGammaMinusOne;
constexpr double G = 1 / (4 * std::numbers::pi), length = 10;
constexpr I stride{16, 4, 1};
double norm2(auto const &a) {
    return a[0] * a[0] + a[1] * a[1] + a[2] * a[2];
}
double power32(double y) {
    return y * std::sqrt(y);
}
// A subnormal density can have a finite velocity but no representable
// reciprocal. Preserve the normal arithmetic for all other states.
double internalEnergy(U const &u) {
    if (u[rho] >= std::numeric_limits<double>::min())
        return u.energyResidual(1 / u[rho]);
    U const q = 0x1p64 * u;
    return 0x1p-64 * q.energyResidual(1 / q[rho]);
}
double pressure(U const &u) {
    return u[rho] > 0 ? gm * internalEnergy(u) : 0;
}
double waves(U const &u, int a) {
    return u[rho] > 0 ? std::abs(u[a] / u[rho]) + std::sqrt(gammaGas * pressure(u) / u[rho]) : 0;
}
U gas(double h) {
    U u{};
    if (h > 0) {
        u[rho] = power32(h);
        u[E] = u[rho] * h / gammaGas;
        u[tau] = U::entropyTracer(u[E]);
    }
    return u;
}
using Impulse = std::array<long double, 3>;
long double magnitude(Impulse const &x) {
    return std::sqrt(x[0] * x[0] + x[1] * x[1] + x[2] * x[2]);
}
template <class A, class B>
auto cross(A const &x, B const &y) {
    return std::array{
        x[1] * y[2] - x[2] * y[1], x[2] * y[0] - x[0] * y[2], x[0] * y[1] - x[1] * y[0]};
}
void addMoment(Impulse &sum, V const &x, Impulse const &p) {
    auto const moment = cross(x, p);
    for (int a = 0; a < 3; ++a)
        sum[a] += moment[a];
}

// Heat-weighted spatial moments. Accumulate all ten scalars in the
// existing momentum reduction. The tensor is symmetric.
struct RotationFit {
    using Tensor = std::array<Impulse, 3>;
    Impulse first{};
    Tensor second{};
    void add(V const &x, long double weight) {
        for (int i = 0; i < 3; ++i) {
            long double const z = weight * x[i];
            first[i] += z;
            for (int j = 0; j <= i; ++j)
                second[i][j] += z * x[j];
        }
    }
    // Symmetric pivoting leaves unconstrained rotations at zero.
    // Check the original equations, including any dependent rows.
    static Impulse solve(Tensor const &inertia, Impulse rhs, long double scale, long double raw) {
        auto j = inertia;
        auto const target = rhs;
        I order{0, 1, 2};
        long double const largest = std::max({j[0][0], j[1][1], j[2][2]});
        constexpr long double tol = 2048 * std::numeric_limits<long double>::epsilon();
        int rank = 0;
        for (int k = 0; k < 3; ++k) {
            for (int i = k + 1; i < 3; ++i)
                if (j[order[i]][order[i]] > j[order[k]][order[k]])
                    std::swap(order[k], order[i]);
            int const a = order[k];
            // A single off-center support can leave tiny positive diagonal entries
            // when the centroid term cancels the entire raw moment.
            if (j[a][a] <= tol * std::max(raw, largest))
                break;
            ++rank;
            for (int i = k + 1; i < 3; ++i) {
                int const b = order[i];
                long double const f = j[b][a] / j[a][a];
                rhs[b] -= f * rhs[a];
                for (int l = k + 1; l < 3; ++l)
                    j[b][order[l]] -= f * j[a][order[l]];
            }
        }
        Impulse z{}, residual = target;
        for (int k = rank - 1; k >= 0; --k) {
            int const a = order[k];
            for (int l = k + 1; l < rank; ++l)
                rhs[a] -= j[a][order[l]] * z[order[l]];
            z[a] = rhs[a] / j[a][a];
        }
        for (int i = 0; i < 3; ++i)
            for (int k = 0; k < 3; ++k)
                residual[i] -= inertia[i][k] * z[k];
        if (!(magnitude(residual) <= tol * (scale + largest * magnitude(z))))
            throw std::domain_error("infeasible angular impulse");
        return z;
    }
    Impulse fit(long double capacity, Impulse const &force, Impulse torque, V &center) const {
        Impulse c{};
        Tensor j{};
        for (int i = 0; i < 3; ++i) {
            c[i] = first[i] / capacity;
            center[i] = double(c[i]);
        }
        for (int i = 0; i < 3; ++i) {
            long double const diag = second[i][i] - first[i] * c[i];
            for (int k = 0; k < 3; ++k)
                if (i != k)
                    j[k][k] += std::max(0.L, diag);
            for (int k = 0; k < i; ++k)
                j[i][k] = j[k][i] = first[i] * c[k] - second[i][k];
        }
        auto const shift = cross(c, force);
        long double const scale = magnitude(shift) + magnitude(torque);
        for (int i = 0; i < 3; ++i)
            torque[i] = shift[i] - torque[i];
        return solve(j, torque, scale, second[0][0] + second[1][1] + second[2][2]);
    }
};
struct State {
    // The rotating frame must follow the RK stage, including a retried half step.
    double time = 0.;
    // Integrated physical impulse leaving the box. Mix with the gas in RK.
    Impulse escaped{}, escapedL{};
    long double escapedMass = 0, escapedEnergy = 0;
    void escape(U const &flux, double potential, double areaTime) {
        escapedMass += areaTime * flux[rho];
        escapedEnergy += areaTime * (flux[E] + potential * flux[rho]);
    }
    Gas u;
    Values phi;
    std::vector<V> g;
    explicit State(int n)
      : u(n)
      , phi(n)
      , g(n) {}
};
struct Shape {
    int base;
    double w;
    V x;
};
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
struct Mesh {
    int M, cells, n, P, nfft, nfreq;
    double h, dx;
    I step;
    std::vector<Shape> geo;
    std::array<std::array<double, 8>, N> weights{};
    std::array<int, 8> shift{};
    Values data, kernel;
    fftw_complex *freq;
    fftw_plan forward, inverse;
    int center;
    explicit Mesh(int side)
      : M(side)
      , cells(M * M * M)
      , n(cells * N)
      , P(padded(3 * M + 1))
      , nfft(P * P * P)
      , nfreq(P * P * (P / 2 + 1))
      , h(length / M)
      , dx(h / 3)
      , step{M * M, M, 1}
      , geo(n)
      , data(nfft)
      , kernel(nfreq)
      , freq(fftw_alloc_complex(nfreq)) {
        if (!freq)
            throw std::bad_alloc();
        forward = fftw_plan_dft_r2c_3d(P, P, P, data.data(), freq, FFTW_ESTIMATE);
        inverse = fftw_plan_dft_c2r_3d(P, P, P, freq, data.data(), FFTW_ESTIMATE);
        if (!forward || !inverse)
            throw std::runtime_error("Cannot create FFTW plan");
        center = (M / 2) * (step[0] + step[1] + 1) * N;
        for (int d = 0; d < 8; ++d)
            shift[d] = (d / 4) * P * P + (d / 2 % 2) * P + d % 2;
        for (int i = 0; i < n; ++i) {
            auto &q = geo[i];
            q.base = 0;
            q.w = 1;
            V t{};
            for (int a = 0; a < 3; ++a) {
                int const j = (i / N) / step[a] % M, k = (i % N) / stride[a] % 4;
                double const u = 1.5 * (1 + Line::nodes[k]);
                q.x[a] = h * (j - M / 2 + u / 3);
                q.w *= 0.5 * h * Line::weights[k];
                int const b = std::min(int(u), 2);
                q.base = P * q.base + 3 * j + b;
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
                data[q.base + shift[d]] += m * weights[i % N][d];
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
                int const id = geo[i].base + shift[d];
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
    int neighbor(int b, int a, int sign) const {
        int const j = b / step[a] % M + sign;
        return j < 0 || j >= M ? -1 : b + sign * step[a];
    }
};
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
// Lift an isentrope to a common potential. No division by a dry state.
U lift(U const &u, double rise) {
    if (rise <= 0 || !u[rho])
        return u;
    double const z = 1 - rise * gm * u[rho] / (gammaGas * pressure(u));
    if (z <= 0)
        return {};
    U v = u;
    v[E] -= (1 - z) * internalEnergy(u);
    v *= power32(z);
    return v;
}
// Exact single rarefaction at x/t = 0 when one side of HLLC is vacuum.
U fan(U const &u, int a, int sign) {
    double const un = sign * u[a] / u[rho], c = std::sqrt(gammaGas * pressure(u) / u[rho]);
    if (un >= c)
        return u.flux(a);
    if (gm * un + 2 * c <= 0)
        return {};
    double const sonic = (gm * un + 2 * c) / (gammaGas + 1), q = sonic / c;
    U v = u;
    v[a] = sign * sonic * u[rho];
    // Form velocity before squaring. A vacuum fan can carry resolved
    // kinetic energy even when the squared momentum underflows.
    v[E] = internalEnergy(u) * q * q;
    for (int d = 0; d < 3; ++d)
        v[E] += 0.5 * (v[d] / v[rho]) * v[d];
    // Scale after the flux if the fan would lose a representable reciprocal.
    double const factor = q * q * q;
    if (v[rho] * factor < std::numeric_limits<double>::min())
        return factor * v.flux(a);
    v *= factor;
    return v.flux(a);
}
U solveFace(U const &l, U const &r, int a, bool hllc) {
    if (!l[rho] && !r[rho])
        return {};
    if (l[rho] && r[rho])
        return hllc ? HLLC::lowFlux(l, r, a) : LLF::lowFlux(l, r, a);
    U const &u = l[rho] ? l : r;
    int const sign = l[rho] ? 1 : -1;
    return hllc ? fan(u, a, sign) : 0.5 * (u.flux(a) + (sign * waves(u, a)) * u);
}
U riemann(U const &l, U const &r, int a, bool hllc) {
    // Lifting can make a positive trace too small for 1/rho. Both
    // ideal-gas fluxes are homogeneous. Normalize by an exact power of
    // two and undo it on the flux, retaining the dilute state.
    auto const tiny = [](double r) { return r > 0 && r < std::numeric_limits<double>::min(); };
    if (tiny(l[rho]) || tiny(r[rho]))
        return 0x1p-64 * solveFace(0x1p64 * l, 0x1p64 * r, a, hllc);
    return solveFace(l, r, a, hllc);
}
U scatter(U f, double phi) {
    f[E] -= phi * f[rho];
    return f;
}
void check(U const &u, char const *where) {
    if (u[rho] == 0) {
        if (u == U{})
            return;
    } else if (u[rho] > 0 && u[tau] > 0 && std::isfinite(u[E]) && std::isfinite(u[rho]) &&
        std::isfinite(u[tau]) && internalEnergy(u) > 0)
        return;
    throw std::domain_error(where);
}
// The potential is fixed for this stage. Only gas energy may change.
// The optional face exchange runs only on a locally infeasible budget.
enum class HeatPhase { predictor, work, mixing };
struct InsufficientHeat : std::domain_error {
    HeatPhase phase;
    explicit InsufficientHeat(HeatPhase p)
      : std::domain_error("insufficient thermal energy")
      , phase(p) {}
};
enum class EnergyPolicy { original, quadratic, positive };
struct EnergyAudit {
    long long blocks = 0, deficits = 0, nonpositive = 0;
    long double moved = 0, imbalance = 0;
    long long exchanges = 0, rejected = 0;
    long double shared = 0, unmatched = 0;
    double minThermal = std::numeric_limits<double>::infinity();
    double minFraction = 1, maxDeficitDensity = 0;
};
// A stage that changes only energy can share heat with the six face
// neighbors. Delay this until all candidate states and reserves exist,
// including when the RK output aliases the second input.
struct HeatExchange {
    struct Request {
        int base;
        long double balance;
    };
    Values *reserve;
    std::vector<Request> pending;
    explicit HeatExchange(Values *scratch)
      : reserve(scratch) {}

    void settle(Mesh const &m, Gas &gas, EnergyAudit &audit, HeatPhase phase) const {
        for (auto const &request : pending) {
            long double const debt = request.balance;
            auto visit = [&](auto f) {
                for (int a = 0; a < 3; ++a)
                    for (int sign : {-1, 1}) {
                        int const b = m.neighbor(request.base / N, a, sign);
                        if (b < 0)
                            continue;
                        for (int i = b * N; i < (b + 1) * N; ++i)
                            if (gas[i][rho])
                                f(gas[i], (*reserve)[i], m.geo[i].w);
                    }
            };
            // Consume only slack left after local repairs and earlier requests.
            // For surplus from a dry element, cap heating to 10% of current heat.
            auto slack = [&](U const &u, double lower) -> long double {
                return debt > 0 ? static_cast<long double>(u[E]) - lower :
                                  0.1L * internalEnergy(u);
            };
            long double room = 0;
            visit([&](U const &u, double lower, long double w) { room += w * slack(u, lower); });
            if (!(room >= std::abs(debt)) || !std::isfinite(room))
                throw InsufficientHeat{phase};
            long double const fraction = debt / room;
            long double residual = debt;
            auto record = [&](U const &u) {
                check(u, "neighbor heat exchange");
                double const heat = internalEnergy(u);
                audit.minThermal = std::min(audit.minThermal, heat);
                audit.minFraction = std::min(audit.minFraction, heat / u[E]);
            };
            visit([&](U &u, double lower, long double w) {
                double const old = u[E];
                u[E] = std::max(lower, double(old - fraction * slack(u, lower)));
                residual += w * (static_cast<long double>(u[E]) - old);
                record(u);
            });
            // Roundoff in a dense donor may exceed the entire request.
            // Try to settle the remainder on a single, better resolved node.
            U *best = nullptr;
            long double error = std::abs(residual), change = 0;
            double value = 0;
            if (residual != 0)
                visit([&](U &u, double lower, long double w) {
                    double const trial = double(u[E] - residual / w);
                    if (trial < lower || trial > u[E] + 0.1 * internalEnergy(u))
                        return;
                    long double const delta = w * (static_cast<long double>(trial) - u[E]);
                    if (std::abs(residual + delta) < error) {
                        best = &u;
                        value = trial;
                        change = delta;
                        error = std::abs(residual + delta);
                    }
                });
            if (best) {
                (*best)[E] = value;
                residual += change;
                record(*best);
            }
            ++audit.exchanges;
            audit.shared += std::abs(debt);
            audit.unmatched += std::abs(residual);
            audit.imbalance += std::abs(residual);
        }
    }
};
struct InvalidPredictor : std::domain_error {
    InvalidPredictor()
      : std::domain_error("inadmissible predictor mass or tracer") {}
};
struct WorkBudget {
    std::array<double, N> floor;
    bool needed = false;
    // For the predictor the work from potential-energy transport is already
    // included in u. Use the advected tracer only to size a missing reserve.
    void propose(U &u, int j, double c, EnergyAudit &audit, bool predictor = false) {
        if (!std::isfinite(c))
            throw std::domain_error("invalid work correction");
        if (!u[rho]) {
            if (u != U{})
                throw std::domain_error("nonempty vacuum");
            floor[j] = 0;
            u[E] = c;
            needed |= c != 0;
            return;
        }
        if (predictor && (u[rho] <= 0 || u[tau] <= 0))
            throw InvalidPredictor{};
        if (!(u[rho] > 0 && u[tau] > 0 && std::isfinite(u[E]) && std::isfinite(u[rho]) &&
                std::isfinite(u[tau])))
            throw std::domain_error("invalid work input");
        double const before = internalEnergy(u);
        if (!std::isfinite(before))
            throw std::domain_error("invalid energy before correction");
        // Recover kinetic energy independently when the transported heat is
        // negative. Subtracting a large deficit can cancel the entire kinetic term.
        double kinetic = u[E] - before;
        if (!(before > 0)) {
            U q = u;
            q[E] = 0;
            kinetic = -internalEnergy(q);
        }
        // Match the 10% heat reserve of the DG limiter. Guard cancellation
        // without changing a valid, exceptionally cold state when c is zero.
        double const heat = before > 0 ? before : std::pow(u[tau], gammaGas);
        floor[j] =
            kinetic + std::max(0.1 * heat, 16 * std::numeric_limits<double>::epsilon() * kinetic);
        // A convex RK mix can lose its last thermal bit. Pay the smallest
        // representable reserve from the same conservative budget.
        if (floor[j] == kinetic)
            floor[j] = std::nextafter(kinetic, std::numeric_limits<double>::infinity());
        if (before > 0)
            floor[j] = std::min(floor[j], u[E]);
        if (!predictor)
            u[E] += c;
        if (!std::isfinite(u[E]) || !std::isfinite(floor[j]))
            throw std::domain_error("invalid energy target");
        if (u[E] < floor[j] || !(before > 0)) {
            needed = true;
            ++audit.deficits;
            audit.maxDeficitDensity = std::max(audit.maxDeficitDensity, u[rho]);
            audit.nonpositive += internalEnergy(u) <= 0;
        }
    }
    void finish(Mesh const &m, Gas &gas, int base, EnergyAudit &audit,
        HeatPhase phase = HeatPhase::predictor, HeatExchange *exchange = nullptr) const {
        bool const share = exchange && exchange->reserve;
        if (share)
            std::copy(floor.begin(), floor.end(), exchange->reserve->begin() + base);
        if (needed) {
            ++audit.blocks;
            long double need = 0, room = 0, mass = 0;
            for (int j = 0; j < N; ++j) {
                auto const &u = gas[base + j];
                long double const w = m.geo[base + j].w;
                long double const available = w * (static_cast<long double>(u[E]) - floor[j]);
                if (!u[rho] || available < 0)
                    need -= available;
                else
                    room += available;
                mass += w * u[rho];
            }
            bool const borrow = need > room || (need < 0 && !mass);
            if (borrow && !share)
                throw InsufficientHeat{phase};
            long double balance = 0, received = 0;
            for (int j = 0; j < N; ++j) {
                auto &u = gas[base + j];
                double const start = u[E];
                if (borrow)
                    u[E] = floor[j];
                else if (!u[rho])
                    u[E] = 0;
                else {
                    long double const margin =
                        std::max(0.L, static_cast<long double>(start) - floor[j]);
                    long double const cost = need < 0 ? need * u[rho] / mass :
                        room                          ? need * margin / room :
                                                        0;
                    u[E] = std::max(floor[j], double(std::max(floor[j], start) - cost));
                }
                long double const change =
                    (static_cast<long double>(u[E]) - start) * m.geo[base + j].w;
                balance += change;
                received += std::max(change, 0.L);
            }
            // If proportional debits round away, apply the remaining debit
            // where the rounded result leaves the smallest mismatch. Bound
            // any relative increase to avoid heating a trace of gas.
            if (balance != 0 && !borrow) {
                int best = -1;
                long double error = std::abs(balance), change = 0;
                double value = 0;
                for (int j = 0; j < N; ++j) {
                    auto const &u = gas[base + j];
                    if (!u[rho])
                        continue;
                    long double const w = m.geo[base + j].w;
                    double const trial = double(u[E] - balance / w);
                    if (trial < floor[j] || trial > 1.1 * u[E])
                        continue;
                    long double const delta = (static_cast<long double>(trial) - u[E]) * w;
                    if (std::abs(balance + delta) < error) {
                        error = std::abs(balance + delta);
                        best = j;
                        value = trial;
                        change = delta;
                    }
                }
                if (best >= 0) {
                    gas[base + best][E] = value;
                    balance += change;
                    received += std::max(change, 0.L);
                }
            }
            audit.moved += received;
            if (borrow && balance != 0)
                exchange->pending.push_back({base, balance});
            else
                audit.imbalance += std::abs(balance);
        }
        for (int j = 0; j < N; ++j) {
            auto const &u = gas[base + j];
            check(u, "limited work");
            if (!u[rho])
                continue;
            double const thermal = internalEnergy(u);
            audit.minThermal = std::min(audit.minThermal, thermal);
            audit.minFraction = std::min(audit.minFraction, thermal / u[E]);
        }
    }
};

struct MomentumAudit {
    long double peakDefect = 0, peakUsage = 0, peakTorque = 0;
    double minThermal = std::numeric_limits<double>::infinity(), minFraction = 1;
};
enum class Transport { original, local, pooled, directed };
struct TransportBudget {
    Impulse fv{}, dg{}, missing{}, right{}, left{}, wantRight{}, wantLeft{};
};
struct TransportAudit {
    Impulse before{}, dg{}, remaining{}, sent{};
    long double exchanged = 0;
    double peakShare = 0, minHeat = std::numeric_limits<double>::infinity();
};
struct Surface {
    V local{}, right{}, left{};
    int base;
};
struct Stats {
    TransportAudit flux;
    MomentumAudit momentum;
    EnergyAudit work, mixing, transport;
    long long shortfalls = 0, fallbacks = 0, redistributions = 0;
    long double redistributed = 0;
    long long limitedSpeeds = 0, neighborTransfers = 0;
    long double returnedEnergy = 0, faceEnergy = 0, roundingEnergy = 0;
    long long faceReturns = 0, saturated = 0;
    long double residualHeat = 0;
    double maxReserveCourant = 0, maxReserveSpecific = 0;
    double peakLimitedSpecific = 0;
    long long stages = 0, retries = 0, limited = 0, cuts = 0, interior = 0, surface = 0, active = 0;
};
struct Patch {
    int base;
    std::array<U, HLLC::kInternalFaces> anti;
};
// A dry node cannot pay a negative incoming residual. Cancel the
// common outward mass flux using one factor on the full live flux.
// This keeps one conservative gas packet for both sides of the face.
void limitOutflow(U &flux, double outgoing) {
    if ((outgoing > 0 && flux[rho] > 0) || (outgoing < 0 && flux[rho] < 0)) {
        double const excess = flux[rho] - outgoing;
        flux *= std::max(0., excess / flux[rho]);
    }
}
// Galilean transform of a state or of the flux relative to a moving face.
U shiftNormal(U q, int axis, double speed) {
    q[E] += speed * (q[axis] + .5 * speed * q[rho]);
    q[axis] += speed * q[rho];
    return q;
}

// Nodal DG volume flux for uniform advection, divided by the drift speed.
// Only its mass component is needed. The donor supplies the other fields.
std::array<double, 3> advectiveDensity(Gas const &u, int first, int step) {
    std::array<double, 4> values;
    for (int j = 0; j < 4; ++j)
        values[j] = u[first + j * step][rho] - u[first][rho];
    auto const derivative = Line::strongDerivative(0, values);
    std::array<double, 3> result;
    double current = u[first][rho];
    for (int j = 0; j < 3; ++j) {
        current += Line::weights[j] * derivative[j];
        result[j] = current;
    }
    return result;
}

// A positive upwind packet on a *fixed* Cartesian subcell. The three faces
// are at cumulative LGL weights, not at the neighboring LGL nodes.
U driftPacket(U const &l, U const &r, double target, int j, double speed, double rise) {
    auto const &up = speed > 0 ? l : r;
    if (!up[rho])
        return {};
    double const face = j == 0 ? 1. / 12 : j == 1 ? .5 : 11. / 12;
    double const t = (2 * face - 1 - Line::nodes[j]) / (Line::nodes[j + 1] - Line::nodes[j]);
    double const cost = speed > 0 ? t * rise : -(1 - t) * rise;
    double const density = std::clamp(target, std::min(l[rho], r[rho]), std::max(l[rho], r[rho]));
    double const mass = std::min(density, lift(up, cost)[rho]);
    return (speed * (mass / up[rho])) * up;
}

struct FieldView {
    Gas const &u;
    Values const &phi;
    std::vector<V> const &g;
};

struct Run {
    Mesh &m;
    bool hllc, balanced, allFV;
    bool conserveMomentum = false, neighborHeat = false, conserveAngular = false;
    // Single-change controls for the standalone surface accuracy study.
    bool surfacePenalty = true, effectiveLift = true;
    State const *reference = nullptr;
    V spin{};
    std::vector<unsigned char> modelSurface;
    V drift{};
    bool fitted = false;
    Gas moving;
    Impulse modelMomentum{};

    V arm(int i, double t) const {
        V x = m.geo[i].x;
        for (int d = 0; d < 3; ++d)
            x[d] -= t * drift[d];
        return x;
    }

    void setReference(State const &model, V const &omega) {
        reference = &model;
        spin = omega;
        fitted = false;
        drift = {};
        moving.clear();
        classify(model.u);
    }
    void classify(Gas const &gas) {
        modelSurface.resize(m.cells);
        for (int b = 0; b < m.cells; ++b) {
            double lo = std::numeric_limits<double>::max(), hi = 0;
            for (int i = b * N; i < (b + 1) * N; ++i) {
                lo = std::min(lo, gas[i][rho]);
                hi = std::max(hi, gas[i][rho]);
            }
            modelSurface[b] = lo <= .02 * hi;
        }
    }
    // The star starts centered on the origin. Rigid rotation vanishes there.
    // Average all eight coincident traces once. No prescribed boost or density
    // profile is needed, and a stationary model never seeds diffuse gas.
    void fitTranslation(State const &s) {
        fitted = true;
        Impulse momentum{};
        long double mass = 0;
        for (int corner = 0; corner < 8; ++corner) {
            int i = m.center;
            for (int a = 0; a < 3; ++a)
                if (corner & (1 << a))
                    i += 3 * stride[a] - N * m.step[a];
            auto const &u = s.u[i];
            mass += u[rho];
            for (int a = 0; a < 3; ++a)
                momentum[a] += u[a];
        }
        if (!mass || !reference->u[m.center][rho])
            return;
        for (int a = 0; a < 3; ++a)
            drift[a] = double(momentum[a] / mass);
        if (drift != V{})
            moving.resize(m.n);
    }

    // Reconstruct the rotating background at the stage center. Only the
    // Bernoulli level and the isentrope come from the recovered SCF model.
    // Use the live potential and gradient without a second Poisson solve.
    void track(State const &s) {
        if (!fitted)
            fitTranslation(s);
        if (moving.empty())
            return;
        auto const &c = reference->u[m.center];
        double const h0 = gammaGas * pressure(c) / (gm * c[rho]);
        double const level = h0 + reference->phi[m.center];
        double const ratio = c[tau] / c[rho];
        modelMomentum = {};
        for (int i = 0; i < m.n; ++i) {
            auto const v = cross(spin, arm(i, s.time));
            double const h = std::max(0., level - s.phi[i] + .5 * norm2(v));
            double const density = c[rho] * power32(h / h0);
            auto &u = moving[i];
            u[rho] = density;
            u[tau] = ratio * density;
            for (int d = 0; d < 3; ++d) {
                u[d] = density * v[d];
                if (density) {
                    if (std::abs(m.geo[i].x[d]) >= length / 2)
                        throw std::domain_error("moving model touches the box boundary");
                    modelMomentum[d] += m.geo[i].w * u[d];
                }
            }
            u[E] = density * (h / gammaGas + .5 * norm2(v));
        }
        classify(moving);
    }
    Transport transport = Transport::original;
    std::vector<Surface> surface;
    EnergyPolicy policy = EnergyPolicy::positive;
    std::array<double, 4> invWidth;
    std::vector<Patch> patches;
    Values predicted;
    Stats stats;
    Run(Mesh &mesh, bool contact, bool wb, bool fv)
      : m(mesh)
      , hllc(contact)
      , balanced(wb)
      , allFV(fv)
      , predicted(m.n) {
        for (int j = 0; j < 4; j++)
            invWidth[j] = 2 / (m.h * Line::weights[j]);
        patches.reserve(m.cells / 10);
    }
    // A single local hydrostatic profile and cap per fully gas-filled element.
    void background(FieldView const &s, int base, std::array<U, N> &e) const {
        int a = base;
        for (int i = base + 1; i < base + N; i++)
            if (s.phi[i] > s.phi[a])
                a = i;
        U const &u = s.u[a];
        double const p = pressure(u), h = gammaGas * p / (gm * u[rho]),
                     t = U::entropyTracer(p / gm);
        double scale = 1;
        for (int j = 0; j < N; ++j) {
            int const i = base + j;
            double const z = 1 + (s.phi[a] - s.phi[i]) / h, y = power32(z);
            e[j][rho] = u[rho] * y;
            e[j][E] = (p / gm) * y * z;
            e[j][tau] = t * y;
            auto const &v = s.u[i];
            double const b = v[rho] * e[j][E], d = e[j][rho] * v[E];
            double const disc = (b - d) * (b - d) + 2 * e[j][rho] * e[j][E] * norm2(v);
            double const cap =
                2 * v[rho] * v.energyResidual(1 / v[rho]) / (b + d + std::sqrt(disc));
            scale = std::min({scale, cap, v[tau] / e[j][tau]});
        }
        for (auto &v : e)
            v *= scale;
    }
    // Allow for the smallest single RK weight (0.1) and rounding in the
    // mix with vacuum. Subnormal mixtures still use the scaled Riemann solve.
    static constexpr double mixDensity = (10 / std::numeric_limits<double>::max()) *
        (1 + 8 * std::numeric_limits<double>::epsilon());
    // Roll an inadmissible FV node back locally. The node with the largest
    // quadrature mass in the same element takes its signed increment. Move
    // E + Phi_old rho and include the displacement in the first-moment ledger.
    // Heat, force and torque are settled later against the actual update.
    void redistribute(State const &s, State &out, int base, int i, V &miss) {
        auto &bad = out.u[i];
        U const delta = bad - s.u[i];
        int best = -1;
        double mass = 0;
        for (int k = base; k < base + N; ++k) {
            auto const &v = out.u[k];
            double const weight = m.geo[k].w * v[rho];
            if (k != i && weight > mass && v[tau] > 0) {
                mass = weight;
                best = k;
            }
        }
        if (best >= 0) {
            U packet = (m.geo[i].w / m.geo[best].w) * delta;
            packet[E] += packet[rho] * (s.phi[i] - s.phi[best]);
            auto &v = out.u[best];
            // Test the actual rounded sums. Any heat debt is settled below.
            if (v[rho] + packet[rho] >= mixDensity && v[tau] + packet[tau] > 0) {
                v += packet;
                bad = s.u[i];
                double const amount = m.geo[i].w * delta[rho];
                for (int d = 0; d < 3; ++d)
                    miss[d] -= amount * (m.geo[best].x[d] - m.geo[i].x[d]);
                ++stats.redistributions;
                stats.redistributed += std::abs(amount);
                return;
            }
        }
        // An energy-only deficit can use the conservative heat budget.
        if (bad[rho] >= mixDensity && bad[tau] > 0 && std::isfinite(pressure(bad)))
            return;
        // Without a local receiver, move the entire signed predictor and
        // empty this node. Wait for all adjacent predictors before merging.
        pending.push_back({i, bad});
        bad = {};
    }
    struct Remainder {
        int i;
        U packet;
    };
    std::vector<Remainder> pending;
    // All local thermal budgets have settled. Only accept a complete
    // transfer if its recipient remains admissible. No new heat credit.
    void settleRemainders(State const &s, State &out, TransportBudget &sum) {
        for (auto const &[i, packet] : pending) {
            int best = -1;
            double mass = 0;
            U merged{};
            for (int d = 0; d < 3; ++d)
                for (int sign : {-1, 1}) {
                    int const b = m.neighbor(i / N, d, sign);
                    if (b < 0)
                        continue;
                    for (int k = N * b; k < N * (b + 1); ++k) {
                        double const weight = m.geo[k].w * out.u[k][rho];
                        if (weight <= mass)
                            continue;
                        U p = (m.geo[i].w / m.geo[k].w) * packet;
                        p[E] += p[rho] * (s.phi[i] - s.phi[k]);
                        p += out.u[k];
                        if (p[rho] >= mixDensity && p[tau] > 0 && pressure(p) > 0) {
                            best = k;
                            mass = weight;
                            merged = p;
                        }
                    }
                }
            if (best < 0)
                throw InvalidPredictor{};
            check(merged, "FV neighbor transfer");
            out.u[best] = merged;
            predicted[best] = merged[rho];
            double const amount = m.geo[i].w * packet[rho];
            for (int d = 0; d < 3; ++d) {
                double const diff = amount * (m.geo[best].x[d] - m.geo[i].x[d]);
                sum.missing[d] -= diff;
                sum.fv[d] -= diff;
            }
            ++stats.redistributions;
            stats.redistributed += std::abs(amount);
            ++stats.neighborTransfers;
            double const heat = internalEnergy(merged);
            stats.transport.minThermal = std::min(stats.transport.minThermal, heat);
            stats.transport.minFraction = std::min(stats.transport.minFraction, heat / merged[E]);
        }
    }
    // In dry and near-surface elements use FV with hydrostatic pressure
    // corrections on each side. The live state chooses the treatment every stage.
    void predictor(State const &s, State &out, int b, double dt, Impulse &boundary, Impulse &torque,
        TransportBudget &sum, HeatExchange &exchange) {
        int const base = N * b;
        double lo = std::numeric_limits<double>::max(), hi = 0;
        for (int i = base; i < base + N; ++i) {
            lo = std::min(lo, s.u[i][rho]);
            hi = std::max(hi, s.u[i][rho]);
        }
        auto const &source = reference && moving.empty() ? *reference : s;
        FieldView const model{moving.empty() ? source.u : moving, source.phi, source.g};
        FieldView const live{s.u, s.phi, s.g};
        bool const dg = !allFV && lo > .02 * hi && !(reference && modelSurface[b]);
        V miss{};
        if (transport != Transport::original && (hi || reference))
            for (int i = base; i < base + N; ++i)
                for (int a = 0; a < 3; ++a)
                    miss[a] += dt * m.geo[i].w * (s.u[i][a] - (reference ? model.u[i][a] : 0.));
        if (dg) {
            ++stats.interior;
            patches.emplace_back().base = base;
        } else if (hi)
            ++stats.surface;
        std::array<U, N> equilibrium{}, rotating{};
        if (dg && balanced) {
            background(live, base, equilibrium);
            if (reference)
                background(model, base, rotating);
        }
        int edge = 0;
        auto const &livePhi = s.phi;
        HLLC::forEachLine([&](int a, int start, int step) {
            int const first = base + start, end = first + 3 * step;
            int const minus = m.neighbor(b, a, -1), plus = m.neighbor(b, a, 1);
            U const outside{};
            std::array<U, 4> refRate{};
            std::array<double, 3> refMass{}, refOut{};
            bool nonzero = false;
            // For a known rotating equilibrium subtract the reference
            // conservative flux (including Phi F_rho) before limiting.
            // Both scatter operations must use the LIVE nodal potential.
            auto line = [&](FieldView const &state, std::array<U, N> const &e, bool subtract) {
                auto const referenceP = [&](int i) {
                    if (!balanced)
                        return 0.;
                    return dg ? gm * e[i - base][E] : pressure(state.u[i]);
                };
                int const prev = N * minus + start + 3 * step, following = N * plus + start;
                U const &l = minus < 0 ? outside : state.u[prev];
                U const &r = plus < 0 ? outside : state.u[following];
                if (!dg && !l[rho] && !r[rho] &&
                    ((!reference && !hi) ||
                        !(state.u[first][rho] || state.u[first + step][rho] ||
                            state.u[end - step][rho] || state.u[end][rho])) &&
                    (subtract || !reference || !nonzero))
                    return;
                if (subtract)
                    nonzero = true;
                // A nearly tangential stream can still amplify trace jumps at
                // the free surface. Use the full model speed on FV/FV faces.
                // The two model traces at coincident LGL nodes can differ
                // by a last bit. Subtract each from its own gas trace first.
                // Both adjacent elements use the same oriented face flux.
                auto face = [&](U const &v, U const &w, int cell, int left, int right) {
                    U f = riemann(v, w, a, true);
                    if (!subtract && reference && surfacePenalty && cell >= 0 && modelSurface[b] &&
                        modelSurface[cell]) {
                        auto const &q = model.u[left];
                        if (q[rho]) {
                            double const speed = std::sqrt(norm2(q)) / q[rho] +
                                std::sqrt(gammaGas * pressure(q) / q[rho]);
                            f += (.5 * speed) * ((v - q) - (w - model.u[right]));
                        }
                    }
                    return f;
                };
                U left = face(l, state.u[first], minus, prev, first);
                // Count the actual open-boundary flux before subtracting hydrostatic
                // pressure. The normal sets the sign of all three components.
                if (!subtract && minus < 0) {
                    double const area = m.geo[first].w * invWidth[0];
                    Impulse impulse{};
                    for (int d = 0; d < 3; ++d) {
                        impulse[d] = -dt * area * left[d];
                        boundary[d] += impulse[d];
                    }
                    addMoment(torque, m.geo[first].x, impulse);
                    out.escape(left, state.phi[first], -dt * area);
                }
                left[a] -= referenceP(first);
                left[E] += state.phi[minus < 0 ? first : prev] * left[rho];
                std::array<U, 4> flux{}, pot{}, gflux{};
                std::array<U, 3> high{}, ph{};
                if (dg) {
                    for (int j = 0; j < 4; ++j) {
                        int const i = first + step * j;
                        flux[j] = state.u[i].flux(a);
                        flux[j][a] -= referenceP(i);
                        gflux[j] = flux[j];
                        gflux[j][E] += state.phi[i] * state.u[i][a];
                        pot[j][0] = state.phi[i];
                    }
                    high = nodal::detail::dgFluxes<3, 4>(gflux);
                    ph = nodal::detail::dgFluxes<3, 4>(pot);
                }
                double const bulk = subtract || dg ? 0. : drift[a];
                std::array<double, 3> target{};
                if (bulk)
                    target = advectiveDensity(state.u, first, step);
                for (int j = 0; j < 4; ++j) {
                    int const i = first + j * step, k = i + step;
                    U right, next;
                    if (j == 3) {
                        right = face(state.u[end], r, plus, end, following);
                        if (!subtract && plus < 0) {
                            double const area = m.geo[end].w * invWidth[3];
                            Impulse impulse{};
                            for (int d = 0; d < 3; ++d) {
                                impulse[d] = +dt * area * right[d];
                                boundary[d] += impulse[d];
                            }
                            addMoment(torque, m.geo[end].x, impulse);
                            out.escape(right, state.phi[end], dt * area);
                        }
                        right[a] -= referenceP(end);
                        right[E] += state.phi[end] * right[rho];
                    } else if (dg) {
                        auto const &u = state.u[i], &v = state.u[k], &eu = e[i - base],
                                   &ev = e[k - base];
                        if (hllc) {
                            right = HLLC::lowFlux(u, v, a);
                            if (balanced && eu[rho] > 0 && ev[rho] > 0)
                                right -= HLLC::lowFlux(eu, ev, a);
                        } else {
                            double const speed = std::max(waves(u, a), waves(v, a));
                            right = 0.5 * (flux[j] + flux[j + 1] - speed * ((v - ev) - (u - eu)));
                        }
                        right[E] += ph[j][0] * right[rho];
                        auto &anti = patches.back().anti[edge + j];
                        U const correction = high[j] - right;
                        anti = reference && !subtract ? correction - anti : correction;
                        next = right;
                    } else {
                        double const phi = std::max(state.phi[i], state.phi[k]);
                        U const u = balanced ? lift(state.u[i], phi - state.phi[i]) : state.u[i];
                        U const v = balanced ? lift(state.u[k], phi - state.phi[k]) : state.u[k];
                        // At a model wet/dry edge lift the Riemann states
                        // through the effective potential. At equilibrium
                        // h_wet - (Psi_dry - Psi_wet) = C - Psi_dry <= 0.
                        // The physical pressure source and energy flux still
                        // use the original gravitational potential.
                        bool const edgeLift = reference && effectiveLift &&
                            bool(model.u[i][rho]) != bool(model.u[k][rho]);
                        double const rise = edgeLift || bulk ? (state.phi[k] - state.phi[i]) -
                                .5 *
                                    (norm2(cross(spin, arm(k, s.time))) -
                                        norm2(cross(spin, arm(i, s.time)))) :
                                                               0.;
                        auto const l = edgeLift ? lift(state.u[i], rise) : u;
                        auto const r = edgeLift ? lift(state.u[k], -rise) : v;
                        if (bulk) {
                            // Solve relative to the moving core, transform back,
                            // then restore swept gas once. The combined mass flux
                            // below enters both work and the first moment.
                            auto const f = riemann(
                                shiftNormal(l, a, -bulk), shiftNormal(r, a, -bulk), a, hllc);
                            right = shiftNormal(f, a, bulk) +
                                driftPacket(state.u[i], state.u[k], target[j], j, bulk, rise);
                        } else
                            right = riemann(l, r, a, hllc);
                        if (subtract && (!state.u[i][rho] || !state.u[k][rho])) {
                            refOut[j] = right[rho];
                            right = U{};
                        } else if (!subtract && refOut[j] != 0)
                            limitOutflow(right, refOut[j]);
                        // Diffuse the specific perturbation at internal FV
                        // interfaces. The harmonic density gives equal and
                        // opposite fluxes and vanishes at the vacuum edge.
                        // Include this mass flux in both work and transport.
                        if (!subtract && reference) {
                            auto const &l0 = model.u[i], &r0 = model.u[k];
                            if (l0[rho] && r0[rho]) {
                                double const speed = std::max(waves(l0, a), waves(r0, a));
                                double const factor = 2 * speed / (l0[rho] + r0[rho]);
                                right += factor *
                                    (r0[rho] * (state.u[i] - l0) - l0[rho] * (state.u[k] - r0));
                            }
                        }
                        right[E] += phi * right[rho];
                        next = right;
                        if (balanced) {
                            right[a] -= pressure(u);
                            next[a] -= pressure(v);
                        }
                    }
                    // Duplicated endpoint traces have zero separation. Only
                    // internal subcell fluxes contribute to the volume moment.
                    if (transport != Transport::original && j < 3) {
                        if (subtract)
                            refMass[j] = right[rho];
                        else
                            miss[a] -= dt * m.geo[i].w * invWidth[j] *
                                (m.geo[k].x[a] - m.geo[i].x[a]) * (right[rho] - refMass[j]);
                    }
                    U rate = invWidth[j] * scatter(left - right, livePhi[i]);
                    if (dg || !balanced)
                        rate[a] += (state.u[i][rho] - e[i - base][rho]) * state.g[i][a];
                    if (subtract)
                        refRate[j] = rate;
                    else
                        out.u[i] += dt * (reference ? rate - refRate[j] : rate);
                    left = next;
                }
            };
            if (reference)
                line(model, rotating, true);
            line(live, equilibrium, false);
            if (dg)
                edge += 3;
        });
        if (!dg && !moving.empty() && policy == EnergyPolicy::positive) {
            for (int i = base; i < base + N; ++i) {
                auto const &u = out.u[i];
                if (!(u[rho] >= mixDensity && u[tau] > 0 && pressure(u) > 0) && u != U{})
                    redistribute(s, out, base, i, miss);
            }
        }
        WorkBudget budget;
        for (int i = base; i < base + N; ++i) {
            if (policy == EnergyPolicy::positive)
                budget.propose(out.u[i], i - base, 0, stats.transport, true);
            else
                check(out.u[i], "predictor");
            predicted[i] = out.u[i][rho];
        }
        if (policy == EnergyPolicy::positive)
            budget.finish(m, out.u, base, stats.transport, HeatPhase::predictor, &exchange);
        if (transport != Transport::original && (hi || reference || !moving.empty())) {
            if (dg)
                for (int a = 0; a < 3; ++a)
                    sum.dg[a] += miss[a];
            else if (hi)
                surface.push_back(Surface{.local = miss, .base = base});
            else
                for (int a = 0; a < 3; ++a) {
                    sum.missing[a] += miss[a];
                    sum.fv[a] += miss[a];
                }
        }
    }
    // All directions share one set of signed face budgets and one element factor.
    void correct(State const &s, State &out, Patch const &patch, double dt, TransportBudget &sum) {
        std::array<nodal::detail::DensityBudget<double>, N> budget{};
        std::array<U, N> delta{};
        int const base = patch.base;
        int edge = 0;
        HLLC::forEachLine([&](int, int start, int step) {
            bool const local = nodal::detail::troubled<4>(
                [&](int j) -> U const & { return s.u[base + start + step * j]; });
            stats.active += local;
            for (int j = 0; j < 3; ++j) {
                int const i = start + step * j;
                double const f = dt * patch.anti[edge++][rho];
                budget[i].add(-f * invWidth[j], local);
                budget[i + step].add(f * invWidth[j + 1], local);
            }
        });
        for (int j = 0; j < N; ++j) {
            auto &q = budget[j];
            if (!q.troubled) {
                q.plus = q.minus = 1;
                continue;
            }
            int const i = base + j;
            double lo = predicted[i], hi = lo;
            for (int a = 0; a < 3; ++a)
                for (int sign : {-1, 1}) {
                    int k = i + sign * stride[a];
                    if (j / stride[a] % 4 == (sign > 0 ? 3 : 0)) {
                        int const b = m.neighbor(base / N, a, sign);
                        if (b < 0)
                            continue;
                        k = b * N + j - 3 * sign * stride[a];
                    }
                    lo = std::min(lo, predicted[k]);
                    hi = std::max(hi, predicted[k]);
                }
            q.limit(predicted[i], lo, hi);
        }
        edge = 0;
        HLLC::forEachLine([&](int, int start, int step) {
            for (int j = 0; j < 3; ++j) {
                int const i = start + step * j, k = i + step;
                auto const &a = budget[i], &b = budget[k];
                auto const &f = patch.anti[edge++];
                double const theta = f[rho] > 0 ? std::min(a.minus, b.plus) :
                    f[rho] < 0                  ? std::min(a.plus, b.minus) :
                                                  1.;
                stats.limited += theta < 1;
                delta[i] -= (dt * theta * invWidth[j]) * scatter(f, s.phi[base + i]);
                delta[k] += (dt * theta * invWidth[j + 1]) * scatter(f, s.phi[base + k]);
            }
        });
        double lambda = 1;
        for (int j = 0; j < N; ++j)
            lambda = nodal::detail::positivityFactor<3, double>(out.u[base + j], delta[j], lambda);
        stats.cuts += lambda < 1;
        if (transport != Transport::original)
            for (int j = 0; j < N; ++j)
                for (int a = 0; a < 3; ++a)
                    sum.dg[a] -= lambda * m.geo[base + j].w * m.geo[base + j].x[a] * delta[j][rho];
        for (int j = 0; j < N; ++j)
            out.u[base + j] += lambda * delta[j];
    }
    // Exchange gas only between wet neighbors in the FV surface elements.
    // Use the same face potential as in the hydrostatic flux. The donor
    // pays for a potential rise and the recipient keeps any released heat.
    double allowance(State const &s, State const &out, int i, int k) const {
        auto const &u = out.u[i];
        auto const &v = out.u[k];
        if (!u[rho] || !v[rho])
            return 0;
        double const heat = internalEnergy(u);
        double const rise = std::max(0., s.phi[k] - s.phi[i]);
        // At most one outgoing link per axis. Reserve 10% of the donor
        // even if all three directions exhaust their allowances.
        return 0.3 * std::min(m.geo[i].w * u[rho], m.geo[k].w * v[rho]) *
            (heat / (heat + u[rho] * rise));
    }
    void collect(State const &s, State const &out, int base, V const &miss, TransportBudget &sum) {
        surface.push_back(Surface{.local = miss, .base = base});
        collect(s, out, surface.back(), sum);
    }
    void collect(State const &s, State const &out, Surface &q, TransportBudget &sum) {
        V const miss = q.local;
        int const base = q.base;
        HLLC::forEachLine([&](int a, int start, int step) {
            for (int j = 0; j < 3; ++j) {
                int const i = base + start + step * j, k = i + step;
                double const gap = m.geo[k].x[a] - m.geo[i].x[a];
                q.right[a] += gap * allowance(s, out, i, k);
                q.left[a] += gap * allowance(s, out, k, i);
            }
        });
        for (int a = 0; a < 3; ++a) {
            // Limit local preferences in very dilute cells. The pooled
            // remainder still has access to the full admissible interval.
            constexpr double preference = 0.04;
            q.local[a] = transport == Transport::pooled ?
                0. :
                std::clamp(miss[a], -preference * q.left[a], preference * q.right[a]);
            if (transport == Transport::directed) {
                sum.wantRight[a] += std::max(q.local[a], 0.);
                sum.wantLeft[a] += std::max(-q.local[a], 0.);
            }
            sum.missing[a] += miss[a] - q.local[a];
            sum.right[a] += q.right[a] - q.local[a];
            sum.left[a] += q.left[a] + q.local[a];
            sum.fv[a] += miss[a];
        }
    }
    void transportMass(State const &s, State &out, TransportBudget const &sum) {
        V share{}, preferred{};
        // The directed scheme uses only edges aligned with the net
        // transport defect. It cannot create canceling currents in an
        // expanding or stationary star whose net defect vanishes.
        auto &audit = stats.flux;
        for (int a = 0; a < 3; ++a) {
            long double rem = sum.missing[a];
            long double room = rem > 0 ? sum.right[a] : sum.left[a];
            if (transport == Transport::directed) {
                long double const net = sum.fv[a] + sum.dg[a];
                long double const wanted = net > 0 ? sum.wantRight[a] : sum.wantLeft[a];
                long double const used = std::min(wanted, std::abs(net));
                preferred[a] = wanted ? std::copysign(double(used / wanted), double(net)) : 0.;
                rem = std::copysign(std::abs(net) - used, net);
                // sum.right and sum.left already account for all signed
                // preferences. Remove the opposite sign from the budget.
                room = net > 0 ? sum.right[a] - sum.wantLeft[a] : sum.left[a] - sum.wantRight[a];
            }
            if (std::abs(rem) > room)
                throw std::domain_error("insufficient FV moment capacity");
            share[a] = rem ? double(rem / room) : 0;
            audit.peakShare = std::max(audit.peakShare, std::abs(share[a]));
            audit.remaining[a] += 0.6L * rem;
            audit.before[a] += 0.6L * sum.fv[a];
            audit.dg[a] += 0.6L * sum.dg[a];
        }
        for (auto const &q : surface) {
            int const base = q.base;
            std::array<U, N> change{};
            V factor{};
            for (int a = 0; a < 3; ++a) {
                double const b = share[a];
                double const first = transport != Transport::directed ? q.local[a] :
                    preferred[a] * q.local[a] > 0 ? std::abs(preferred[a]) * q.local[a] :
                                                    0.;
                double const target = first + b * (b > 0 ? q.right[a] - first : q.left[a] + first);
                double const available = target > 0 ? q.right[a] : q.left[a];
                factor[a] = available ? std::clamp(target / available, -1., 1.) : 0.;
            }
            HLLC::forEachLine([&](int a, int start, int step) {
                if (!factor[a])
                    return;
                for (int j = 0; j < 3; ++j) {
                    int i = base + start + j * step, k = i + step;
                    if (factor[a] < 0)
                        std::swap(i, k);
                    auto const &u = out.u[i];
                    double const amount = std::abs(factor[a]) * allowance(s, out, i, k);
                    if (!amount)
                        continue;
                    U const packet = (amount / u[rho]) * u;
                    U cost = packet, credit = packet;
                    double const rise = s.phi[k] - s.phi[i];
                    cost[E] += amount * std::max(0., rise);
                    credit[E] += amount * std::max(0., -rise);
                    change[i - base] -= (1 / m.geo[i].w) * cost;
                    change[k - base] += (1 / m.geo[k].w) * credit;
                    audit.sent[a] += 0.6L * amount * (m.geo[k].x[a] - m.geo[i].x[a]);
                    audit.exchanged += 0.6L * amount;
                }
            });
            for (int j = 0; j < N; ++j) {
                auto &u = out.u[base + j];
                u += change[j];
                check(u, "FV moment transfer");
                if (u[rho])
                    audit.minHeat = std::min(audit.minHeat, internalEnergy(u));
            }
        }
    }
    // Write e = E/rho. Cauchy-Schwarz gives (sum |v_d| + 3c)^2
    // <= (6 + 9 gamma (gamma-1)) e = 16 e for this gas. Use the
    // narrowest LGL subcell in each direction and the Euler stage dt.
    double specificEnergyLimit(double dt) const {
        double const lambda = dt * invWidth[0];
        constexpr double courant = .9;
        return (courant * courant) / (16 * lambda * lambda);
    }

    struct Reservoir {
        long double room = 0, deposit = 0, mass = 0, extra = 0;
    };
    std::vector<Reservoir> reservoirs;
    // Every element reserves its own capacity first. Transfer any remainder
    // once to adjacent elements, never forwarding heat from a neighbor.
    void settleHeat(double reserve) {
        for (int b = 0; b < m.cells; ++b) {
            auto &r = reservoirs[b];
            if (r.deposit <= r.room)
                continue;
            long double const need = r.deposit - r.room;
            std::array<int, 6> targets;
            int count = 0;
            long double available = 0, neighborMass = 0;
            for (int d = 0; d < 3; ++d)
                for (int sign : {-1, 1}) {
                    int const k = m.neighbor(b, d, sign);
                    if (k >= 0 && reservoirs[k].mass > 0) {
                        targets[count++] = k;
                        neighborMass += reservoirs[k].mass;
                        available += std::max(0.L, reservoirs[k].room - reservoirs[k].deposit);
                    }
                }
            // Use only headroom left after every element has paid itself.
            // If the first tier fills, split the rest by wet mass over the
            // source and its faces. This spends a separate, strictly bounded
            // reserve, shared by all requests touching each recipient.
            long double const tx = std::min(need, available);
            long double const fraction = tx ? tx / available : 0;
            long double const rest = need - tx;
            long double const extra = rest / (r.mass + neighborMass);
            if (rest > 0) {
                ++stats.saturated;
                stats.residualHeat += rest;
                r.extra += extra;
                if (r.extra > reserve)
                    throw std::domain_error("Courant capacity");
            }
            for (int j = 0; j < count; ++j) {
                auto &v = reservoirs[targets[j]];
                if (v.room > v.deposit)
                    v.deposit = std::min(v.room, v.deposit + fraction * (v.room - v.deposit));
                v.extra += extra;
                if (v.extra > reserve)
                    throw std::domain_error("Courant capacity");
            }
            r.deposit = r.room;
            stats.faceEnergy += tx + extra * neighborMass;
            if (count)
                ++stats.faceReturns;
        }
    }

    void project(State const &s, State &out, Impulse defect, Impulse torque = {}, double dt = 0.) {
        bool const limit = dt > 0 && !moving.empty() && policy == EnergyPolicy::positive;
        double const ceiling = limit ? specificEnergyLimit(dt) : 0.;
        // Leave 10% of the specific-energy ceiling for saturated patches.
        double const bound = .9 * ceiling;
        if (limit) {
            reservoirs.resize(m.cells);
            std::fill(reservoirs.begin(), reservoirs.end(), Reservoir{});
        }
        RotationFit fit;
        auto &audit = stats.momentum;
        long double capacity = 0;
        // The density limiter has finished using this workspace.
        auto &slack = predicted;
        for (int i = 0; i < m.n; ++i) {
            auto &u = out.u[i];
            auto const &v = s.u[i];
            if (!u[rho] && !v[rho])
                continue;
            long double const w = m.geo[i].w;
            if (limit && u[rho]) {
                reservoirs[i / N].mass += w * u[rho];
                double const cap = bound * u[rho];
                if (u[E] > cap) {
                    // At fixed density scaling (m,E) by f < 1 scales
                    // kinetic energy by f^2. The resulting heat is positive.
                    ++stats.limitedSpeeds;
                    stats.peakLimitedSpecific = std::max(stats.peakLimitedSpecific, u[E] / u[rho]);
                    reservoirs[i / N].deposit += w * (static_cast<long double>(u[E]) - cap);
                    double const f = cap / u[E];
                    for (int d = 0; d < 3; ++d)
                        u[d] *= f;
                    u[E] = cap;
                } else
                    reservoirs[i / N].room += w * (static_cast<long double>(cap) - u[E]);
            }
            Impulse change{};
            for (int d = 0; d < 3; ++d) {
                change[d] = w * (static_cast<long double>(u[d]) - v[d]);
                defect[d] += change[d];
            }
            if (conserveAngular)
                addMoment(torque, m.geo[i].x, change);
            if (!u[rho])
                continue;
            // A ball of radius 0.9 I / sqrt(2 E / rho) around m is contained
            // in |m'|^2 <= 2 rho (E - 0.1 I). Cold nodes get less impulse.
            double const internal = internalEnergy(u);
            slack[i] = 0.9 * internal * std::sqrt(0.5 * u[rho] / u[E]);
            capacity += w * slack[i];
            if (conserveAngular)
                fit.add(m.geo[i].x, w * slack[i]);
        }
        if (limit) {
            for (auto const &r : reservoirs)
                stats.returnedEnergy += r.deposit;
            settleHeat(ceiling - bound);
        }
        long double const size = magnitude(defect);
        if (!(size <= capacity && std::isfinite(capacity)))
            throw std::domain_error("insufficient momentum capacity");
        audit.peakDefect = std::max(audit.peakDefect, size);
        if (conserveAngular)
            audit.peakTorque = std::max(audit.peakTorque, magnitude(torque));
        if (capacity == 0) {
            if (limit)
                for (auto const &r : reservoirs)
                    if (r.deposit || r.extra)
                        throw std::domain_error("Courant capacity");
            if (conserveAngular && magnitude(torque) != 0)
                throw std::domain_error("no angular capacity");
            return;
        }
        audit.peakUsage = std::max(audit.peakUsage, size / capacity);
        V direction{}, center{}, spin{};
        if (conserveAngular) {
            auto const omega = fit.fit(capacity, defect, torque, center);
            for (int d = 0; d < 3; ++d)
                spin[d] = double(omega[d]);
        }
        for (int d = 0; d < 3; ++d)
            direction[d] = double(-defect[d] / capacity);
        double heatFraction = 0, extra = 0;
        long double residual = 0;
        for (int i = 0; i < m.n; ++i) {
            if (limit && i % N == 0) {
                stats.roundingEnergy += std::abs(residual);
                auto const &r = reservoirs[i / N];
                residual = r.deposit + r.extra * r.mass;
                heatFraction = r.deposit ? double(r.deposit / r.room) : 0.;
                extra = double(r.extra);
            }
            auto &u = out.u[i];
            if (!u[rho])
                continue;
            // The impulse budget used the pre-deposit thermal reserve.
            if (heatFraction || extra) {
                double const old = u[E], cap = bound * u[rho];
                u[E] = std::min(cap, old + heatFraction * (cap - old)) + extra * u[rho];
                if (extra && u[E] > ceiling * u[rho])
                    throw std::domain_error("Courant capacity");
                residual -= m.geo[i].w * (static_cast<long double>(u[E]) - old);
            }
            V correction = direction;
            if (conserveAngular) {
                V arm{};
                for (int d = 0; d < 3; ++d)
                    arm[d] = m.geo[i].x[d] - center[d];
                auto const turn = cross(spin, arm);
                for (int d = 0; d < 3; ++d)
                    correction[d] += turn[d];
                double const fraction = std::sqrt(norm2(correction));
                if (!(fraction <= 1.))
                    throw std::domain_error("insufficient rotational heat reserve");
                audit.peakUsage = std::max(audit.peakUsage, static_cast<long double>(fraction));
            }
            for (int d = 0; d < 3; ++d)
                u[d] += slack[i] * correction[d];
            double const heat = internalEnergy(u);
            if (!(heat > 0))
                throw std::domain_error("momentum projection");
            if (extra) {
                stats.maxReserveSpecific = std::max(stats.maxReserveSpecific, u[E] / u[rho]);
                double const speed = dt * invWidth[0] *
                    ((std::abs(u[0]) + std::abs(u[1]) + std::abs(u[2])) / u[rho] +
                        3 * std::sqrt(gammaGas * gm * heat / u[rho]));
                stats.maxReserveCourant = std::max(stats.maxReserveCourant, speed);
            }
            audit.minThermal = std::min(audit.minThermal, heat);
            audit.minFraction = std::min(audit.minFraction, heat / u[E]);
        }
        stats.roundingEnergy += std::abs(residual);
    }
    void fe(State const &s, State &out, double dt) {
        if (!reference)
            return stage(s, out, dt);
        track(s);
        auto const saved = stats;
        try {
            stage(s, out, dt);
        } catch (InvalidPredictor const &) {
            // A rotating residual can drain a node which is still wet
            // in the model. Restart from the unchanged stage input.
            // Withdraw the subtraction on the whole mesh so every face
            // has a single flux, with a consistent gravitational work term.
            stats = saved;
            ++stats.fallbacks;
            auto const *model = reference;
            reference = nullptr;
            try {
                stage(s, out, dt);
            } catch (...) {
                reference = model;
                throw;
            }
            reference = model;
        }
    }
    void stage(State const &s, State &out, double dt) {
        ++stats.stages;
        out.time = s.time + dt;
        patches.clear();
        surface.clear();
        pending.clear();
        TransportBudget sum;
        // The offset rotating profile on this grid can have nonzero net
        // momentum. The centroid must follow the full physical momentum.
        if (reference && !moving.empty())
            for (int d = 0; d < 3; ++d)
                sum.dg[d] = dt * modelMomentum[d];
        out.u = s.u;
        out.escapedMass = s.escapedMass;
        out.escapedEnergy = s.escapedEnergy;
        Impulse boundary{}, torque{};
        // The destination potential is scratch until field(out). Resolve heat
        // debts before measuring FV donor capacity or limiting DG fluxes.
        HeatExchange predictorHeat(neighborHeat ? &out.phi : nullptr);
        for (int b = 0; b < m.cells; ++b)
            predictor(s, out, b, dt, boundary, torque, sum, predictorHeat);
        predictorHeat.settle(m, out.u, stats.transport, HeatPhase::predictor);
        settleRemainders(s, out, sum);
        for (auto &q : surface)
            collect(s, out, q, sum);
        for (auto const &p : patches)
            correct(s, out, p, dt, sum);
        if (transport != Transport::original) {
            for (int a = 0; a < 3; ++a)
                sum.missing[a] += sum.dg[a];
            transportMass(s, out, sum);
        }
        m.field(out);
        // The density limiter is done. Reuse its scratch space for the reserves.
        HeatExchange exchange(neighborHeat ? &predicted : nullptr);
        for (int base = 0; base < m.n; base += N) {
            WorkBudget budget;
            for (int j = 0; j < N; ++j) {
                int const i = base + j;
                auto &u = out.u[i];
                double const c = -0.5 * (u[rho] - s.u[i][rho]) * (out.phi[i] - s.phi[i]);
                if (policy != EnergyPolicy::original)
                    budget.propose(u, j, c, stats.work);
                else {
                    u[E] += c;
                    check(u, "gravity work");
                }
            }
            if (policy != EnergyPolicy::original)
                budget.finish(m, out.u, base, stats.work, HeatPhase::work, &exchange);
        }
        exchange.settle(m, out.u, stats.work, HeatPhase::work);
        for (int d = 0; d < 3; ++d) {
            out.escaped[d] = s.escaped[d] + boundary[d];
            out.escapedL[d] = s.escapedL[d] + torque[d];
        }
        if (conserveMomentum)
            project(s, out, boundary, torque, dt);
    }
    void mix(State const &a, State const &b, double t, State &out) {
        out.time = a.time + t * (b.time - a.time);
        out.escapedMass = a.escapedMass + t * (b.escapedMass - a.escapedMass);
        out.escapedEnergy = a.escapedEnergy + t * (b.escapedEnergy - a.escapedEnergy);
        HeatExchange exchange(neighborHeat ? &predicted : nullptr);
        for (int d = 0; d < 3; ++d) {
            out.escaped[d] = a.escaped[d] + t * (b.escaped[d] - a.escaped[d]);
            out.escapedL[d] = a.escapedL[d] + t * (b.escapedL[d] - a.escapedL[d]);
        }
        for (int base = 0; base < m.n; base += N) {
            WorkBudget budget;
            for (int j = 0; j < N; ++j) {
                int const i = base + j;
                // out may alias b at the fifth Euler stage.
                U const du = b.u[i] - a.u[i];
                double const dp = b.phi[i] - a.phi[i];
                out.u[i] = a.u[i] + t * du;
                double const c = 0.5 * t * (1 - t) * du[rho] * dp;
                if (policy != EnergyPolicy::original)
                    budget.propose(out.u[i], j, c, stats.mixing);
                else {
                    out.u[i][E] += c;
                    check(out.u[i], "RK mix");
                }
                out.phi[i] = a.phi[i] + t * dp;
                for (int d = 0; d < 3; ++d)
                    out.g[i][d] = a.g[i][d] + t * (b.g[i][d] - a.g[i][d]);
            }
            if (policy != EnergyPolicy::original)
                budget.finish(m, out.u, base, stats.mixing, HeatPhase::mixing, &exchange);
        }
        exchange.settle(m, out.u, stats.mixing, HeatPhase::mixing);
    }
    void advance(State &s, double dt, State &a, State &b, State &anchor, int level = 0) {
        Stats const saved = stats;
        try {
            fe(s, a, dt / 6);
            for (int j = 2; j <= 10; ++j) {
                fe(a, b, dt / 6);
                std::swap(a, b);
                if (j == 5) {
                    mix(s, a, 0.9, anchor);
                    mix(s, a, 0.4, a);
                }
            }
            mix(anchor, a, 0.6, b);
            std::swap(s, b);
        } catch (std::domain_error const &error) {
            if (level >= 8)
                throw;
            std::cerr << "subdividing step at depth " << level << " after " << error.what() << '\n';
            stats = saved;
            ++stats.retries;
            if (auto const *e = dynamic_cast<InsufficientHeat const *>(&error)) {
                ++stats.shortfalls;
                auto &audit = e->phase == HeatPhase::mixing ? stats.mixing :
                    e->phase == HeatPhase::work             ? stats.work :
                                                              stats.transport;
                ++audit.rejected;
            }
            advance(s, 0.5 * dt, a, b, anchor, level + 1);
            advance(s, 0.5 * dt, a, b, anchor, level + 1);
        }
    }
};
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
    globalOptions.dualEnergyPressureSwitch = 0;
    std::string const policy = argc >= 8 ? argv[7] : "positive";
    if (policy != "neighbor" && policy != "positive" && policy != "original" &&
        policy != "quadratic")
        throw std::invalid_argument("Invalid work policy");
    std::string const momentum = argc >= 9 ? argv[8] : "unprojected";
    if (momentum != "momentum" && momentum != "angular" && momentum != "unprojected")
        throw std::invalid_argument("Invalid momentum policy");
    std::string const transport = argc >= 10 ? argv[9] : "original";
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
           "peak_energy_balance,now_energy_balance\n";
    Metrics peak;
    for (int step = 1; step <= steps; ++step) {
        try {
            run.advance(
                s, std::min(dt, tdyn * (duration - double(step - 1) / count)), a, b, anchor);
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
                  << ',' << now.energyBalance << '\n';
    }
    return 0;
} catch (std::exception const &e) {
    std::cerr << e.what() << '\n';
    return 1;
}
