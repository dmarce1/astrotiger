// Equal-mass head-on collision. Brill–Lindquist data as in gr-qc/0604015
// IV.A, moving-puncture evolution with the FO-CCZ4 system (1707.09910).
#include <algorithm>
#include <array>
#include <cmath>
#include <iomanip>
#include <limits>
#include <ostream>
#include <stdexcept>
#include <vector>

#include "binary_puncture.hpp"

namespace fo_ccz4::binary {
namespace {

    using Vec = std::array<double, 3>;
    using Grid = std::vector<State>;
    constexpr double halfSeparation = 0.5;
    constexpr double mass = 0.5;
    constexpr int halo = 3;

    // Store alpha, W = psi^-2, alpha A_i and W P_i. All 58 components
    // evolve, including the independent first derivatives. A and P themselves
    // diverge at a puncture even when the rescaled gradients stay bounded.
    State data(Vec const &x) {
        double psi = 1;
        Vec d{};
        for (double center : {-halfSeparation, halfSeparation}) {
            Vec const dx{x[0] - center, x[1], x[2]};
            double const r2 = dx[0] * dx[0] + dx[1] * dx[1] + dx[2] * dx[2];
            if (!(r2 > 0 && std::isfinite(r2))) {
                throw std::domain_error("Invalid Brill-Lindquist radius");
            }
            double const term = mass / std::sqrt(r2);
            psi += 0.5 * term;
            for (int i = 0; i < 3; ++i)
                d[i] = std::fma(term / r2, dx[i], d[i]);
        }
        State v = minkowski();
        double const w = 1 / (psi * psi);
        v[logAlpha] = v[logPhi] = w;
        for (int i = 0; i < 3; ++i)
            v[A + i] = v[P + i] = (w / psi) * d[i];
        return v;
    }

    State unpack(State u) {
        for (int f : {A, P}) {
            int const q = f == A ? logAlpha : logPhi;
            if (!(u[q] > 0 && std::isfinite(u[q]))) {
                throw std::domain_error("Nonpositive binary lapse or conformal factor");
            }
            double const inv = 1 / u[q];
            for (int i = 0; i < 3; ++i)
                u[f + i] *= inv;
            u[q] = std::log(u[q]);
        }
        return u;
    }

    // Generate Cartesian parity factors once, counting all tensor indices.
    constexpr auto reflections = [] {
        std::array<State, 2> result{};
        for (int d = 0; d < 2; ++d) {
            auto &v = result[d];
            v.fill(1);
            auto sign = [d](int i) { return i == d ? -1 : 1; };
            for (int i = 0; i < 3; ++i) {
                for (int f : {beta, driver, gammaHat, A, P})
                    v[f + i] = sign(i);
                for (int j = 0; j < 3; ++j) {
                    int const s = sign(i) * sign(j);
                    v[B(i, j)] = v[metric(i, j)] = v[at(i, j)] = s;
                    for (int k = 0; k < 3; ++k)
                        v[D(k, i, j)] = s * sign(k);
                }
            }
        }
        return result;
    }();

    // Modified Cartoon method (gr-qc/0407110, arXiv:1603.00362).
    // At (x,rho,0), rho*d_z is the generator of rotations about x.
    // Cartesian components rotate on every index, including derivative indices.
    // Only terms with one or three z indices can have a nonzero z derivative.
    State transverse(State const &v, double invRho) {
        State z{};
        for (int f : {beta, driver, gammaHat, A, P})
            z[f + 2] = invRho * v[f + 1];
        for (int f : {0, firstPde}) {
            z[f + metric(0, 2)] = invRho * v[f + metric(0, 1)];
            z[f + metric(1, 2)] = invRho * (v[f + metric(1, 1)] - v[f + metric(2, 2)]);
        }
        z[B(0, 2)] = invRho * v[B(0, 1)];
        z[B(2, 0)] = invRho * v[B(1, 0)];
        z[B(1, 2)] = z[B(2, 1)] = invRho * (v[B(1, 1)] - v[B(2, 2)]);
        for (int k = 0; k < 3; ++k) {
            for (int i = 0; i < 3; ++i) {
                for (int j = i; j < 3; ++j) {
                    double a = 0;
                    if (k)
                        a += (k == 2 ? 1 : -1) * v[D(3 - k, i, j)];
                    if (i)
                        a += (i == 2 ? 1 : -1) * v[D(k, 3 - i, j)];
                    if (j)
                        a += (j == 2 ? 1 : -1) * v[D(k, i, 3 - j)];
                    z[D(k, i, j)] = invRho * a;
                }
            }
        }
        return z;
    }

    double ninth(double a) {
        double const a2 = a * a, a4 = a2 * a2;
        return a * (a4 * a4);
    }

    struct Mesh {
        int n, stride;
        double h, edge;
        std::vector<double> axis, jac;
        Parameters p = gauge();

        explicit Mesh(Run const &run)
          : n(run.width)
          , stride(n + 2 * halo)
          , h(3. / n)
          , edge(run.edge)
          , axis(n)
          , jac(n) {
            for (int i = 0; i < n; ++i) {
                double const q = (i + 0.5) / n;
                double const stretch = (edge - 3) * ninth(q);
                axis[i] = 3 * q + stretch;
                jac[i] = h + 9 * stretch / (i + 0.5);
            }
        }

        int id(int i, int j) const {
            return (j + halo) * stride + i + halo;
        }

        // The initial analytic exterior is fixed. No point or ghost on the
        // symmetry axis is sampled. Corner ghosts are unnecessary.
        void exterior(Grid &u) const {
            for (int i = n; i < n + halo; ++i) {
                double const q = (i + 0.5) / n;
                double const x = 3 * q + (edge - 3) * ninth(q);
                for (int j = 0; j < n; ++j) {
                    u[id(i, j)] = data({x, axis[j], 0});
                    u[id(j, i)] = data({axis[j], x, 0});
                }
            }
        }

        void reflect(Grid &u) const {
            for (int i = 0; i < halo; ++i) {
                for (int j = 0; j < n; ++j) {
                    for (int f = 0; f < 58; ++f) {
                        u[id(-1 - i, j)][f] = reflections[0][f] * u[id(i, j)][f];
                        u[id(j, -1 - i)][f] = reflections[1][f] * u[id(j, i)][f];
                    }
                }
            }
        }

        // Fourth-order central derivatives in logical coordinates and
        // sixth-derivative Kreiss-Oliger dissipation (2112.10567, Sec. 2.2.1).
        Gradient differentiate(State const *v, int i, int j, State *ko) const {
            Gradient du;
            for (int d = 0; d < 2; ++d) {
                int const s = d ? stride : 1;
                double const inv = 1 / jac[d ? j : i];
                double const scale = inv / 12, damping = (0.32 / 64) * inv;
                for (int f = 0; f < 58; ++f) {
                    du[d][f] = scale * (8 * (v[s][f] - v[-s][f]) - (v[2 * s][f] - v[-2 * s][f]));
                    if (ko) {
                        double const d6 = v[-3 * s][f] + v[3 * s][f] -
                            6 * (v[-2 * s][f] + v[2 * s][f]) + 15 * (v[-s][f] + v[s][f]) -
                            20 * (*v)[f];
                        (*ko)[f] = std::fma(damping, d6, (*ko)[f]);
                    }
                }
            }
            du[2] = transverse(*v, 1 / axis[j]);
            return du;
        }

        // Convert to derivatives of logarithmic variables. For the evolution
        // use the evolved gradient in the product rule, so that the lapse
        // Hessian's A_i A_j term cancels before it can source a singular mode.
        static void convert(State const &u, State const &v, Gradient &du) {
            for (int f : {A, P}) {
                int const q = f == A ? logAlpha : logPhi;
                double const inv = 1 / v[q];
                for (int k = 0; k < 3; ++k) {
                    du[k][q] *= inv;
                    for (int a = 0; a < 3; ++a) {
                        du[k][f + a] = std::fma(inv, du[k][f + a], -u[f + k] * u[f + a]);
                    }
                }
            }
        }

        State rate(State const *v, int i, int j) const {
            auto const u = unpack(*v);
            State extra{};
            auto du = differentiate(v, i, j, &extra);
            // Damping of first-order definition errors (1202.1038). Leave
            // the independently evolved variables untouched on the constraint
            // surface. Work with bounded gradients of alpha and W.
            constexpr double kappa = 2;
            for (int d = 0; d < 3; ++d) {
                extra[A + d] += kappa * (du[d][logAlpha] - (*v)[A + d]);
                extra[P + d] += kappa * (du[d][logPhi] - (*v)[P + d]);
                for (int k = 0; k < 3; ++k)
                    extra[B(d, k)] += kappa * (du[d][beta + k] - u[B(d, k)]);
                for (int f = 0; f < 6; ++f) {
                    int const q = D(d, 0, 0) + f;
                    extra[q] += kappa * (0.5 * du[d][f] - u[q]);
                }
            }
            convert(u, *v, du);
            auto r = rhs(u, du, p);
            for (int f : {A, P}) {
                int const q = f == A ? logAlpha : logPhi;
                for (int k = f; k < f + 3; ++k) {
                    r[k] = std::fma((*v)[q], r[k], (*v)[k] * r[q]);
                }
                r[q] *= (*v)[q];
            }
            for (int f = 0; f < 58; ++f)
                r[f] += extra[f];
            return r;
        }

        // Cubic interpolation of -beta^x at (X,0,0). Opposite puncture has
        // exactly the opposite velocity by reflection. See 1209.4085 II.A.
        double velocity(Grid const &u, double x) const {
            if (!(x >= 0 && x < axis[n - 2]))
                throw std::domain_error("Puncture track left domain");
            int const start = int(std::upper_bound(axis.begin(), axis.end(), x) - axis.begin()) - 2;
            double const b = axis[0] * axis[0] / (axis[1] * axis[1] - axis[0] * axis[0]);
            auto node = [&](int i) { return i < 0 ? -axis[-1 - i] : axis[i]; };
            double value = 0;
            for (int i = start; i < start + 4; ++i) {
                double w = 1;
                for (int j = start; j < start + 4; ++j) {
                    if (i != j)
                        w *= (x - node(j)) / (node(i) - node(j));
                }
                double const near = u[id(i, 0)][beta], far = u[id(i, 1)][beta];
                value -= w * std::fma(b, near - far, near);
            }
            return value;
        }

        // Coordinate-volume RMS on the same physical shell for every mesh.
        // The azimuthal factor and x-reflection cancel in the normalized integral.
        Diagnostics measure(Grid const &u, double x, double t, std::size_t step) const {
            Diagnostics a{
                t, 2 * x, std::numeric_limits<double>::max(), std::numeric_limits<double>::max()};
            a.steps = step;
            double volume = 0;
            auto square = [](double v) { return v * v; };
            for (int j = 0; j < n; ++j) {
                for (int i = 0; i < n; ++i) {
                    auto const &v = u[id(i, j)];
                    a.minLapse = std::min(a.minLapse, v[logAlpha]);
                    a.minPhi = std::min(a.minPhi, v[logPhi]);
                    a.maxK = std::max(a.maxK, std::abs(v[K]));
                    a.maxTheta = std::max(a.maxTheta, std::abs(v[theta]));
                    double const r2 = square(axis[i]) + square(axis[j]);
                    if (r2 < 2.25 || r2 > 9)
                        continue;
                    double const w = axis[j] * jac[i] * jac[j];
                    volume += w;
                    auto du = differentiate(&v, i, j, nullptr);
                    auto const state = unpack(v);
                    // Differentiate the measured fields without substituting
                    // the first-order constraints for numerical derivatives.
                    double error = 0;
                    for (int d = 0; d < 3; ++d) {
                        for (int f : {A, P}) {
                            int const q = f == A ? logAlpha : logPhi;
                            du[d][q] /= v[q];
                            error += square(du[d][q] - state[f + d]);
                            for (int k = 0; k < 3; ++k) {
                                du[d][f + k] = du[d][f + k] / v[q] - state[f + k] * du[d][q];
                            }
                        }
                        for (int k = 0; k < 3; ++k)
                            error += square(du[d][beta + k] - v[B(d, k)]);
                        for (int k = 0; k < 6; ++k)
                            error += square(0.5 * du[d][k] - v[D(d, 0, 0) + k]);
                    }
                    auto const c = constraints(state, du);
                    a.hamiltonian = std::fma(w, square(c.hamiltonian), a.hamiltonian);
                    for (double m : c.momentum)
                        a.momentum = std::fma(w, square(m), a.momentum);
                    a.reduction = std::fma(w, error, a.reduction);
                }
            }
#ifndef NDEBUG
            if (!(volume > 0 && std::isfinite(a.hamiltonian + a.momentum + a.reduction + x))) {
                throw std::domain_error("Invalid binary constraint norm");
            }
#endif
            a.hamiltonian = std::sqrt(a.hamiltonian / volume);
            a.momentum = std::sqrt(a.momentum / volume);
            a.reduction = std::sqrt(a.reduction / volume);
            return a;
        }
    };

}    // namespace

State initial(std::array<double, 3> const &x) {
    return unpack(data(x));
}

Parameters gauge() {
    Parameters p;
    p.harmonic = p.frozenShift = false;
    p.f = 0.75;
    p.eta = 1;
    p.k3 = 0.5;
    return p;
}

Diagnostics evolve(Run const &run) {
    if (run.width < 16 || run.width > 4096 || !(run.edge >= 8 && run.edge <= 64) ||
        !(run.endTime >= 0 && std::isfinite(run.endTime)) || !(run.cfl > 0 && run.cfl <= .4) ||
        run.interval < 0) {
        throw std::invalid_argument("Invalid head-on grid, time, step or output interval");
    }
    Mesh const m(run);
    Grid u(m.stride * m.stride), y(u.size()), z(u.size());
    for (auto *field : {&u, &y, &z})
        m.exterior(*field);
    for (int j = 0; j < m.n; ++j) {
        for (int i = 0; i < m.n; ++i)
            u[m.id(i, j)] = data({m.axis[i], m.axis[j], 0});
    }
    m.reflect(u);
    double x = halfSeparation, t = 0;
    std::size_t step = 0;
    Diagnostics result{};
    if (run.history) {
        *run.history << "step,t,separation,min_lapse,min_phi,max_abs_K,max_abs_theta,"
                        "hamiltonian_rms,momentum_rms,reduction_rms\n";
    }
    auto record = [&] {
#ifdef NDEBUG
        // Only the final diagnostics are returned when there is no output.
        if (t < run.endTime && !run.history && !run.observe)
            return;
#endif
        result = m.measure(u, x, t, step);
        if (run.history) {
            auto &s = *run.history;
            auto const prec = s.precision();
            s << std::setprecision(17) << step << ',' << t << ',' << result.separation << ','
              << result.minLapse << ',' << result.minPhi << ',' << result.maxK << ','
              << result.maxTheta << ',' << result.hamiltonian << ',' << result.momentum << ','
              << result.reduction << '\n';
            s.precision(prec);
            if (!s)
                throw std::runtime_error("Failed head-on history write");
        }
        if (run.observe) {
            // Reuse idle stage storage for physical samples.
            for (int j = 0; j < m.n; ++j) {
                for (int i = 0; i < m.n; ++i)
                    y[j * m.n + i] = unpack(u[m.id(i, j)]);
            }
            run.observe(
                {result, m.axis, {y.data(), std::size_t(m.n * m.n)}, m.h, m.edge}, run.context);
            m.exterior(y);
        }
    };
    record();
    // Divide the requested time into equal steps. Matched grids can
    // therefore sample the same physical times without dense output.
    // Do not take an extra step solely from rounding a nominally integral CFL ratio.
    double const ratio = run.endTime / (m.h * run.cfl);
    double const count = run.endTime == 0 ? 0 : std::max(1., std::ceil(std::nextafter(ratio, 0.)));
    if (!std::isfinite(ratio) || count > std::numeric_limits<int>::max())
        throw std::invalid_argument("Too many binary steps");
    auto const steps = std::size_t(count);
    if (!steps)
        return result;
    double const dt = run.endTime / steps;
    if (!(dt > 0))
        throw std::invalid_argument("Underflow in binary timestep");
    while (step < steps) {
        auto stage = [&](Grid const &src, Grid &dst, double weight, double position) {
            double const next = std::lerp(x, position + dt * m.velocity(src, position), weight);
            for (int j = 0; j < m.n; ++j) {
                for (int i = 0; i < m.n; ++i) {
                    int const at = m.id(i, j);
                    auto const r = m.rate(&src[at], i, j);
                    auto &v = dst[at];
                    for (int f = 0; f < 58; ++f) {
                        double const predictor = std::fma(dt, r[f], src[at][f]);
                        v[f] = std::fma(weight, predictor - u[at][f], u[at][f]);
                    }
                    project(v);
                    if (!(v[logAlpha] > 0 && v[logPhi] > 0)) {
                        throw std::domain_error("Invalid FO-CCZ4 head-on state");
                    }
#ifndef NDEBUG
                    if (!std::all_of(v.begin(), v.end(), [](double a) { return std::isfinite(a); })) {
                        throw std::domain_error("Nonfinite FO-CCZ4 head-on state");
                    }
#endif
                }
            }
            m.reflect(dst);
            return next;
        };
        double const x1 = stage(u, y, 1, x);
        double const x2 = stage(y, z, .25, x1);
        x = stage(z, u, 2. / 3, x2);
        ++step;
        t = step == steps ? run.endTime : step * dt;
        if (step == steps || (run.interval && step % run.interval == 0))
            record();
    }
    return result;
}

}    // namespace fo_ccz4::binary
