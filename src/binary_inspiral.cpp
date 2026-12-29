// Equal-mass nonspinning Bowen–York binary. The head-on solver uses axial
// symmetry. Here only a pi rotation about z and reflection in z are available.
#include <algorithm>
#include <array>
#include <cmath>
#include <iomanip>
#include <limits>
#include <numbers>
#include <ostream>
#include <stdexcept>
#include <string>
#include <vector>

#include "binary_inspiral.hpp"
#include "bowen_york.hpp"

namespace fo_ccz4::inspiral {
namespace {
    using Grid = std::vector<State>;
    using Index = std::array<int, 3>;
    using Track = std::array<double, 2>;
    constexpr int pad = 3;
    constexpr double square(double x) {
        return x * x;
    }

    // Store alpha, W, alpha A_i and W P_i instead of logarithms and singular
    // gradients. The auxiliary fields have their own evolution equations.
    State unpack(State u) {
        for (int f : {A, P}) {
            int const q = f == A ? logAlpha : logPhi;
            double const inv = 1 / u[q];
            for (int j = 0; j < 3; ++j)
                u[f + j] *= inv;
            u[q] = std::log(u[q]);
        }
        return u;
    }

    constexpr State signs(Index s) {
        State v{};
        v.fill(1);
        for (int i = 0; i < 3; ++i) {
            for (int f : {beta, gammaHat, driver, A, P})
                v[f + i] = s[i];
            for (int j = 0; j < 3; ++j) {
                int const pair = s[i] * s[j];
                v[B(i, j)] = v[metric(i, j)] = v[at(i, j)] = pair;
                for (int k = 0; k < 3; ++k)
                    v[D(k, i, j)] = pair * s[k];
            }
        }
        return v;
    }

    struct Mesh {
        int n;
        double h, edge;
        Index stride;
        std::vector<double> axis, jac;

        explicit Mesh(Run const& r)
          : n(r.n)
          , h(r.centralSpan / n)
          , edge(r.edge)
          , stride{1, 2 * (n + pad), 2 * (n + pad) * (n + 2 * pad)}
          , axis(n)
          , jac(n) {
            for (int i = 0; i < n; ++i) {
                double const a = i + .5, q = a / n;
                double const tail = (edge - r.centralSpan) * q * square(square(square(q)));
                axis[i] = h * a + tail;
                jac[i] = h + 9 * tail / a;
            }
        }
        int id(int i, int j, int k) const {
            return i + n + pad + stride[1] * (j + pad) + stride[2] * (k + pad);
        }
        static int positive(int i) {
            return i < 0 ? -i - 1 : i;
        }
        double x(int i) const {
            return i < 0 ? -axis[-i - 1] : axis[i];
        }
        Grid blank() const {
            return Grid(stride[2] * (n + 2 * pad));
        }

        // No mixed second derivatives. Only face ghosts enter the FO stencils.
        void reflect(Grid& v) const {
            constexpr auto rot = signs({-1, -1, 1}), equator = signs({1, 1, -1});
            for (int k = 0; k < n; ++k)
                for (int j = 0; j < pad; ++j)
                    for (int i = -n; i < n; ++i) {
                        auto &a = v[id(i, -1 - j, k)], &b = v[id(i, k, -1 - j)];
                        auto const &ra = v[id(-1 - i, j, k)], &rb = v[id(i, k, j)];
                        for (int f = 0; f < 58; ++f) {
                            a[f] = rot[f] * ra[f];
                            b[f] = equator[f] * rb[f];
                        }
                    }
        }

        // Frozen nearest initial exterior, as in the reference movie experiment.
        void exteriorFrom(Grid const& src, Grid& v, bool initial = false) const {
            for (int k = 0; k < n; ++k)
                for (int j = 0; j < n; ++j)
                    for (int d = 0; d < pad; ++d) {
                        v[id(-n - 1 - d, j, k)] = src[id(initial ? -n : -n - 1, j, k)];
                        v[id(n + d, j, k)] = src[id(initial ? n - 1 : n, j, k)];
                        for (int i : {j, -j - 1}) {
                            v[id(i, n + d, k)] = src[id(i, initial ? n - 1 : n, k)];
                            v[id(i, k, n + d)] = src[id(i, k, initial ? n - 1 : n)];
                        }
                    }
        }
        void initialize(Grid& v, Run const& r, Diagnostics& diag) const {
            BowenYork const data(n, h, edge, r.halfSeparation, r.mass, r.momentum);
            diag.adm = data.adm;
            diag.sweeps = data.sweeps;
            diag.residual = data.residual;
            for (int k = 0; k < n; ++k)
                for (int j = 0; j < n; ++j)
                    for (int i = -n; i < n; ++i) {
                        auto const [w, a] = data.initial(i, j, k);
                        auto& u = v[id(i, j, k)];
                        u = minkowski();
                        u[logAlpha] = u[logPhi] = w;
                        std::copy(a.begin(), a.end(), u.begin() + firstPde);
                        project(u);
                    }
            reflect(v);
            exteriorFrom(v, v, true);
            // Set definition constraints once, using exactly the evolution stencil.
            for (int k = 0; k < n; ++k)
                for (int j = 0; j < n; ++j)
                    for (int i = -n; i < n; ++i) {
                        Index const pos{positive(i), j, k};
                        auto* c = &v[id(i, j, k)];
                        for (int d = 0; d < 3; ++d) {
                            int const s = stride[d];
                            c[0][A + d] = c[0][P + d] =
                                (8 * (c[s][logPhi] - c[-s][logPhi]) -
                                    (c[2 * s][logPhi] - c[-2 * s][logPhi])) *
                                (1. / jac[pos[d]] / 12);
                        }
                    }
            reflect(v);
            exteriorFrom(v, v, true);
        }

        // Cubic interpolation at the puncture, using even z parity of beta^x,y.
        Track velocity(Grid const& v, Track const& p) const {
            int start[2]{};
            double w[2][4]{};
            for (int d = 0; d < 2; ++d) {
                int a = -n + 2;
                while (a < n - 1 && x(a) < p[d])
                    ++a;
                if (a >= n - 1 || !(x(a - 1) <= p[d]))
                    throw std::domain_error("Puncture left mesh");
                start[d] = a - 2;
                for (int i = 0; i < 4; ++i) {
                    w[d][i] = 1;
                    for (int j = 0; j < 4; ++j)
                        if (j != i)
                            w[d][i] *= (p[d] - x(a - 2 + j)) / (x(a - 2 + i) - x(a - 2 + j));
                }
            }
            Track speed{};
            double const b = square(x(0)) / (square(x(1)) - square(x(0)));
            for (int j = 0; j < 4; ++j)
                for (int i = 0; i < 4; ++i) {
                    int const y = start[1] + j, a = start[0] + i;
                    int const idx = id(y < 0 ? -1 - a : a, positive(y), 0);
                    double const weight = (y < 0 ? 1 : -1) * w[0][i] * w[1][j];
                    for (int d = 0; d < 2; ++d) {
                        double const l = v[idx][beta + d], r = v[idx + stride[2]][beta + d];
                        speed[d] = std::fma(weight, std::fma(b, l - r, l), speed[d]);
                    }
                }
            return speed;
        }

        // Fourth-order Cartesian differences on the logical map. The biased
        // shift correction is the difference between two fourth-order stencils.
        // It is applied to the bounded variables, as is sixth-derivative KO.
        template <bool evolution>
        Gradient gradient(State const* v, Index pos, State& extra) const {
            Gradient g;
            for (int d = 0; d < 3; ++d) {
                int const s = stride[d];
                double const inv = 1 / jac[pos[d]], scale = inv / 12;
                double const speed = (*v)[beta + d], adv = std::abs(speed) * scale;
                double const ko = (.32 / 64) * inv;
                for (int f = 0; f < 58; ++f) {
                    double const l = v[-s][f], l2 = v[-2 * s][f], r = v[s][f], r2 = v[2 * s][f];
                    g[d][f] = scale * (8 * (r - l) - (r2 - l2));
                    if constexpr (evolution) {
                        double const l3 = v[-3 * s][f], r3 = v[3 * s][f], c = (*v)[f];
                        double const diff = (r3 + l3) - 6 * (r2 + l2) + 15 * (r + l) - 20 * c;
                        double const bias = speed >= 0 ? (r3 - l2) + 5 * (l - r2) + 10 * (r - c) :
                                                         (l3 - r2) + 5 * (r - l2) + 10 * (l - c);
                        extra[f] = std::fma(ko, diff, std::fma(adv, bias, extra[f]));
                    }
                }
            }
            return g;
        }

        // Product rule with the independently evolved gradients in the RHS
        // (cancels the singular squared log-gradient). In diagnostics use
        // actual mesh differences, retaining all definition errors.
        static double convert(State const& v, State const& u, Gradient& du, State* extra) {
            double error = 0;
            auto add = [&](int q, double diff) {
                if (extra)
                    (*extra)[q] += 2 * diff;
                else
                    error = std::fma(diff, diff, error);
            };
            for (int d = 0; d < 3; ++d) {
                for (int f : {A, P}) {
                    int const q = f == A ? logAlpha : logPhi;
                    double const inv = 1 / v[q];
                    add(f + d, (du[d][q] - v[f + d]) * (extra ? 1 : inv));
                    du[d][q] *= inv;
                    double const g = extra ? u[f + d] : du[d][q];
                    for (int i = f; i < f + 3; ++i)
                        du[d][i] = std::fma(inv, du[d][i], -g * u[i]);
                }
                for (int i = 0; i < 3; ++i)
                    add(B(d, i), du[d][beta + i] - u[B(d, i)]);
                for (int f = 0; f < 6; ++f) {
                    int const q = D(d, 0, 0) + f;
                    add(q, .5 * du[d][f] - u[q]);
                }
            }
            return error;
        }

        State rate(State const* v, Index pos) const {
            State extra{};
            auto du = gradient<true>(v, pos, extra);
            auto const u = unpack(*v);
            convert(*v, u, du, &extra);
            Parameters p;
            p.harmonic = p.frozenShift = false;
            p.f = .75;
            p.k1 = .1 / (*v)[logAlpha];    // covariant damping, Alic et al. 1307.7391 Eq. 27
            auto r = rhs(u, du, p);
            for (int f : {A, P}) {
                int const q = f == A ? logAlpha : logPhi;
                for (int j = f; j < f + 3; ++j)
                    r[j] = std::fma((*v)[q], r[j], (*v)[j] * r[q]);
                r[q] *= (*v)[q];
            }
            for (int f = 0; f < 58; ++f)
                r[f] += extra[f];
            return r;
        }

        // Serial volume-weighted norms on a fixed exterior shell. Do not
        // infer global convergence from these. Theta is monitored everywhere.
        void measure(Grid const& v, Diagnostics& a) const {
            double volume = 0;
            a.minLapse = a.minPhi = std::numeric_limits<double>::max();
            a.hamiltonian = a.momentum = a.reduction = a.maxTheta = 0;
            for (int k = 0; k < n; ++k)
                for (int j = 0; j < n; ++j)
                    for (int i = -n; i < n; ++i) {
                        auto const& c = v[id(i, j, k)];
                        a.minLapse = std::min(a.minLapse, c[logAlpha]);
                        a.minPhi = std::min(a.minPhi, c[logPhi]);
                        a.maxTheta = std::max(a.maxTheta, std::abs(c[theta]));
                        double const r2 = square(x(i)) + square(x(j)) + square(x(k));
                        if (r2 < 2.25 || r2 > 9)
                            continue;
                        double const w = jac[positive(i)] * jac[j] * jac[k];
                        volume += w;
                        State unused;
                        auto du = gradient<false>(&c, {positive(i), j, k}, unused);
                        auto const u = unpack(c);
                        double const error = convert(c, u, du, nullptr);
                        auto const con = constraints(u, du);
                        a.hamiltonian = std::fma(w, square(con.hamiltonian), a.hamiltonian);
                        for (double m : con.momentum)
                            a.momentum = std::fma(w, square(m), a.momentum);
                        a.reduction = std::fma(w, error, a.reduction);
                    }
#ifndef NDEBUG
            if (!(volume > 0 &&
                    std::isfinite(
                        volume + a.hamiltonian + a.momentum + a.reduction + a.x + a.y + a.turns)))
                throw std::runtime_error("Invalid orbital diagnostics");
#endif
            a.hamiltonian = std::sqrt(a.hamiltonian / volume);
            a.momentum = std::sqrt(a.momentum / volume);
            a.reduction = std::sqrt(a.reduction / volume);
        }
    };
}    // namespace

Diagnostics evolve(Run const& r) {
    if (r.n < 12 || r.n > 128 ||
        !(r.centralSpan >= 2 && r.centralSpan <= 16 && r.edge >= r.centralSpan && r.edge >= 8 &&
            r.edge <= 256 && r.mass > 0 && r.mass <= r.edge && r.halfSeparation > 0 &&
            r.halfSeparation < r.edge && r.momentum > 0 && r.momentum <= r.edge && r.endTime >= 0 &&
            r.cfl > 0 && r.cfl <= .4) ||
        r.interval < 0)
        throw std::invalid_argument("Invalid inspiral parameters");
    Mesh const m(r);
    double const ratio = r.endTime / (r.cfl * m.h);
    if (!(ratio <= std::numeric_limits<int>::max() - 1))
        throw std::invalid_argument("Invalid inspiral step count");
    int const steps = r.endTime == 0 ? 0 : std::max(1, int(std::ceil(std::nextafter(ratio, 0.))));
    double const dt = steps ? r.endTime / steps : 0;
    if (steps && !(dt > 0))
        throw std::invalid_argument("Invalid inspiral time step");
    Grid v = m.blank();
    Diagnostics a;
    m.initialize(v, r, a);
    Grid y = steps || r.observe ? m.blank() : Grid{}, z;
    Track track{r.halfSeparation, 0};
    if (r.history)
        *r.history << "step,t,x,y,separation,turns,min_lapse,min_phi,max_abs_theta,"
                      "hamiltonian_rms,momentum_rms,reduction_rms,adm,elliptic_residual,sweeps\n";
    auto record = [&](int step) {
#ifdef NDEBUG
        // Only the final diagnostics are returned when there is no output.
        if (step != steps && !r.history && !r.observe)
            return;
#endif
        a.step = step;
        a.t = step == steps ? r.endTime : step * dt;
        a.x = track[0];
        a.y = track[1];
        m.measure(v, a);
        if (r.history) {
            auto& s = *r.history;
            auto const prec = s.precision();
            s << std::setprecision(17) << step << ',' << a.t << ',' << a.x << ',' << a.y << ','
              << 2 * std::hypot(a.x, a.y) << ',' << a.turns << ',' << a.minLapse << ',' << a.minPhi
              << ',' << a.maxTheta << ',' << a.hamiltonian << ',' << a.momentum << ','
              << a.reduction << ',' << a.adm << ',' << a.residual << ',' << a.sweeps << std::endl;
            s.precision(prec);
            if (!s)
                throw std::runtime_error("Inspiral history write failed");
        }
        if (r.observe) {
            // Pack into idle stage storage. Restore the fixed exterior before reuse.
            std::size_t count = 0;
            for (int k = 0; k < m.n; ++k)
                for (int j = 0; j < m.n; ++j)
                    for (int i = -m.n; i < m.n; ++i)
                        y[count++] = unpack(v[m.id(i, j, k)]);
            r.observe({a, m.n, m.h, m.edge, {y.data(), count}}, r.context);
            if (step > 0 && step < steps)
                m.exteriorFrom(v, y);
        }
    };
    record(0);
    if (!steps)
        return a;
    m.exteriorFrom(v, y);
    z = m.blank();
    m.exteriorFrom(v, z);
    for (int step = 1; step <= steps; ++step) {
        auto stage = [&](Grid const& src, Grid& dst, Track position, double weight) {
            auto const vel = m.velocity(src, position);
            for (int d = 0; d < 2; ++d)
                position[d] = std::lerp(track[d], std::fma(dt, vel[d], position[d]), weight);
            int failed = 0;
#ifdef _OPENMP
#pragma omp parallel for schedule(static) reduction(| : failed)
#endif
            for (int k = 0; k < m.n; ++k)
                for (int j = 0; j < m.n; ++j)
                    for (int i = -m.n; i < m.n; ++i)
                        try {
                            int const idx = m.id(i, j, k);
                            auto const rate = m.rate(&src[idx], {Mesh::positive(i), j, k});
                            auto& c = dst[idx];
                            for (int f = 0; f < 58; ++f) {
                                double const predicted = std::fma(dt, rate[f], src[idx][f]);
                                c[f] = std::fma(weight, predicted - v[idx][f], v[idx][f]);
                            }
                            project(c);
                            if (!(c[logAlpha] > 0 && c[logPhi] > 0))
                                failed = 1;
#ifndef NDEBUG
                            if (!std::all_of(c.begin(), c.end(),
                                    [](double val) { return std::isfinite(val); }))
                                failed = 1;
#endif
                        } catch (std::exception const&) {
                            failed = 1;
                        }
            if (failed)
                throw std::domain_error(
                    "Invalid FO-CCZ4 inspiral stage at step " + std::to_string(step));
            m.reflect(dst);
            return position;
        };
        auto const p1 = stage(v, y, track, 1.);
        auto const p2 = stage(y, z, p1, .25);
        auto const next = stage(z, v, p2, 2. / 3);
        // Unwrap at every step, independently of diagnostic cadence.
        a.turns += std::atan2(track[0] * next[1] - track[1] * next[0],
                       track[0] * next[0] + track[1] * next[1]) /
            (2 * std::numbers::pi);
        track = next;
        if (step == steps || (r.interval && step % r.interval == 0))
            record(step);
    }
    return a;
}

void writeSnapshot(std::ostream& out, Frame const& f) {
    if (f.n < 1 || f.n > 128 || f.fields.size() != std::size_t(2 * f.n * f.n * f.n))
        throw std::invalid_argument("Invalid inspiral snapshot shape");
    auto const& d = f.diagnostics;
    double const meta[]{double(f.n), double(-f.n), f.h, f.edge, d.t, d.x, d.y};
    out.write(reinterpret_cast<char const*>(meta), sizeof meta);
    for (auto const& u : f.fields) {
        float data[15]{float(std::exp(u[logPhi])), float(u[K])};
        for (int i = 0; i < 6; ++i) {
            data[2 + i] = float(u[i]);
            data[8 + i] = float(u[firstPde + i]);
        }
        data[14] = float(std::exp(u[logAlpha]));
        out.write(reinterpret_cast<char const*>(data), sizeof data);
    }
    if (!out)
        throw std::runtime_error("Inspiral snapshot write failed");
}

}    // namespace fo_ccz4::inspiral
