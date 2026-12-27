#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <iomanip>
#include <limits>
#include <ostream>
#include <stdexcept>
#include <vector>

#include "dg/dg_nodal.hpp"
#include "dg/dg_sweep.hpp"
#include "fo_ccz4_speed.hpp"
#include "fo_ccz4_subcell.hpp"
#include "schwarzschild_puncture.hpp"

namespace fo_ccz4::puncture {

// Time-symmetric isotropic Schwarzschild data with precollapsed lapse.
// Baumgarte et al. (arXiv:1211.6632), Eqs. (37)-(38). Both alpha and
// phi are psi^-2. A_i and P_i are gradients of their logarithms.
State initial(Position const &x) {
    double const r2 = x[0] * x[0] + x[1] * x[1] + x[2] * x[2];
    if (!(r2 > 0 && std::isfinite(r2))) {
        throw std::domain_error("Invalid Schwarzschild puncture radius");
    }
    double const r = std::sqrt(r2);
    State u = minkowski();
    u[logPhi] = u[logAlpha] = -2 * std::log1p(0.5 / r);
    double const scale = 2 / (r2 * (1 + 2 * r));
    for (int d = 0; d < 3; ++d) {
        u[A + d] = u[P + d] = x[d] * scale;
    }
    return u;
}

Parameters gauge() {
    Parameters p{};
    p.harmonic = false;
    p.frozenShift = false;
    p.advectShift = true;
    p.k1 = 0.1;
    p.k2 = 0;
    p.k3 = 0.5;
    p.eta = 0;
    p.f = 0.75;
    p.mu = 0.2;
    p.e = 1;
    return p;
}

namespace {

using subcell::centers;
using subcell::dg;
using subcell::fd;
using subcell::strides;
using subcell::transfer;
using Fields = std::vector<State>;
using Index = std::array<int, 3>;
using Space = DgNodal<double, 1, dg, Quadrature::gaussLobatto>;
using Spatial = dg_detail::NodalMatrices<dg, Quadrature::gaussLobatto>;

constexpr auto lobatto = [] {
    std::array<double, dg> x{};
    for (int i = 0; i < dg; ++i) {
        x[i] = 0.5 * (1 + Space::nodes[i]);
    }
    return x;
}();

constexpr int offset(Index const &i, Index const &stride) {
    return i[0] * stride[0] + i[1] * stride[1] + i[2] * stride[2];
}

struct Element {
    Index index;
    int n;
    std::size_t base;
};

template <class F>
void eachNode(Element const &element, F const &visit) {
    auto at = element.base;
    for (int i = 0; i < element.n; ++i) {
        for (int j = 0; j < element.n; ++j) {
            for (int k = 0; k < element.n; ++k) {
                visit(Index{i, j, k}, at++);
            }
        }
    }
}

// For each element keep direct views into like neighbors. Only the mixed
// faces require scratch space. No persistent DG copy of the limited cells.
struct Face {
    State const *data{};
    bool mixed{};
};

using Faces = std::array<std::array<Face, 2>, 3>;

struct Mesh {
    int cells;
    double h;
    std::vector<Element> elements;
    std::size_t count{}, limited{};
    Fields buffer;

    Mesh(int width, double length) : cells(width), h(length / width) {
        // The central half of each axis contains an even number of elements.
        // The puncture is exactly on a shared corner, never a subcell point.
        auto inside = [width](int i) { return i >= width / 4 && i < 3 * width / 4; };
        for (int i = 0; i < cells; ++i) {
            for (int j = 0; j < cells; ++j) {
                for (int k = 0; k < cells; ++k) {
                    bool const core = inside(i) && inside(j) && inside(k);
                    int const n = core ? fd : dg;
                    elements.push_back({{i, j, k}, n, count});
                    count += n * n * n;
                    limited += core;
                }
            }
        }
        // At most one unlike neighbor per coordinate and two work planes.
        buffer.resize((3 * 2 + 2) * fd * fd);
    }

    Position position(Element const &e, Index const &i) const {
        Position x{};
        for (int d = 0; d < 3; ++d) {
            double const xi = e.n == fd ? centers[i[d]] : lobatto[i[d]];
            x[d] = h * ((e.index[d] - cells / 2) + xi);
        }
        return x;
    }

    Faces neighbors(Element const &e, Fields const &u) {
        Faces faces{};
        auto *work = buffer.data() + 6 * fd * fd;
        for (int d = 0; d < 3; ++d) {
            for (int side : {-1, 1}) {
                Index adj = e.index;
                adj[d] += side;
                if (adj[d] < 0 || adj[d] == cells) {
                    continue;
                }
                auto const &other = elements[offset(adj, strides(cells))];
                auto const *from = u.data() + other.base;
                auto &face = faces[d][side > 0];
                if (e.n == other.n) {
                    face.data = from;
                    continue;
                }
                auto *to = buffer.data() + d * 2 * fd * fd;
                if (e.n == fd) {
                    transfer(to, work, from, d, side, lobatto, centers);
                } else {
                    transfer(to, work, from, d, side, centers, lobatto);
                }
                face = {to, true};
            }
        }
        return faces;
    }
};

// Like neighbors share tangential indices. A mixed face is already
// interpolated into the receiving element's tangential order.
template <int N>
State const &across(Faces const &faces, Index const &i, int d, int q) {
    auto const &face = faces[d][q >= N];
    if (face.mixed) {
        int const layer = q < 0 ? -1 - q : q - N;
        return face.data[(layer * N + i[(d + 1) % 3]) * N + i[(d + 2) % 3]];
    }
    Index j = i;
    j[d] = q < 0 ? N + q : q - N;
    return face.data[offset(j, strides(N))];
}

// WENO3 finite differences for the reduced hyperbolic block. The
// Hamilton-Jacobi local Lax-Friedrichs operator is
//     S(u) - sum_d B_d(u) (D- + D+)/2 + sum_d lambda_d (D+ - D-)/2.
// The first two terms are evaluated together by the existing vacuum RHS.
// The eleven local ODEs get no artificial diffusion.
void limited(State const *u, Index const &i, Faces const &faces, double invH,
    Gradient &du, State *penalty, Parameters const &p) {
    auto const speeds = penalty ? detail::signalSpeeds(*u, p) : std::array<double, 3>{};
    for (int d = 0; d < 3; ++d) {
        auto neighbor = [&](int delta) -> State const & {
            int const q = i[d] + delta;
            return q >= 0 && q < fd ? u[delta * strides(fd)[d]] : across<fd>(faces, i, d, q);
        };
        auto const &ll = neighbor(-2), &l = neighbor(-1);
        auto const &r = neighbor(1), &rr = neighbor(2);
        double const speed = speeds[d];
        double const invDx = invH * fd;
        auto ordinary = [&](int start, int end) {
            for (int f = start; f < end; ++f) {
                auto const w = subcell::weno(ll[f], l[f], (*u)[f], r[f], rr[f], invDx);
                du[d][f] = 0.5 * (w.minus + w.plus);
                if (penalty) {
                    (*penalty)[f] += 0.5 * speed * (w.plus - w.minus);
                }
            }
        };
        ordinary(penalty ? firstPde : logAlpha, A);
        ordinary(B(0, 0), P);
        // A_i and P_i grow like 1/r initially. Reconstruct the bounded
        // gradients of alpha and phi, then use the first-order identities
        // d_k A_i = d_k(alpha A_i)/alpha - A_i A_k (and likewise for P).
        // The common product term cancels in the LF jump. The evolved
        // fields remain the standard FO-CCZ4 variables everywhere.
        for (int first : {A, P}) {
            int const q = first == A ? logAlpha : logPhi;
            double const sll = std::exp(ll[q] - (*u)[q]), sl = std::exp(l[q] - (*u)[q]);
            double const sr = std::exp(r[q] - (*u)[q]), srr = std::exp(rr[q] - (*u)[q]);
            for (int f = first; f < first + 3; ++f) {
                auto const w = subcell::weno(sll * ll[f], sl * l[f], (*u)[f], sr * r[f],
                    srr * rr[f], invDx);
                du[d][f] = 0.5 * (w.minus + w.plus) - (*u)[f] * (*u)[first + d];
                if (penalty) {
                    (*penalty)[f] += 0.5 * speed * (w.plus - w.minus);
                }
            }
        }
    }
}

void smooth(State const *u, Index const &i, Faces const &faces, double invH,
    Gradient &du, State *penalty, Parameters const &p, Mesh const &mesh, Element const &e) {
    for (int d = 0; d < 3; ++d) {
        int const q = i[d];
        auto const &row = dg_detail::coefficients<double, Spatial::strong>[q];
        for (int j = 0; j < dg; ++j) {
            if (j == q) {
                continue;
            }
            auto const &other = u[(j - q) * strides(dg)[d]];
            double const scale = 2 * invH * row[j];
            for (std::size_t f = penalty ? firstPde : logAlpha; f < u->size(); ++f) {
                du[d][f] += scale * (other[f] - (*u)[f]);
            }
        }
        if (!penalty || (q != 0 && q != dg - 1)) {
            continue;
        }
        bool const high = q == dg - 1;
        // Fixed initial exterior traces at the six outer faces. No
        // prescribed values at or inside the black hole.
        State boundary;
        auto const *outside = faces[d][high].data;
        if (!outside) {
            boundary = initial(mesh.position(e, i));
        }
        auto const &other = outside ? across<dg>(faces, i, d, high ? dg : -1) : boundary;
        auto const jump = fluctuations(high ? *u : other, high ? other : *u, d, p);
        double const scale = 2 * invH / Space::weights[q];
        auto const &incoming = high ? jump.left : jump.right;
        for (std::size_t f = firstPde; f < u->size(); ++f) {
            (*penalty)[f] -= scale * incoming[f];
        }
    }
}

template <bool Evolving, class F>
void spatial(Mesh &mesh, Fields const &in, Parameters const &p, F const &visit) {
    double const invH = 1 / mesh.h;
    for (auto const &e : mesh.elements) {
        auto const faces = mesh.neighbors(e, in);
        eachNode(e, [&](Index const &i, std::size_t at) {
            Gradient du{};
            State penalty{};
            auto const *u = in.data() + at;
            if (e.n == fd) {
                limited(u, i, faces, invH, du, Evolving ? &penalty : nullptr, p);
            } else {
                smooth(u, i, faces, invH, du, Evolving ? &penalty : nullptr, p, mesh, e);
            }
            visit(e, i, at, du, penalty);
        });
    }
}

double square(double x) {
    return x * x;
}

Diagnostics measure(Mesh &mesh, Fields const &in, Parameters const &p) {
    Diagnostics a{};
    a.minLapse = a.minPhi = std::numeric_limits<double>::infinity();
    double volume = 0;
    spatial<false>(mesh, in, p, [&](Element const &e, Index const &i, std::size_t at,
                                  Gradient const &du, State const &) {
        auto const &u = in[at];
        if (!std::all_of(u.begin(), u.end(), [](double f) { return std::isfinite(f); })) {
            throw std::domain_error("Nonfinite FO-CCZ4 puncture state");
        }
        a.minLapse = std::min(a.minLapse, std::exp(u[logAlpha]));
        a.minPhi = std::min(a.minPhi, std::exp(u[logPhi]));
        a.maxShift = std::max(a.maxShift, square(u[beta]) + square(u[beta + 1]) + square(u[beta + 2]));
        a.maxK = std::max(a.maxK, std::abs(u[K]));
        a.maxTheta = std::max(a.maxTheta, std::abs(u[theta]));
        // Fixed coordinate mask at the initial isotropic throat, not an
        // excision boundary or a claim to track the evolving horizon.
        auto const x = mesh.position(e, i);
        if (square(x[0]) + square(x[1]) + square(x[2]) < 0.25) {
            return;
        }
        double w = 1;
        for (int d = 0; d < 3; ++d) {
            w *= e.n == fd ? 1. / fd : 0.5 * Space::weights[i[d]];
        }
        auto const c = constraints(u, du);
        volume += w;
        a.hamiltonian = std::fma(w, square(c.hamiltonian), a.hamiltonian);
        for (int d = 0; d < 3; ++d) {
            a.momentum = std::fma(w, square(c.momentum[d]), a.momentum);
            double const error = square(du[d][logAlpha] - u[A + d]) + square(du[d][logPhi] - u[P + d]);
            a.reduction = std::fma(w, error, a.reduction);
        }
    });
    a.maxShift = std::sqrt(a.maxShift);
    a.hamiltonian = std::sqrt(a.hamiltonian / volume);
    a.momentum = std::sqrt(a.momentum / volume);
    a.reduction = std::sqrt(a.reduction / volume);
    if (!(a.minLapse > 0 && a.minPhi > 0 && std::isfinite(a.minLapse + a.minPhi)
            && std::isfinite(a.hamiltonian + a.momentum + a.reduction + a.maxShift + a.maxK + a.maxTheta))) {
        throw std::runtime_error("Invalid moving-puncture diagnostics");
    }
    return a;
}

void record(std::ostream &out, Result const &r) {
    auto const &a = r.final;
    out << r.steps << ',' << r.time << ',' << a.minLapse << ',' << a.minPhi << ','
        << a.maxShift << ',' << a.maxK << ',' << a.maxTheta << ',' << a.hamiltonian
        << ',' << a.momentum << ',' << a.reduction << '\n';
}

} // namespace

Result evolve(int cells, double finalTime, double length, double cfl, std::ostream *history,
    int interval) {
    if (cells < 4 || cells % 4 != 0 || cells > std::numeric_limits<int>::max() / cells / cells) {
        throw std::invalid_argument("Puncture grid.cellsPerAxis must be a positive multiple of four"
                                    " with a representable element count");
    }
    if (!(length > 1 && std::isfinite(length))) {
        throw std::invalid_argument("Puncture box must enclose the initial throat (grid.boxLength > 1)");
    }
    if (!(finalTime > 0 && std::isfinite(finalTime)) || !(cfl > 0 && cfl <= 1) || interval < 0) {
        throw std::invalid_argument("Invalid Schwarzschild puncture time, interval or CFL");
    }
    Mesh mesh(cells, length);
    Parameters const p = gauge();
    Fields u(mesh.count), y(mesh.count), z(mesh.count);
    for (auto const &e : mesh.elements) {
        eachNode(e, [&](Index const &i, std::size_t at) { u[at] = initial(mesh.position(e, i)); });
    }
    Result result{};
    result.limitedElements = mesh.limited;
    result.nodes = mesh.count;
    result.initial = result.final = measure(mesh, u, p);
    if (history) {
        *history << std::setprecision(17)
            << "step,t,min_lapse,min_phi,max_shift,max_abs_K,max_abs_theta,hamiltonian_rms,momentum_rms,reduction_rms\n";
        record(*history, result);
    }
    while (result.time < finalTime) {
        double fastest = 0;
        for (auto const &state : u) {
            double speed = 0;
            for (double component : detail::signalSpeeds(state, p)) {
                speed += component;
            }
            if (!(speed > 0 && std::isfinite(speed))) {
                throw std::domain_error("Invalid FO-CCZ4 puncture signal speed");
            }
            fastest = std::max(fastest, speed);
        }
        double const dt = std::min(cfl * mesh.h / (fd * fastest), finalTime - result.time);
        if (!(result.time + dt > result.time)) {
            throw std::runtime_error("Schwarzschild puncture timestep underflow");
        }
        // SSPRK(3,3). Freeze the input to each stage while taking spatial
        // derivatives. The last stage can overwrite the original point by point.
        auto stage = [&](Fields const &in, Fields &out, double weight) {
            spatial<true>(mesh, in, p, [&](Element const &, Index const &, std::size_t at,
                                        Gradient const &du, State const &penalty) {
                auto const rate = rhs(in[at], du, p);
                auto &v = out[at];
                for (std::size_t f = 0; f < v.size(); ++f) {
                    v[f] = (1 - weight) * u[at][f]
                        + weight * (in[at][f] + dt * (rate[f] + penalty[f]));
                }
                project(v);
            });
        };
        stage(u, y, 1);
        stage(y, z, 0.25);
        stage(z, u, 2. / 3);
        result.time += dt;
        ++result.steps;
        if (result.time >= finalTime || (history && interval > 0 && result.steps % interval == 0)) {
            result.final = measure(mesh, u, p);
            if (history) {
                record(*history, result);
            }
        }
    }
    return result;
}

} // namespace fo_ccz4::puncture
