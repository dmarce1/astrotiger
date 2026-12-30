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

namespace {

// The isotropic, time-symmetric wormhole with precollapsed lapse
// (Baumgarte et al., arXiv:1211.6632, Eqs. 37-38, M=1). Only the
// analytically known radial part is split off. The wormhole evolves in
// the moving-puncture gauge, so we keep its full physical RHS.
struct Wormhole {
    double log, scale, coefficient;
    Position gradient;

    Wormhole() = default;
    explicit Wormhole(Position const &x) {
        double const r2 = x[0] * x[0] + x[1] * x[1] + x[2] * x[2];
        if (!(r2 > 0 && std::isfinite(r2))) {
            throw std::domain_error("Invalid Schwarzschild puncture radius");
        }
        double const r = std::sqrt(r2);
        log = -2 * std::log1p(0.5 / r);
        scale = 2 / (r2 * (1 + 2 * r));
        coefficient = 1 + 3 * r;
        for (int i = 0; i < 3; ++i) {
            gradient[i] = x[i] * scale;
        }
    }

    void restore(State &u) const {
        u[logAlpha] += log;
        u[logPhi] += log;
        for (int i = 0; i < 3; ++i) {
            u[A + i] += gradient[i];
            u[P + i] += gradient[i];
        }
    }

    void restore(Gradient &du) const {
        for (int i = 0; i < 3; ++i) {
            du[i][logAlpha] += gradient[i];
            du[i][logPhi] += gradient[i];
            for (int j = 0; j < 3; ++j) {
                // d_i d_j(-2 log psi) = scale delta_ij - (1+3r) A_i A_j.
                double const hessian = (i == j ? scale : 0.) - coefficient * gradient[i] * gradient[j];
                du[i][A + j] += hessian;
                du[i][P + j] += hessian;
            }
        }
    }
};

} // namespace

State initial(Position const &x) {
    State u = minkowski();
    Wormhole(x).restore(u);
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

// For the optional convergence run take the fundamental region x >= y >= z >= 0.
// Only elements in this region and the faces of their direct neighbors need storage.
// The shift, driver and connection are vectors under these constant linear maps.
// They introduce no derivatives of the change of basis.
struct Image {
    std::size_t source, target;
    Index permutation, sign;

    void fill(Fields &u) const {
        auto const &a = u[source];
        auto &b = u[target];
        auto const &p = permutation;
        for (int f : {logAlpha, logPhi, K, theta}) {
            b[f] = a[f];
        }
        for (int i = 0; i < 3; ++i) {
            for (int f : {beta, driver, gammaHat, A, P}) {
                b[f + i] = sign[i] * a[f + p[i]];
            }
            for (int j = 0; j < 3; ++j) {
                int const s = sign[i] * sign[j];
                b[B(i, j)] = s * a[B(p[i], p[j])];
                if (i <= j) {
                    b[metric(i, j)] = s * a[metric(p[i], p[j])];
                    b[at(i, j)] = s * a[at(p[i], p[j])];
                    for (int k = 0; k < 3; ++k) {
                        b[D(k, i, j)] = s * sign[k] * a[D(p[k], p[i], p[j])];
                    }
                }
            }
        }
    }
};

bool representative(Index const &q, int cells) {
    return q[0] >= q[1] && q[1] >= q[2] && q[2] >= cells / 2;
}

// A uniform logical grid maps to a cube with the same analysis window.
// q = 1 marks the edge of the requested box, q = 3/2 the buffer edge.
// Store one-dimensional factors only. Both DG and FD differentiate in
// logical coordinates, so the two point sets use the same cubic transfer.
constexpr double concentration = 0.25;

struct AxisPoint {
    double x, invH, weight;
};

struct Node {
    Position x, invH;
    double weight;
};


struct Mesh {
    int cells, padding;
    double h;
    bool cubic;
    std::vector<Element> elements;
    std::size_t count{}, total{}, limited{};
    std::vector<AxisPoint> dgAxis, fdAxis;
    std::vector<Image> images;
    std::vector<unsigned char> copies;
    Fields buffer;

    Mesh(int width, double length, bool reduce)
      : cells(width + width / 2), padding(width / 4), h(length / width), cubic(reduce) {
        auto axis = [&](int n, std::vector<AxisPoint> &points) {
            points.reserve(cells * n);
            for (int k = 0; k < cells; ++k) {
                for (int j = 0; j < n; ++j) {
                    double const xi = n == fd ? centers[j] : lobatto[j];
                    double const a = (k - cells / 2) + xi;
                    double const q = 2 * a / width;
                    double const t = (1 - concentration) * q * q;
                    double const jac = concentration + 3 * t;
                    double const w = n == fd ? 1. / fd : 0.5 * Space::weights[j];
                    points.push_back({h * a * (concentration + t), (1 / h) / jac, w * jac});
                }
            }
        };
        axis(dg, dgAxis);
        axis(fd, fdAxis);
        auto inside = [width](int i) { return i >= width / 2 && i < width; };
        // Lay out active elements, leaving the others as lightweight indices.
        elements.reserve(cells * cells * cells);
        for (int i = 0; i < cells; ++i) {
            for (int j = 0; j < cells; ++j) {
                for (int k = 0; k < cells; ++k) {
                    bool const core = inside(i) && inside(j) && inside(k);
                    int const n = core ? fd : dg;
                    Index const q{i, j, k};
                    elements.push_back({q, n, count});
                    if (!cubic || representative(q, cells)) {
                        count += n * n * n;
                    }
                    total += n * n * n;
                    limited += core;
                }
            }
        }
        if (cubic) {
            buildImages();
        }
        buffer.resize((3 * 2 + 2) * fd * fd);
    }

    void buildImages() {
        copies.resize(count);
        for (auto &e : elements) {
            bool const own = representative(e.index, cells);
            // A reflected or permuted neighbor can also be a mixed face.
            // Retain just the required layers in the list of copies.
            Index direction{};
            if (!own) {
                for (int d = 0; d < 3; ++d) {
                    for (int side : {-1, 1}) {
                        Index q = e.index;
                        q[d] += side;
                        if (q[d] >= 0 && q[d] < cells && representative(q, cells)) {
                            int const neighbor = elements[offset(q, strides(cells))].n;
                            direction[d] = side * (e.n == neighbor ? (e.n == fd ? 2 : 1) : dg);
                        }
                    }
                }
                if (direction == Index{}) {
                    continue;
                }
                e.base = count;
                count += e.n * e.n * e.n;
            }
            eachNode(e, [&](Index i, std::size_t target) {
                if (!own) {
                    bool halo = false;
                    for (int d = 0; d < 3; ++d) {
                        halo |= (direction[d] > 0 && i[d] >= e.n - direction[d])
                            || (direction[d] < 0 && i[d] < -direction[d]);
                    }
                    if (!halo) {
                        return;
                    }
                }
                Index cell = e.index, order{0, 1, 2}, sign{1, 1, 1};
                for (int d = 0; d < 3; ++d) {
                    if (cell[d] < cells / 2) {
                        cell[d] = cells - 1 - cell[d];
                        i[d] = e.n - 1 - i[d];
                        sign[d] = -1;
                    }
                }
                // Use the logical cell and node together to distinguish both
                // traces at a shared DG endpoint, even for equal coordinates.
                auto key = [&](int d) { return cell[d] * e.n + i[d]; };
                std::sort(order.begin(), order.end(), [&](int l, int r) { return key(l) > key(r); });
                Index c{}, j{}, p{};
                for (int d = 0; d < 3; ++d) {
                    c[d] = cell[order[d]];
                    j[d] = i[order[d]];
                    p[order[d]] = d;
                }
                auto const &from = elements[offset(c, strides(cells))];
                auto const source = from.base + offset(j, strides(e.n));
                if (source != target) {
                    images.push_back({source, target, p, sign});
                } else {
                    bool const xy = key(0) == key(1), yz = key(1) == key(2);
                    copies[target] = xy && yz ? 8 : xy || yz ? 24 : 48;
                }
            });
        }
    }

    void fillImages(Fields &u) const {
        for (auto const &image : images) {
            image.fill(u);
        }
    }

    template <class F>
    void visit(Element const &e, F const &f) const {
        if (!cubic || representative(e.index, cells)) {
            eachNode(e, [&](Index const &i, std::size_t at) {
                if (!cubic || copies[at]) {
                    f(i, at);
                }
            });
        }
    }

    Node node(Element const &e, Index const &i) const {
        auto const &axis = e.n == fd ? fdAxis : dgAxis;
        Node point{{}, {}, 1};
        for (int d = 0; d < 3; ++d) {
            auto const &a = axis[e.index[d] * e.n + i[d]];
            point.x[d] = a.x;
            point.invH[d] = a.invH;
            point.weight *= a.weight;
        }
        return point;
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

// A translating grid follows the puncture, dX/dt = -beta(X).
// Keep the fields in the inertial basis. Translation adds grid velocity
// to each advective coefficient, including those in the live gauge.
// See Scheel et al. (gr-qc/0607056) and arXiv:1209.4085, Sec. II.
Position gridVelocity(Mesh const &mesh, Fields const &in) {
    Position v{};
    if (mesh.cubic) {
        return v;
    }
    // Symmetric interpolation between the eight innermost subcell centers.
    // Neither the singular point nor its logarithmic fields are sampled.
    for (int octant = 0; octant < 8; ++octant) {
        Index cell{}, node{};
        for (int d = 0; d < 3; ++d) {
            bool const high = (octant >> d) & 1;
            cell[d] = mesh.cells / 2 - (high ? 0 : 1);
            node[d] = high ? 0 : fd - 1;
        }
        auto const &e = mesh.elements[offset(cell, strides(mesh.cells))];
        auto const &u = in[e.base + offset(node, strides(fd))];
        for (int d = 0; d < 3; ++d) {
            v[d] -= 0.125 * u[beta + d];
        }
    }
    return v;
}

void translate(State &u, Position const &velocity) {
    for (int d = 0; d < 3; ++d) {
        u[beta + d] += velocity[d];
    }
}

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

// Only differentiate departures from the analytic wormhole here. A and P
// have nonzero gradients even initially, but their continuum rates vanish
// then. Applying LF viscosity to those gradients alone drove them apart
// from the lapse and conformal factor at the first stage.
void limited(State const *u, Index const &i, Faces const &faces, Position const &invH,
    Gradient &du, State *penalty, Parameters const &p, State const &physical) {
    auto const speeds = penalty ? detail::signalSpeeds(physical, p) : std::array<double, 3>{};
    for (int d = 0; d < 3; ++d) {
        auto neighbor = [&](int delta) -> State const & {
            int const q = i[d] + delta;
            return q >= 0 && q < fd ? u[delta * strides(fd)[d]] : across<fd>(faces, i, d, q);
        };
        auto const &ll = neighbor(-2), &l = neighbor(-1);
        auto const &r = neighbor(1), &rr = neighbor(2);
        double const invDx = invH[d] * fd;
        if (penalty) {
            // Hamilton-Jacobi LF. Diffuse the primary and auxiliary
            // departures consistently, including the eleven local fields.
            for (std::size_t f = 0; f < u->size(); ++f) {
                auto const w = subcell::weno(ll[f], l[f], (*u)[f], r[f], rr[f], invDx);
                du[d][f] = 0.5 * (w.minus + w.plus);
                (*penalty)[f] += 0.5 * speeds[d] * (w.plus - w.minus);
            }
            continue;
        }

        // Independent diagnostics use the original full numerical state
        // and bounded-gradient reconstruction, with no analytic subtraction.
        for (std::size_t f = logAlpha; f < P; ++f) {
            if (f >= A && f < B(0, 0)) {
                continue;
            }
            auto const w = subcell::weno(ll[f], l[f], (*u)[f], r[f], rr[f], invDx);
            du[d][f] = 0.5 * (w.minus + w.plus);
        }
        for (int first : {A, P}) {
            int const q = first == A ? logAlpha : logPhi;
            double const sll = std::exp(ll[q] - (*u)[q]), sl = std::exp(l[q] - (*u)[q]);
            double const sr = std::exp(r[q] - (*u)[q]), srr = std::exp(rr[q] - (*u)[q]);
            for (int f = first; f < first + 3; ++f) {
                auto const w = subcell::weno(sll * ll[f], sl * l[f], (*u)[f], sr * r[f],
                    srr * rr[f], invDx);
                du[d][f] = 0.5 * (w.minus + w.plus) - (*u)[f] * (*u)[first + d];
            }
        }
    }
}

void smooth(State const *u, Index const &i, Faces const &faces, Position const &invH,
    Gradient &du, State *penalty, Parameters const &p, State const &physical,
    Wormhole const &background, Position const &velocity) {
    for (int d = 0; d < 3; ++d) {
        int const q = i[d];
        auto const &row = dg_detail::coefficients<double, Spatial::strong>[q];
        for (int j = 0; j < dg; ++j) {
            if (j == q) {
                continue;
            }
            auto const &other = u[(j - q) * strides(dg)[d]];
            double const scale = 2 * invH[d] * row[j];
            for (std::size_t f = penalty ? 0 : logAlpha; f < u->size(); ++f) {
                du[d][f] += scale * (other[f] - (*u)[f]);
            }
        }
        if (!penalty || (q != 0 && q != dg - 1)) {
            continue;
        }
        // The initial exterior data are zero departures, including at
        // corners. Add back the same background on both sides so that
        // speeds and non-conservative products use the physical fields.
        bool const high = q == dg - 1;
        State other = faces[d][high].data ? across<dg>(faces, i, d, high ? dg : -1) : minkowski();
        background.restore(other);
        translate(other, velocity);
        auto const jump = fluctuations(high ? physical : other, high ? other : physical, d, p,
            Viscosity::rusanov);
        double const scale = 2 * invH[d] / Space::weights[q];
        // The relaxation source differentiates the eleven primary fields.
        // Complete their volume derivatives with the central trace, including
        // the exterior state. The FO fluctuations only supply the PDE flux.
        double const lift = high ? 0.5 * scale : -0.5 * scale;
        for (int f = 0; f < firstPde; ++f) {
            du[d][f] = std::fma(lift, other[f] - physical[f], du[d][f]);
        }
        auto const &incoming = high ? jump.left : jump.right;
        for (std::size_t f = 0; f < u->size(); ++f) {
            (*penalty)[f] -= scale * incoming[f];
        }
    }
}

// Damp the four sets of reduction constraints on the residual fields.
// Their analytic parts cancel identically. This leaves the FO equations
// unchanged on the constraint surface and still evolves every auxiliary.
// See Dumbser et al., Sec. II.C and Brown et al., arXiv:1202.1038.
constexpr double reductionRate = 1.; // 1/M in the M = 1 test

void dampReduction(State const &u, Gradient const &du, State &penalty) {
    for (int d = 0; d < 3; ++d) {
        penalty[A + d] += reductionRate * (du[d][logAlpha] - u[A + d]);
        penalty[P + d] += reductionRate * (du[d][logPhi] - u[P + d]);
        for (int i = 0; i < 3; ++i) {
            penalty[B(d, i)] += reductionRate * (du[d][beta + i] - u[B(d, i)]);
        }
        for (int f = 0; f < 6; ++f) {
            int const k = D(d, 0, 0) + f;
            penalty[k] += reductionRate * (0.5 * du[d][f] - u[k]);
        }
    }
}

template <bool Evolving, class F>
void spatial(Mesh &mesh, Fields const &in, Parameters const &p, Position const &velocity, F const &visit) {
    for (auto const &e : mesh.elements) {
        if (mesh.cubic && !representative(e.index, mesh.cells)) {
            continue;
        }
        auto const faces = mesh.neighbors(e, in);
        mesh.visit(e, [&](Index const &i, std::size_t at) {
            Gradient du{};
            State penalty{};
            auto const *u = in.data() + at;
            State physical = *u;
            auto const point = mesh.node(e, i);
            Wormhole const background = Evolving ? Wormhole(point.x) : Wormhole{};
            if constexpr (Evolving) {
                background.restore(physical);
                translate(physical, velocity);
            }
            if (e.n == fd) {
                limited(u, i, faces, point.invH, du, Evolving ? &penalty : nullptr, p, physical);
            } else {
                smooth(u, i, faces, point.invH, du, Evolving ? &penalty : nullptr, p, physical, background, velocity);
            }
            if constexpr (Evolving) {
                dampReduction(*u, du, penalty);
                background.restore(du);
            }
            visit(e, point, at, du, penalty, physical, background);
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
    spatial<false>(mesh, in, p, {}, [&](Element const &e, Node const &point, std::size_t at,
                                  Gradient const &du, State const &, State const &u, Wormhole const &) {
#ifndef NDEBUG
        if (!std::all_of(u.begin(), u.end(), [](double f) { return std::isfinite(f); })) {
            throw std::domain_error("Nonfinite FO-CCZ4 puncture state");
        }
#endif
        a.minLapse = std::min(a.minLapse, std::exp(u[logAlpha]));
        a.minPhi = std::min(a.minPhi, std::exp(u[logPhi]));
        a.maxShift = std::max(a.maxShift, square(u[beta]) + square(u[beta + 1]) + square(u[beta + 2]));
        a.maxK = std::max(a.maxK, std::abs(u[K]));
        a.maxTheta = std::max(a.maxTheta, std::abs(u[theta]));
        // Fixed coordinate mask at the initial isotropic throat, not an
        // excision boundary or a claim to track the evolving horizon.
        for (int q : e.index) {
            if (q < mesh.padding || q >= mesh.cells - mesh.padding) {
                return;
            }
        }
        auto const &x = point.x;
        if (square(x[0]) + square(x[1]) + square(x[2]) < 0.25) {
            return;
        }
        double const w = point.weight * (mesh.cubic ? mesh.copies[at] : 1);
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
    if (
#ifndef NDEBUG
        !std::isfinite(a.minLapse + a.minPhi) ||
        !std::isfinite(a.hamiltonian + a.momentum + a.reduction + a.maxShift + a.maxK + a.maxTheta) ||
#endif
        !(a.minLapse > 0 && a.minPhi > 0)) {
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
    int interval, double thetaDipole, Symmetry symmetry) {
    auto const width = cells + cells / 2LL;
    if (cells < 4 || cells % 4 != 0 || width > std::numeric_limits<int>::max() / width / width) {
        throw std::invalid_argument("Puncture grid.cellsPerAxis must be a positive multiple of four"
                                    " with a representable element count");
    }
    if (!(length > 1 && std::isfinite(length))) {
        throw std::invalid_argument("Puncture box must enclose the initial throat (grid.boxLength > 1)");
    }
    if (!(finalTime > 0 && std::isfinite(finalTime)) || !(cfl > 0 && cfl <= 1) || interval < 0
        || !std::isfinite(thetaDipole)) {
        throw std::invalid_argument("Invalid Schwarzschild puncture time, interval or CFL");
    }
    if (symmetry == Symmetry::cubic && thetaDipole != 0) {
        throw std::invalid_argument("Cubic symmetry is incompatible with a dipole perturbation");
    }
    Mesh mesh(cells, length, symmetry == Symmetry::cubic);
    Parameters const p = gauge();
    // Only the two logarithms and their six gradient components are
    // offsets. The conformal metric starts as the identity as usual.
    Fields u(mesh.count, minkowski()), y(mesh.count), z(mesh.count);
    double fastest = 0;
    auto limitStep = [&](Wormhole const &background, State state) {
        background.restore(state);
        double speed = 0;
        for (double component : detail::signalSpeeds(state, p)) {
            speed += component;
        }
        if (!(speed > 0 && std::isfinite(speed))) {
            throw std::domain_error("Invalid FO-CCZ4 puncture signal speed");
        }
        fastest = std::max(fastest, speed);
    };
    for (auto const &e : mesh.elements) {
        mesh.visit(e, [&](Index const &i, std::size_t at) {
            auto const x = mesh.node(e, i).x;
            if (thetaDipole != 0) {
                double const r2 = square(x[0]) + square(x[1]) + square(x[2]);
                u[at][theta] = thetaDipole * x[0] * std::exp(-r2);
            }
            limitStep(Wormhole(x), u[at]);
        });
    }
    auto diagnostics = [&] {
        // Reuse the idle first-stage workspace. Diagnose the actual fields
        // independently of the analytic derivatives used by the integrator.
        for (auto const &e : mesh.elements) {
            mesh.visit(e, [&](Index const &i, std::size_t at) {
                y[at] = u[at];
                Wormhole(mesh.node(e, i).x).restore(y[at]);
            });
        }
        mesh.fillImages(y);
        return measure(mesh, y, p);
    };
    Result result{};
    result.limitedElements = mesh.limited;
    result.nodes = mesh.total;
    result.initial = result.final = diagnostics();
    if (history) {
        *history << std::setprecision(17)
            << "step,t,min_lapse,min_phi,max_shift,max_abs_K,max_abs_theta,hamiltonian_rms,momentum_rms,reduction_rms\n";
        record(*history, result);
    }
    Position origin{};
    while (result.time < finalTime) {
        auto const v1 = gridVelocity(mesh, u);
        // The sum of absolute speeds bounds both translated wave speeds
        // and the transport of the eleven local fields.
        for (double component : v1) {
            fastest += std::abs(component);
        }
        double const dt = std::min({concentration * cfl * mesh.h / (fd * fastest), cfl / reductionRate,
            finalTime - result.time});
        if (!(result.time + dt > result.time)) {
            throw std::runtime_error("Schwarzschild puncture timestep underflow");
        }
        fastest = 0;
        // SSPRK(3,3). Freeze the input to each stage while taking spatial
        // derivatives. The last stage can overwrite the original point by point.
        auto stage = [&](Fields const &in, Fields &out, double weight, Position const &velocity) {
            spatial<true>(mesh, in, p, velocity, [&](Element const &, Node const &, std::size_t at,
                                        Gradient const &du, State const &penalty, State const &physical,
                                        Wormhole const &background) {
                auto const rate = rhs(physical, du, p);
                auto &v = out[at];
                for (std::size_t f = 0; f < v.size(); ++f) {
                    v[f] = (1 - weight) * u[at][f]
                        + weight * (in[at][f] + dt * (rate[f] + penalty[f]));
                }
                project(v);
                if (&out == &u) {
                    limitStep(background, v);
                }
            });
            mesh.fillImages(out);
        };
        stage(u, y, 1, v1);
        auto const v2 = gridVelocity(mesh, y);
        stage(y, z, 0.25, v2);
        auto const v3 = gridVelocity(mesh, z);
        stage(z, u, 2. / 3, v3);
        // Integrate the inertial position with the same SSPRK3 weights.
        double r2 = 0;
        for (int d = 0; d < 3; ++d) {
            origin[d] = std::fma(dt / 6, v1[d] + v2[d] + 4 * v3[d], origin[d]);
            r2 = std::fma(origin[d], origin[d], r2);
        }
#ifndef NDEBUG
        if (!std::isfinite(r2)) {
            throw std::runtime_error("Invalid Schwarzschild puncture position");
        }
#endif
        result.maxDisplacement = std::max(result.maxDisplacement, std::sqrt(r2));
        result.time += dt;
        ++result.steps;
        if (result.time >= finalTime || (history && interval > 0 && result.steps % interval == 0)) {
            result.final = diagnostics();
            if (history) {
                record(*history, result);
            }
        }
    }
    return result;
}

} // namespace fo_ccz4::puncture
