// Modal total-degree P2 on Cartesian cubes. Reference coordinates in [-1,1].
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <stdexcept>
#include <type_traits>
#include <vector>

#include "amr_parallel.hpp"
#include "runge_kutta.hpp"
#include "volume_radiation.hpp"
#include "weno.hpp"

namespace problems::volume::p2 {

using Modes = std::array<double, 10>;
template <class U>
using Cell = std::array<U, 10>;
using Pair = std::array<double, 2>;

constexpr Modes basis(Point x) {
    auto const p = [](double z) { return 1.5 * z * z - .5; };
    return {1., x[0], x[1], x[2], p(x[0]), p(x[1]), p(x[2]),
        x[1] * x[2], x[2] * x[0], x[0] * x[1]};
}

struct Node {
    Modes value, lift;
};

// Six tensor Gauss faces. The face centers also form a degree-three
// cubature on the cube for the volume integral of F times grad(phi).
inline constexpr auto nodes = [] {
    constexpr double g = .77459666924148337704;
    constexpr double x[] = {-g, 0, g}, w[] = {5. / 18, 4. / 9, 5. / 18};
    constexpr Modes inverse{1, 3, 3, 3, 5, 5, 5, 9, 9, 9};
    std::array<Node, 54> table{};
    for (int face = 0; face < 6; ++face) {
        int const d = face / 2;
        for (int q = 0; q < 9; ++q) {
            Point a{};
            a[d] = 2 * (face % 2) - 1;
            a[(d + 1) % 3] = x[q % 3];
            a[(d + 2) % 3] = x[q / 3];
            auto& b = table[9 * face + q];
            b.value = basis(a);
            for (int k = 0; k < 10; ++k)
                b.lift[k] = w[q % 3] * w[q / 3] * inverse[k] * b.value[k];
        }
    }
    return table;
}();

template <class U>
U evaluate(Cell<U> const &u, Modes const &b) {
    U result = u[0];
    for (int k = 1; k < 10; ++k)
        add(result, b[k], u[k]);
    return result;
}

// At this inlet M2 and M3 both close exactly on the same two rays.
// Store their intensities as coordinates in that invariant subspace.
inline constexpr double cosine = .70710678118654752440;
template <class U>
U moments(Pair const &a) {
    U u{};
    add(u, a[0], plane::beam<U>(cosine, cosine));
    add(u, a[1], plane::beam<U>(-cosine, cosine));
    return u;
}

template <class U>
double energy(U const &u) {
    if constexpr (std::is_same_v<U, Pair>)
        return u[0] + u[1];
    return u[0];
}

template <class U>
bool valid(U const &u) {
    if constexpr (std::is_same_v<U, Pair>)
        return u[0] >= 0 && u[1] >= 0;
    else if constexpr (std::is_same_v<U, M1>) {
        double const bound = u[0] * (1 + radiation::kMomentRoundoff<double>);
        if (bound < 1.e-145)
            return bound >= std::hypot(u[1], u[2], u[3]);
        return bound * bound >= u[1] * u[1] + u[2] * u[2] + u[3] * u[3];
    } else
        return admissible(u, false);
}

template <class U>
std::array<U, 3> physical(U const &u) {
    if constexpr (std::is_same_v<U, Pair>) {
        return {Pair{cosine * u[0], -cosine * u[1]},
            Pair{cosine * u[0], cosine * u[1]}, Pair{}};
    } else
        return fluxes(u, false);
}

template <class U>
U reverse(U const &u, int d) {
    if constexpr (std::is_same_v<U, Pair>)
        return d == 0 ? Pair{u[1], u[0]} : u;
    else
        return mirror(u, d);
}

// Factor 2/h from the map, 1/6 cubature weight and the diagonal inverse
// mass. At a face center the two tangent coordinates are zero.
template <class U>
void volumeTerm(Cell<U> &rhs, std::array<U, 3> const &f, int d, int sign) {
    for (int j = 0; j < 3; ++j) {
        add(rhs[1 + j], 1., f[j]);
        if (j != d)
            add(rhs[7 + (3 - d - j)], 3. * sign, f[j]);
    }
    add(rhs[4 + d], 5. * sign, f[d]);
}

template <class U>
using Packets = std::array<U, 54>;

// With every slope zero, one closure supplies all 54 face samples.
// Keep the six volume contributions in the ordinary quadrature order.
inline void prepareM3Mean(M3 const &u, radiation::FourthMoment const &r,
    Packets<M3> &out, Cell<M3> &rhs, double *trace) {
    std::array<M3, 3> f;
    for (int d = 0; d < 3; ++d)
        f[d] = radiation::m3Flux(u, r, d);
    rhs = {};
    for (int face = 0; face < 6; ++face) {
        int const d = face / 2, sign = face % 2 ? 1 : -1;
        volumeTerm(rhs, f, d, sign);
        M3 packet;
        for (std::size_t k = 0; k < u.size(); ++k)
            packet[k] = .5 * (u[k] + sign * f[d][k]);
        std::fill_n(out.begin() + 9 * face, 9, packet);
    }
    if (trace)
        std::fill_n(trace, 54, u[0]);
}

// Build the outgoing half of GLF once. Retrying a cell cannot deposit a
// partial flux in a neighbor. Scale all nonconstant modes together so
// that limiting never changes conserved means or moment identities.
template <class U, bool meanOnly = false>
bool prepare(Cell<U> &u, Packets<U> &out,
    std::conditional_t<meanOnly, std::nullptr_t, Cell<U>&> rhs, int edge,
    double inlet, double *trace) {
    if (inlet == 0 && u[0] == U{}) {
        u = {};
        out = {};
        if constexpr (!meanOnly)
            rhs = {};
        if (trace)
            std::fill_n(trace, 54, 0.);
        return false;
    }
    for (int attempt = 0;; ++attempt) {
        if (attempt) {
            if (attempt > 16)
                throw std::domain_error("P2 radiation cell mean outside closure domain");
            for (int k = 1; k < 10; ++k) {
                for (double& x : u[k])
                    x = attempt == 16 ? 0. : .5 * x;
            }
            if constexpr (std::is_same_v<U, M3> && !meanOnly) {
                if (attempt == 16 && edge == 0) {
                    // A successful fit also certifies the center. Evaluate
                    // one node as before, including the signs of zero terms.
                    auto const a = evaluate(u, nodes.front().value);
                    try {
                        prepareM3Mean(a, radiation::closeM3(a), out, rhs, trace);
                    } catch (std::domain_error const&) {
                        prepareM3Mean(u[0], radiation::closeM3MeanExtended(u[0]), out, rhs, trace);
                    }
                    return true;
                }
            }
        }
        if (!valid(evaluate(u, basis({}))))
            continue;
        if constexpr (!meanOnly)
            rhs = {};
        bool ok = true;
        try {
            for (int i = 0; i < 54; ++i) {
                int const d = i / 18, sign = (i / 9 % 2) ? 1 : -1;
                auto const a = evaluate(u, nodes[i].value);
                if constexpr (std::is_same_v<U, M1> || std::is_same_v<U, Pair>) {
                    if (!valid(a)) {
                        ok = false;
                        break;
                    }
                } else if (a[0] <= 0 && a != U{}) {
                    ok = false;
                    break;
                }
                auto const f = physical(a);
                if constexpr (!meanOnly) {
                    if (i % 9 == 4)
                        volumeTerm(rhs, f, d, sign);
                }
                if (trace)
                    trace[i] = a[0];
                U& b = out[i];
                if (d == 1 && edge == sign) {
                    if (sign > 0)
                        b = f[1];
                    else if constexpr (std::is_same_v<U, M1>) {
                        b = plane::outgoingY(a, -1);
                        add(b, -inlet, plane::beam<M1>(cosine, cosine));
                    } else if constexpr (std::is_same_v<U, Pair>)
                        b = {-inlet, 0};
                } else {
                    for (std::size_t k = 0; k < b.size(); ++k)
                        b[k] = .5 * (a[k] + sign * f[d][k]);
                }
            }
        } catch (std::domain_error const&) {
            ok = false;
        }
        if (ok)
            return attempt != 0;
    }
}

template <class U, bool useWeno = false>
struct Stage {
    static constexpr int evolvedModes = useWeno ? 1 : 10;
    using Solution = std::array<U, evolvedModes>;
    // The inlet pair is symmetric about x=1/2, z=1/2. Periodicity adds
    // reflection planes at x=z=0. For the sphere use the negative octant.
    Box box;
    bool beams;
    std::vector<Solution> u, saved;
    std::vector<Packets<U>> out;
    std::vector<double> kappa, inlet;
    std::vector<std::array<double, 54>> traces;
    std::vector<double> budget;
    std::vector<unsigned char> limited;
    long long reductions = 0;

    Stage(Box const &full, Setup const *sphere)
      : box({full.n[0] / 2, sphere ? full.n[1] / 2 : full.n[1], full.n[2] / 2},
            sphere ? Point{2, 2, 2} : Point{.5, 4, .5})
      , beams(!sphere)
      , u(box.size())
      , saved(box.size())
      , out(box.size())
      , kappa(sphere ? box.size() : 0)
      , inlet(sphere ? 0 : box.n[0] * box.n[2])
      , traces(sphere ? box.size() : 0)
      , budget(box.size())
      , limited(box.size()) {
        if (sphere) {
            for (int i = 0; i < box.size(); ++i) {
                auto const pos = box.index(i);
                auto const a = sphere->initial(pos[0], pos[1], pos[2]);
                kappa[i] = sphere->opacity(a.rho).chi;
            }
        } else {
            double const h = box.h[0];
            for (int k = 0; k < box.n[2]; ++k)
                for (int i = 0; i < box.n[0]; ++i)
                    inlet[k * box.n[0] + i] = cosine * plane::aperture((i + .5) * h, h, .25) *
                        plane::aperture((k + .5) * h, h, .5);
        }
    }

    template <class F>
    void each(F const &visit) const {
        int const count = box.size();
        int const chunk = beams ? 64 : 1;
        amr::forPatches((count + chunk - 1) / chunk, [&](std::size_t block) {
            int const start = static_cast<int>(block) * chunk;
            for (int i = start; i < std::min(start + chunk, count); ++i)
                visit(i);
        });
    }

    // Sample the full physical stencil in the reduced domain. At a symmetry
    // plane each reflected axis acts on the angular distribution as well.
    U stencilMean(Index pos) const requires(useWeno) {
        unsigned reflected = 0;
        bool incident = false;
        int index = 0;
        for (int d = 0; d < 3; ++d) {
            if (pos[d] < 0 || pos[d] >= box.n[d]) {
                if (beams && d == 1) {
                    // Prescribed inlet below, zero-gradient outflow above.
                    incident = pos[d] < 0;
                } else if (!beams && pos[d] < 0) {
                    return {};    // No incoming photons outside the sphere domain.
                } else {
                    reflected |= 1u << d;
                }
                // Radius one puts the mirror image in the boundary cell.
                pos[d] = pos[d] < 0 ? 0 : box.n[d] - 1;
            }
            index += pos[d] * box.stride[d];
        }
        U value = u[index][0];
        if (incident) {
            double const intensity = inlet[pos[0] + box.n[0] * pos[2]] / cosine;
            value = {};
            if constexpr (std::is_same_v<U, Pair>)
                value[0] = intensity;
            else
                add(value, intensity, plane::beam<U>(cosine, cosine));
        }
        for (int d = 0; d < 3; ++d)
            if (reflected & (1u << d))
                value = reverse(value, d);
        return value;
    }

    Cell<U> reconstruct(int i, Index const& pos) const requires(useWeno) {
        // A realizable polynomial with vacuum mean is identically zero.
        if (u[i][0] == U{})
            return {};
        std::array<U, 27> stencil;
        int n = 0;
        for (int x = -1; x <= 1; ++x)
            for (int y = -1; y <= 1; ++y)
                for (int z = -1; z <= 1; ++z)
                    stencil[n++] = stencilMean({pos[0] + x, pos[1] + y, pos[2] + z});
        Cell<U> cell;
        // Both bases use ordinary Legendre polynomials on [-1,1]. Here
        // linear and pure quadratic axes are grouped before the mixed modes.
        constexpr int graded[] = {0, 3, 2, 1, 9, 6, 4, 5, 7, 8};
        double const h = .5 / box.n[0];
        for (std::size_t f = 0; f < cell[0].size(); ++f) {
            auto const modes = weno::reconstruct<double, 3, 3>([&](Index const& offset) {
                return stencil[13 + 9 * offset[0] + 3 * offset[1] + offset[2]][f];
            }, h);
            for (int k = 0; k < 10; ++k)
                cell[k][f] = modes[graded[k]];
        }
        return cell;
    }

    void predict(int i, double dt, int stage) {
        auto const pos = box.index(i);
        int const edge = !beams ? 0 : pos[1] == 0 ? -1 : pos[1] + 1 == box.n[1] ? 1 : 0;
        double const incident = edge == -1 ? inlet[pos[0] + box.n[0] * pos[2]] : 0.;
        auto& a = u[i];
        double* trace = beams ? nullptr : traces[i].data();
        Cell<U> scratch;
        if constexpr (useWeno) {
            // The whole stencil reads this stage's means. Defer every write
            // to the corrector, after all outgoing packets are ready.
            scratch = reconstruct(i, pos);
            limited[i] = prepare<U, true>(scratch, out[i], nullptr, edge, incident, trace);
        } else {
            limited[i] = prepare(a, out[i], scratch, edge, incident, trace);
        }
        if (stage == 0)
            saved[i] = a;
        double const source = beams ? 0. : dt * kappa[i];
        budget[i] = source * (1 - energy(a[0]));
        if constexpr (!useWeno) {
            for (int k = 0; k < 10; ++k) {
                if (!beams)
                    for (double& x : a[k])
                        x *= 1 - source;
                add(a[k], dt / box.h[0], scratch[k]);
            }
            if constexpr (!std::is_same_v<U, Pair>) {
                if (source)
                    isotropic(a[0], source);
            }
        }
    }

    void correct(int i, double dt, int stage) {
        auto const pos = box.index(i);
        double const lambda = dt / box.h[0];
        auto& a = u[i];
        if constexpr (useWeno && !std::is_same_v<U, Pair>) {
            if (!beams) {
                double const source = dt * kappa[i];
                for (double& x : a[0])
                    x *= 1 - source;
                isotropic(a[0], source);
            }
        }
        for (int face = 0; face < 6; ++face) {
            int const d = face / 2, sign = 2 * (face % 2) - 1;
            int const j = i + sign * box.stride[d];
            bool const wall = pos[d] == (sign > 0 ? box.n[d] - 1 : 0);
            bool const reflect = beams ? d != 1 : sign > 0;
            double const tau = (beams || wall) ? 0. : box.h[d] * std::min(kappa[i], kappa[j]);
            for (int q = 0; q < 9; ++q) {
                int const l = 9 * face + q, r = 9 * (face ^ 1) + q;
                U flux = out[i][l];
                if (!wall) {
                    add(flux, -1., out[j][r]);
                    if constexpr (!std::is_same_v<U, Pair>) {
                        if (tau > 1) {
                            double const loss = .5 * (traces[i][l] - traces[j][r]) *
                                (1 - 1 / (tau * tau));
                            if (loss != 0) {
                                U donor = loss > 0 ? out[i][l] : out[j][r];
                                isotropic(donor, -std::abs(loss));
                                if (admissible(donor, false))
                                    isotropic(flux, -loss);
                            }
                        }
                    }
                } else if (reflect)
                    add(flux, -1., reverse(out[i][l], d));
                else
                    budget[i] -= lambda * nodes[l].lift[0] * energy(flux);
                for (int k = 0; k < evolvedModes; ++k)
                    add(a[k], -lambda * nodes[l].lift[k], flux);
            }
        }
        if (stage) {
            double const w = stage == 1 ? .25 : 2. / 3;
            for (int k = 0; k < evolvedModes; ++k)
                for (std::size_t m = 0; m < a[k].size(); ++m)
                    a[k][m] = (1 - w) * saved[i][k][m] + w * a[k][m];
        }
        if constexpr (std::is_same_v<U, M1>) {
            // A pure ray is on the cone boundary. Roundoff in the six
            // surface sums can move an otherwise exact mean just outside.
            auto& mean = a[0];
            if (!valid(mean)) {
                double const norm = std::hypot(mean[1], mean[2], mean[3]);
                if (!(norm <= mean[0] * (1 + 1.e-11)))
                    throw std::domain_error("P2 mean outside M1 flux cone");
                for (int d = 1; d < 4; ++d)
                    mean[d] *= mean[0] / norm;
            }
        }
        if (energy(a[0]) < std::numeric_limits<double>::min()) {
            if (energy(a[0]) < 0)
                throw std::domain_error("Negative P2 radiation energy");
            budget[i] -= energy(a[0]) * (stage == 0 ? 1. : stage == 1 ? 4. : 1.5);
            a = {};
        }
    }

    long double advance(double dt) {
        long double total = 0;
        for (int stage = 0; stage < 3; ++stage) {
            each([&](int i) { predict(i, dt, stage); });
            each([&](int i) { correct(i, dt, stage); });
            long double sum = 0;
            for (int i = 0; i < box.size(); ++i) {
                sum += budget[i];
                reductions += limited[i];
            }
            total += Rk3Stage3<double>::b(stage) * sum;
        }
        return (beams ? 4 : 8) * total;
    }

    template <class State>
    void extract(std::vector<State> &field, Box const &full) const {
        for (int i = 0; i < full.size(); ++i) {
            auto p = full.index(i);
            int index = 0;
            for (int d = 0; d < 3; ++d) {
                int const j = p[d] < box.n[d] ? p[d] : full.n[d] - 1 - p[d];
                index += j * box.stride[d];
            }
            U value = u[index][0];
            for (int d = 0; d < 3; ++d)
                if (p[d] >= box.n[d])
                    value = reverse(value, d);
            if constexpr (std::is_same_v<U, Pair>)
                field[i] = moments<State>(value);
            else
                field[i] = value;
        }
    }
};

}    // namespace problems::volume::p2
