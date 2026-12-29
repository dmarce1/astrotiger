// Shared inertial mesh and reduction for the two compact-object film drivers.
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <stdexcept>
#include <type_traits>
#include <vector>

#include "fo_ccz4.hpp"

namespace movie {

using namespace fo_ccz4;
using Cell = std::array<double, A>;
using Track = std::array<double, 2>;
using Index = std::array<int, 3>;
using Grid = std::vector<Cell>;
constexpr int lapse = logAlpha, W = logPhi; // unlogged on grid
constexpr int pad = 3;

struct Axis {
    double x, inv, second;
};

struct Vacuum {
    void operator()(State &, State const &, Gradient const &, Parameters const &, Constraints *) const {}
};

struct Mesh {
    int n, lo, width, pitch;
    double h, edge;
    std::vector<Axis> axis;
    Index stride;
    Parameters gauge{};
    Mesh(int count, double dx, double length, bool orbit)
        : n(count), lo(orbit ? -n : 0), width(n - lo + 2 * pad), pitch(n + 2 * pad),
          h(dx), edge(length), stride{1, width, width * pitch} {
        gauge.harmonic = gauge.frozenShift = false;
        gauge.k1 = .1;
        gauge.k3 = .5;
        gauge.eta = 1;
        gauge.f = .75;
        gauge.validate();
        for (int i = -n - pad; i < n + pad; ++i) {
            double const q = (i + .5) / n;
            double const s = (edge - n * h) * std::pow(q, 7);
            double const jac = h + 9 * s * q / n;
            axis.push_back({(i + .5) * h + s * q * q, 1 / jac, 72 * s / (n * n)});
        }
    }
    Axis const &map(int i) const { return axis[n + pad + i]; }
    double x(int i) const { return map(i).x; }
    int id(int i, int j, int k) const {
        return i - lo + pad + width * ((j + pad) + pitch * (k + pad));
    }
    Grid blank() const { return Grid(width * pitch * pitch); }

    // Midplane reflections for head-on. For the orbit, use a half-turn
    // (x,y) -> (-x,-y) and reflection about the equator.
    Cell sample(Grid const &v, int i, int j, int k) const {
        double const sy = j < 0 ? -1 : 1, sz = k < 0 ? -1 : 1;
        double const sx = lo == 0 ? (i < 0 ? -1 : 1) : sy;
        double const sign[]{sx, sy, sz};
        Cell u = v[id(sx < 0 ? -i-1 : i, sy < 0 ? -j-1 : j, sz < 0 ? -k-1 : k)];
        for (int a = 0; a < 3; ++a) {
            for (int f : {beta, gammaHat, driver}) u[f+a] *= sign[a];
            for (int b = a+1; b < 3; ++b) {
                u[metric(a,b)] *= sign[a] * sign[b];
                u[at(a,b)] *= sign[a] * sign[b];
            }
        }
        return u;
    }
    void mirror(Grid &v) const {
        // Mixed derivatives at the outside corners touch both a symmetry ghost
        // and a fixed exterior ghost. Reflect the exterior data there as well.
        for (int k = -pad; k < n+pad; ++k)
            for (int j = -pad; j < n+pad; ++j) {
                int const end = (j < 0 || k < 0) ? n+pad : lo;
                if (lo < 0 && end == lo) continue;
                for (int i = lo-pad; i < end; ++i)
                    v[id(i,j,k)] = sample(v,i,j,k);
            }
    }

    Track velocity(Grid const &v, Track const &p) const {
        Index first{};
        double w[2][4]{};
        for (int d = 0; d < 2; ++d) {
            int a = -n+2;
            while (a < n-1 && x(a) < p[d]) ++a;
            if (a >= n-1 || x(a-1) > p[d]) throw std::runtime_error("track outside mesh");
            first[d] = a-2;
            for (int i = 0; i < 4; ++i) {
                w[d][i] = 1;
                for (int j = 0; j < 4; ++j)
                    if (i != j)
                        w[d][i] *= (p[d]-x(a-2+j)) / (x(a-2+i)-x(a-2+j));
            }
        }
        Track vel{};
        double const q = x(0) / x(1), b = q*q/(1-q*q);
        for (int i = 0; i < 4; ++i)
            for (int j = 0; j < 4; ++j) {
                auto const u0 = sample(v,first[0]+i,first[1]+j,0);
                auto const u1 = sample(v,first[0]+i,first[1]+j,1);
                for (int d = 0; d < 2; ++d)
                    vel[d] -= w[0][i] * w[1][j] * ((1+b)*u0[beta+d]-b*u1[beta+d]);
            }
        return vel;
    }

    // Rebuild the first-order reduction each stage. Differentiate alpha and
    // W directly and apply the chain rule before calling the library RHS.
    template <class Coupling = Vacuum>
    Cell rate(Cell const *v, Index pos, Constraints *diag = nullptr, Coupling const &matter = {}) const {
        State u{};
        Gradient du{};
        std::copy(v->begin(), v->end(), u.begin());
        Cell extra{};
        for (int a = 0; a < 3; ++a) {
            int const s = stride[a];
            double const inv = map(pos[a]).inv;
            double const speed = u[beta+a];
            for (int f = 0; f < A; ++f) {
                double const l3 = v[-3*s][f], l2 = v[-2*s][f], l = v[-s][f];
                double const r3 = v[3*s][f], r2 = v[2*s][f], r = v[s][f];
                double const c = v[0][f];
                du[a][f] = (l2-r2 + 8*(r-l)) * (inv/12);
                // Difference between biased and centered fourth-order derivatives.
                double const bias = speed >= 0 ? (r3-l2)+5*(l-r2)+10*(r-c)
                                               : (l3-r2)+5*(r-l2)+10*(l-c);
                double const ko = (r3+l3)-6*(r2+l2)+15*(r+l)-20*c;
                extra[f] += inv * (std::abs(speed)*bias/12 + .32*ko/64);
            }
            u[A+a] = du[a][lapse] / u[lapse];
            u[P+a] = du[a][W] / u[W];
            for (int i = 0; i < 3; ++i) u[B(a,i)] = du[a][beta+i];
            for (int f = 0; f < 6; ++f) u[D(a,0,0)+f] = .5*du[a][f];
        }

        for (int a = 0; a < 3; ++a) {
            int const s = stride[a];
            auto const ma = map(pos[a]);
            for (int b = a; b < 3; ++b) {
                std::array<double,firstPde> dd{};
                if (a == b) {
                    for (int f = 0; f < firstPde; ++f) {
                        double const d2 = (16*(v[s][f]+v[-s][f])-30*v[0][f]
                            -v[2*s][f]-v[-2*s][f])/12;
                        dd[f] = (d2 - ma.second * du[a][f]) * ma.inv * ma.inv;
                    }
                } else {
                    int const t = stride[b];
                    double const weight = ma.inv * map(pos[b]).inv / 144;
                    for (int f = 0; f < firstPde; ++f) {
                        auto const diff = [&](int i) {
                            return v[i-2*t][f]-v[i+2*t][f]+8*(v[i+t][f]-v[i-t][f]);
                        };
                        dd[f] = weight * (8*(diff(s)-diff(-s)) + diff(-2*s)-diff(2*s));
                    }
                }
                du[a][A+b] = du[b][A+a] = dd[lapse]/u[lapse]-u[A+a]*u[A+b];
                du[a][P+b] = du[b][P+a] = dd[W]/u[W]-u[P+a]*u[P+b];
                for (int i = 0; i < 3; ++i)
                    du[a][B(b,i)] = du[b][B(a,i)] = dd[beta+i];
                for (int f = 0; f < 6; ++f)
                    du[a][D(b,0,0)+f] = du[b][D(a,0,0)+f] = .5*dd[f];
            }
            du[a][lapse] = u[A+a];
            du[a][W] = u[P+a];
        }
        u[lapse] = std::log(u[lapse]);
        u[W] = std::log(u[W]);
        if (diag) {
            if constexpr (std::is_same_v<Coupling, Vacuum>) {
                *diag = constraints(u, du);
            } else {
                State unused{};
                matter(unused, u, du, gauge, diag);
            }
            return {};
        }
        // For binaries in orbit, retain damping where the lapse collapses
        // (Alic et al., arXiv:1307.7391, Eq. 27).
        auto p = gauge;
        if (lo != 0) {
            p.k3 = 1;
            p.k1 /= v[0][lapse];
        }
        auto f = rhs(u, du, p);
        matter(f, u, du, p, nullptr);
        for (int i = 0; i < A; ++i) extra[i] += f[i] * ((i == lapse || i == W) ? v[0][i] : 1);
        return extra;
    }
};

} // namespace movie
