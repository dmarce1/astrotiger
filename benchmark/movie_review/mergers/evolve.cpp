// Vacuum binary movie driver. Cartesian physical components on a stretched,
// inertial mesh. See README.md for measurements and scope.
#include <algorithm>
#include <array>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

#include "fo_ccz4.hpp"
#include "bowen.hpp"

namespace {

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
    Cell rate(Cell const *v, Index pos, Constraints *diag = nullptr) const {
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
            *diag = constraints(u, du);
            return {};
        }
        // For binaries in orbit, retain damping where the lapse collapses
        // (Alic et al., arXiv:1307.7391, Eq. 27).
        auto p = gauge;
        if (lo != 0) {
            p.k3 = 1;
            p.k1 /= v[0][lapse];
        }
        auto const f = rhs(u, du, p);
        for (int i = 0; i < A; ++i) extra[i] += f[i] * ((i == lapse || i == W) ? v[0][i] : 1);
        return extra;
    }
};

void record(Mesh const &m, Grid const &v, std::string const &file,
            int step, Track track, double t) {
    std::ofstream out;
    out.exceptions(std::ios::failbit | std::ios::badbit);
    out.open(file + "." + std::to_string(step), std::ios::binary);
    double const header[]{double(m.n), double(m.lo), m.h, m.edge, t, track[0], track[1]};
    out.write(reinterpret_cast<char const *>(header), sizeof header);
    double ham = 0, mom = 0, amin = 1, kmax = 0;
    int count = 0;
    for (int k = 0; k < m.n; ++k)
        for (int j = 0; j < m.n; ++j)
            for (int i = m.lo; i < m.n; ++i) {
                auto const &c = v[m.id(i,j,k)];
                float data[15]{float(c[W]), float(c[K])};
                for (int f = 0; f < 6; ++f) {
                    data[2+f] = float(c[f]);
                    data[8+f] = float(c[firstPde+f]);
                }
                data[14] = float(c[lapse]);
                out.write(reinterpret_cast<char const *>(data), sizeof data);
                amin = std::min(amin, c[lapse]);
                kmax = std::max(kmax, std::abs(c[K]));
                double const r2 = m.x(i)*m.x(i) + m.x(j)*m.x(j) + m.x(k)*m.x(k);
                if (r2 < 2.25 || r2 > 9) continue;
                Constraints check;
                m.rate(&c,{i,j,k},&check);
                ham += check.hamiltonian * check.hamiltonian;
                for (auto p : check.momentum) mom += p*p;
                ++count;
            }
    out.close();
    if (!count || !std::isfinite(ham+mom)) throw std::runtime_error("constraint shell");
    std::cout << step << ' ' << t << ' ' << track[0] << ' ' << track[1] << ' '
              << amin << ' ' << kmax << ' ' << std::sqrt(ham/count) << ' '
              << std::sqrt(mom/count) << std::endl;
}

void run(Mesh const &m, double halfsep, double mass, double momentum,
         int steps, int cadence, double dt, std::string const &prefix) {
    Grid v = m.blank();
    Track p{halfsep, 0};
    BowenYork const data(m.n, m.h, m.edge, halfsep, mass, momentum);
    std::cerr << std::setprecision(12) << "sweeps " << data.sweeps
              << " residual " << data.residual << " ADM " << data.adm << '\n';
    for (int k = 0; k < m.n+pad; ++k)
        for (int j = 0; j < m.n+pad; ++j)
            for (int i = m.lo ? m.lo-pad : 0; i < m.n+pad; ++i) {
                Cell &u = v[m.id(i,j,k)];
                u[0] = u[3] = u[5] = 1;
                auto const limit = [&](int l) { return std::clamp(l, -m.n, m.n-1); };
                auto const [w, a] = data.initial(limit(i), limit(j), limit(k));
                u[W] = u[lapse] = w;
                std::copy(a.begin(), a.end(), u.begin()+firstPde);
            }

    // Constant initial exterior ghost data. The useful central interval
    // must be short enough that the outside cannot drive the measured signal.
    Grid stage = v, next = v;
    std::cout << std::setprecision(12) << "# step t x y minAlpha maxAbsK rmsH rmsM\n";
    for (int it = 0; it <= steps; ++it) {
        m.mirror(v);
        if (it % cadence == 0 || it == steps) record(m,v,prefix,it,p,it*dt);
        if (it == steps) break;
        Track track = p;
        // Shu-Osher SSPRK3. Update the other puncture by exact pi symmetry.
        for (int rk = 0; rk < 3; ++rk) {
            if (rk) m.mirror(stage);
            Grid const &src = rk ? stage : v;
            double const w = rk == 0 ? 1. : rk == 1 ? .25 : 2./3;
            auto const vel = m.velocity(src,track);
            for (int d = 0; d < 2; ++d)
                track[d] = (1-w)*p[d] + w*(track[d]+dt*vel[d]);
            // Shared-memory parallelism only. Every cell reads the same
            // immutable old stage. No floating-point reductions or messages.
            int failed = 0;
#ifdef _OPENMP
#pragma omp parallel for schedule(static) reduction(|:failed)
#endif
            for (int k = 0; k < m.n; ++k)
                for (int j = 0; j < m.n; ++j)
                    for (int i = m.lo; i < m.n; ++i) try {
                        int const id = m.id(i,j,k);
                        Cell const rate = m.rate(&src[id], {i,j,k});
                        State u{};
                        for (int f = 0; f < A; ++f) {
                            u[f] = (1-w)*v[id][f] + w*(src[id][f] + dt*rate[f]);
                            if (!std::isfinite(u[f])) throw std::runtime_error("invalid update");
                        }
                        if (u[lapse] <= 0 || u[W] <= 0)
                            throw std::runtime_error("invalid lapse/W");
                        project(u);
                        std::copy_n(u.begin(), A, next[id].begin());
                    } catch (std::exception const &) {
                        failed = 1;
                    }
            if (failed) throw std::runtime_error("failed metric, lapse or W update");
            stage.swap(next);
        }
        v.swap(stage);
        p = track;
    }
}

} // namespace

int main(int argc, char **argv) try {
    if (argc != 11)
        throw std::invalid_argument("prefix n h edge halfsep m py steps cadence CFL");
    int const n = std::stoi(argv[2]), steps = std::stoi(argv[8]), cadence = std::stoi(argv[9]);
    double const h = std::stod(argv[3]), edge = std::stod(argv[4]), sep = std::stod(argv[5]);
    double const mass = std::stod(argv[6]), py = std::stod(argv[7]), cfl = std::stod(argv[10]);
    if (!(n >= 12 && n <= 128 && h > 0 && edge >= n*h && mass > 0 && sep > 0 &&
          sep < edge && steps >= 0 && cadence > 0 && cfl > 0 && cfl <= .5))
        throw std::invalid_argument("invalid binary configuration");
    run(Mesh(n,h,edge,py != 0),sep,mass,py,steps,cadence,cfl*h,argv[1]);
} catch (std::exception const &e) {
    std::cerr << e.what() << '\n';
    return 1;
}
