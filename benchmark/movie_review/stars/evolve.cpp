// Three self-gravitating BSk24 movie experiments, G=c=M_sun=1.
#include <algorithm>
#include <array>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

#include "initial.hpp"

namespace stars {

struct Ledger {
    double massChange{}, energyChange{}, boundary{};
};

struct Model {
    Mesh m;
    Grid g, work, dg;
    Gas u, stage, q, du;
    std::vector<Ledger> correction;
    Ledger sum{};
    double const dt, sep, momentum, symmetry;
    std::string const output;

    Model(int n, double h, double length, double distance, double py, double cfl, std::string file)
        : m(n,h,length,py != 0), g(m.blank()), work(m.blank()), dg(m.blank()), u(g.size()),
          stage(u.size()), q(u.size()), du(u.size()), correction(2*n*n),
          dt(cfl*h), sep(distance), momentum(py), symmetry(py ? 4 : 8), output(file) {
        m.gauge.eta = 1/(distance ? 2.8 : 1.4);
        m.gauge.k1 = .1*m.gauge.eta;
        m.gauge.validate();
        std::cerr << std::setprecision(11);
        Initial(m,distance,py).prepare(g,u);
        work = g; // copy fixed outer metric data
    }

    void sources(Grid &a, Gas &b, double weight) {
        m.mirror(a);
        int bad = 0;
#ifdef _OPENMP
#pragma omp parallel for schedule(static) reduction(|:bad)
#endif
        for (int k = 0; k < m.n; ++k) {
            Ledger report;
            for (int j = 0; j < m.n; ++j)
                for (int i = m.lo; i < m.n; ++i) try {
                    int const t = m.id(i,j,k);
                    double dm = 0., de = 0.;
                    dg[t] = m.rate(&a[t], {i,j,k}, nullptr, Source{b[t],q[t],du[t],dm,de});
                    if (dm != 0 || de != 0) {
                        double const dv = width(m,i)*width(m,j)*width(m,k);
                        report.massChange += dv*dm;
                        report.energyChange += dv*de;
                    }
                } catch (std::exception const &e) {
#ifdef _OPENMP
#pragma omp critical
#endif
                    if (!bad) {
                        std::cerr << "cell " << i << ' ' << j << ' ' << k << ' ' << e.what() << '\n';
                        bad = 1;
                    }
                }
            correction[k] = report;
        }
        if (bad) throw std::runtime_error("matter or spacetime failure");
        for (int k = 0; k < m.n; ++k) {
            sum.massChange += weight*symmetry*correction[k].massChange;
            sum.energyChange += weight*symmetry*correction[k].energyChange;
        }
        mirror(m,q);
    }

    // Share each HLL flux between both adjacent cells. Distinct transverse
    // lines own disjoint updates, with deterministic boundary bookkeeping.
    void divergence(Grid const &a, int d, double weight) {
        int const x = (d+1)%3, y = (d+2)%3;
        Index const low{m.lo,0,0};
        int const nx = m.n-low[x], lines = (m.n-low[y])*nx, stride = m.stride[d];
        int bad = 0;
#ifdef _OPENMP
#pragma omp parallel for schedule(static) reduction(|:bad)
#endif
        for (int line = 0; line < lines; ++line) try {
            Index p = low;
            p[x] += line%nx;
            p[y] += line/nx;
            int t = m.id(p[0],p[1],p[2]);
            U left = flux(m,a,q,t,d,p[d]);
            double const first = left[mass];
            for (int i = p[d]; i < m.n; ++i, t += stride) {
                U const right = flux(m,a,q,t+stride,d,i+1);
                double const inv = 1/width(m,i);
                for (int f = 0; f < 5; ++f) du[t][f] -= (right[f]-left[f])*inv;
                left = right;
            }
            correction[line].boundary = (left[mass]-first)*width(m,p[x])*width(m,p[y]);
        } catch (std::exception const &) {
            bad = 1;
        }
        if (bad) throw std::runtime_error("flux failure");
        for (int line = 0; line < lines; ++line)
            sum.boundary += dt*weight*symmetry*correction[line].boundary;
    }

    void record(int step) {
        std::ofstream out;
        out.exceptions(std::ios::failbit | std::ios::badbit);
        out.open(output+"."+std::to_string(step),std::ios::binary);
        double const header[]{double(m.n),double(m.lo),m.h,m.edge,dt*step,sep,momentum};
        out.write(reinterpret_cast<char const *>(header),sizeof header);
        double high = 0, amin = 1, h2 = 0, m2 = 0, count = 0, baryons = 0;
        double xx = 0, xy = 0, heat = 0;
        for (int k = 0; k < m.n; ++k)
            for (int j = 0; j < m.n; ++j)
                for (int i = m.lo; i < m.n; ++i) {
                    int const t = m.id(i,j,k);
                    auto const &v = q[t];
                    auto const &c = g[t];
                    auto const &b = u[t];
                    double const dv = symmetry*width(m,i)*width(m,j)*width(m,k);
                    high = std::max(high,v[mass]);
                    amin = std::min(amin,c[lapse]);
                    baryons += dv*b[mass];
                    if (v[mass] > 100*floorRho) {
                        xx += dv*b[mass]*(m.x(i)*m.x(i)-m.x(j)*m.x(j));
                        if (m.lo) xy += 2*dv*b[mass]*m.x(i)*m.x(j);
                        heat += dv*b[mass]*v[tau]/((eos.gamma-1)*v[mass]);
                    }
                    if (k == 0) {
                        double const slice[]{v[mass],v[tau],c[lapse],v[0],v[1],c[K],c[W]};
                        out.write(reinterpret_cast<char const *>(slice),sizeof slice);
                    }
                    if (std::max({std::abs(m.x(i)),m.x(j),m.x(k)}) < 9.+sep/2) {
                        Constraints chk;
                        U tmp = b, prim{}, src{};
                        double dm = 0, de = 0;
                        m.rate(&c,{i,j,k},&chk,Source{tmp,prim,src,dm,de});
                        h2 += dv*chk.hamiltonian*chk.hamiltonian;
                        for (auto val : chk.momentum) m2 += dv*val*val;
                        count += dv;
                    }
                }
        out.close();
        if (!std::isfinite(baryons+h2+m2+high+heat+amin)) throw std::runtime_error("invalid diagnostics");
        std::cout << step << ' ' << dt*step << ' ' << high << ' ' << amin << ' ' << baryons << ' '
                  << sum.massChange << ' ' << sum.boundary << ' ' << sum.energyChange << ' '
                  << std::sqrt(h2/count) << ' ' << std::sqrt(m2/count) << ' ' << xx << ' '
                  << xy << ' ' << heat << ' ' << q[m.id(0,0,0)][mass] << std::endl;
    }

    void run(int steps, int cadence) {
        std::cout << std::setprecision(15) << "# step time peak lapse baryons floor out energy H M quad ReIm heat center\n";
        for (int it = 0; it <= steps; ++it) {
            for (int rk = 0; rk < 3; ++rk) {
                auto &a = rk ? work : g;
                auto &b = rk ? stage : u;
                sources(a,b,rk == 0 ? 1. : rk == 1 ? 1./6 : 2./3);
                if (!rk && (it%cadence == 0 || it == steps)) record(it);
                if (it == steps) return;
                for (int d = 0; d < 3; ++d) divergence(a,d,rk == 2 ? 2./3 : 1./6);
                double const w = rk == 0 ? 1. : rk == 1 ? .25 : 2./3;
                int bad = 0;
#ifdef _OPENMP
#pragma omp parallel for schedule(static) reduction(|:bad)
#endif
                for (int k = 0; k < m.n; ++k)
                    for (int j = 0; j < m.n; ++j)
                        for (int i = m.lo; i < m.n; ++i) try {
                            int const t = m.id(i,j,k);
                            State cell{};
                            for (int f = 0; f < A; ++f) {
                                cell[f] = (1-w)*g[t][f]+w*(a[t][f]+dt*dg[t][f]);
                                if (!std::isfinite(cell[f])) throw std::runtime_error("nonfinite metric");
                            }
                            if (cell[lapse] <= 0 || cell[W] <= 0)
                                throw std::runtime_error("loss of positivity");
                            project(cell);
                            std::copy_n(cell.begin(),A,work[t].begin());
                            for (int f = 0; f < 5; ++f)
                                stage[t][f] = (1-w)*u[t][f]+w*(b[t][f]+dt*du[t][f]);
                        } catch (std::exception const &) {
                            bad = 1;
                        }
                if (bad) throw std::runtime_error("invalid RK stage");
            }
            g.swap(work);
            u.swap(stage);
        }
    }
};
} // namespace stars

int main(int argc, char **argv) try {
    if (argc != 10) throw std::invalid_argument("prefix n h edge distance py steps cadence CFL");
    int const n = std::stoi(argv[2]), steps = std::stoi(argv[7]), cadence = std::stoi(argv[8]);
    double const h = std::stod(argv[3]), length = std::stod(argv[4]), distance = std::stod(argv[5]);
    double const py = std::stod(argv[6]), cfl = std::stod(argv[9]);
    if (!(n >= 12 && n <= 128 && h > 0 && length >= n*h && distance >= 0 && py >= 0 &&
          (py == 0 || distance > 0) && distance+16 < 2*length && steps >= 0 &&
          cadence > 0 && cfl > 0 && cfl <= .4)) throw std::invalid_argument("invalid setup");
    stars::Model sim(n,h,length,distance,py,cfl,argv[1]);
    sim.run(steps,cadence);
} catch (std::exception const &e) {
    std::cerr << e.what() << '\n';
    return 1;
}
