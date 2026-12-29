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
#include "mesh.hpp"

namespace {

using namespace movie;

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
