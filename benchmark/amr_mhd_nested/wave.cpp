// Three-dimensional static refinement study, single application thread.
#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <limits>
#include <numbers>
#include <stdexcept>
#include <string>
#include <vector>

#include "amr_mhd.hpp"
#include "mhd_problems.hpp"
#include "norms.hpp"
#include "options.hpp"

using Grid = amr::MHD<3, 3>;
using Clock = std::chrono::steady_clock;

Grid::Layout nested(int n, int depth) {
    Grid::Layout patches;
    amr::Region<3> box(n);
    for (int l = 0; l < depth; ++l) {
        int const half = n/2;
        amr::PointD<3> a, b;
        a.fill(((n << l) - half)/2);
        b.fill(a[0] + half);
        amr::Region<3> const interior(a,b);
        for (auto const &slab : amr::subtract(box,interior))
            patches.push_back({l,slab});
        box = amr::refine(interior);
    }
    patches.push_back({depth,box});
    return patches;
}

void report(Grid const &g, double t, int cycles, long long fine, long long updates,
    std::array<double,8> const &initial, char const *status, bool norms) {
    if (norms)
        convergence::report(g, t);
    double wave = 0, density = 0, minP = 1e30, minRho = minP;
    int worst = 0;
    for (std::size_t p = 0; p < g.size(); ++p) {
        auto const &region = g.region(p);
        auto const &data = g.state(p);
        double const h = 1.0/(g.baseWidth() << region.level);
        forEach(region.box,[&](auto const &point) {
            Grid::State u;
            auto const i = region.box.flatten(point);
            for (int f = 0; f < 9; ++f)
                u[f] = data[f][0][i];
            std::array<double,3> x;
            for (int d = 0; d < 3; ++d)
                x[d] = (point[d]+.5)*h;
            auto const delta = mhd::alfvenCellError(u,x,h,t);
            wave += h*h*h*delta.wave;
            density += h*h*h*delta.density;
            minRho = std::min(minRho,u.getDensity());
            if (u.getPressure() < minP) {
                minP = u.getPressure();
                worst = region.level;
            }
        });
    }
    auto const total = g.totals();
    double drift = 0;
    for (int f = 0; f < 8; ++f)
        drift = std::max(drift,std::abs(total[f]-initial[f]));
    std::printf("status=%s time=%.16g cycles=%d fine_steps=%lld updates=%lld "
                "wave=%.13g density=%.13g divergence=%.13g jump=%.13g "
                "mass=%.16g energy=%.16g drift=%.9g min_rho=%.10g min_p=%.10g p_level=%d\n",
        status,t,cycles,fine,updates,wave,density,g.maxMagneticDivergence(),
        g.maxNormalJump(),total[3],total[4],drift,minRho,minP,worst);
    std::fflush(stdout);
}

int main(int argc, char **argv) {
    if (argc < 5) return 1;
    int const n = std::stoi(argv[1]), depth = std::stoi(argv[2]);
    bool const sub = std::stoi(argv[3]);
    double const stop = std::stod(argv[4])/std::numbers::sqrt3;
    int const sample = argc > 5 ? std::stoi(argv[5]) : 0;
    bool const hll = argc > 6 && std::stoi(argv[6]);
    double const cap = argc > 7 ? std::stod(argv[7]) : 1.;
    // An optional intermediate output (in periods) enables field norms.
    bool const norms = argc > 8;
    double const mid = norms ? std::stod(argv[8])/std::numbers::sqrt3 : stop;
    if (n%2 || n < 8 || depth < 0 || depth > 3 || !(stop > 0) || !(cap > 0) ||
        (norms && (n%4 || !(mid > 0 && mid <= stop))))
        return 1;
    globalOptions.hydro.mhdCleaning = MhdCleaning::ct;
    globalOptions.hydro.mhdSolver = hll ? RiemannSolver::hll : RiemannSolver::hlld;
    auto const mode = sub ? amr::TimeStepping::subcycle : amr::TimeStepping::synchronized;
    Grid g(n,depth,amr::LayoutMode::patch,2);
    g.initialize([](auto const &x) { return mhd::alfvenWave3D(x); },
                 [](auto const &x) { return mhd::alfvenPotential(x); },
                 mhd::alfvenBackground<3>, false);
    auto const initial = g.totals();
    if (depth && !g.regrid(nested(n,depth)))
        return 1;
    std::array<int,4> count{};
    for (std::size_t p = 0; p < g.size(); ++p) {
        auto const &[l,box] = g.region(p);
        count[l] += box.volume();
        std::printf("patch %d %d %d %d %d %d %d\n",l,box.lowerBound(0),box.lowerBound(1),
            box.lowerBound(2),box.upperBound(0),box.upperBound(1),box.upperBound(2));
    }
    std::printf("n=%d depth=%d sub=%d solver=%s stop=%.16g cap=%.12g patches=%zu "
                "cells=%zu mixed=%zu l0=%d l1=%d l2=%d l3=%d\n",
        n,depth,sub,hll?"hll":"hlld",stop,cap,g.size(),g.cells(),g.coarseFineFaces(),
        count[0],count[1],count[2],count[3]);
    double t = 0;
    long long fine = 0, updates = 0;
    int cycles = 0;
    report(g,t,cycles,fine,updates,initial,"initial",norms);
    auto const start = Clock::now();
    try {
        while (t < stop) {
            double const target = std::min(t < mid ? mid : stop,t+cap);
            double const dt = g.advance(t,target,mode);
            t = dt == target - t ? target : t + dt;
            fine += g.lastFineSteps();
            updates += g.lastCellUpdates();
            ++cycles;
            if (t < stop && (t == mid || (sample && cycles % sample == 0)))
                report(g,t,cycles,fine,updates,initial,"progress",norms);
        }
    } catch (std::exception const &e) {
        std::fprintf(stderr,"failure %s\n",e.what());
        report(g,t,cycles,fine,updates,initial,"failed",norms);
        return 2;
    }
    if (!sample && !norms)
        std::printf("advance_s=%.9f\n",std::chrono::duration<double>(Clock::now()-start).count());
    report(g,t,cycles,fine,updates,initial,"complete",norms);
}
