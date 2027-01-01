// Native relativistic AMR, one locality. Units G=c=M_sun=1.
#include <algorithm>
#include <array>
#include <charconv>
#include <cmath>
#include <cstddef>
#include <fstream>
#include <functional>
#include <iomanip>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>
#include <string_view>

#include "adaptive_initial.hpp"

namespace stars::adaptive {

struct Run {
    std::string prefix;
    Box box;
    int n, frames, regrid;
    double cadence, cfl;
    bool single, audit, padded, frozen;
    int workers;

    double h(int level) const { return box.length/(box.width << level); }
};

template<class T>
T number(std::string_view token) {
    T value{};
    auto const end = token.data()+token.size();
    auto const result = std::from_chars(token.data(),end,value);
    if (result.ec != std::errc{} || result.ptr != end)
        throw std::invalid_argument("Expected a complete number");
    return value;
}

Run parse(int argc, char **argv) {
    if (argc < 11) throw std::invalid_argument(
        "prefix width levels length ctt_n frames regrid output_dt CFL orbit|single "
        "[--audit-restriction|--padded-seed] [--shift=driver|frozen] [--workers=N]");
    Run r{argv[1],{number<int>(argv[2]),number<int>(argv[3]),2,number<double>(argv[4]),true,false},
        number<int>(argv[5]),number<int>(argv[6]),number<int>(argv[7]),number<double>(argv[8]),
        number<double>(argv[9]),std::string_view(argv[10]) == "single",false,false,false,1};
    bool shift = false, workers = false;
    for (int i = 11; i < argc; ++i) {
        std::string_view const option = argv[i];
        if (option == "--audit-restriction" && !r.audit) r.audit = true;
        else if (option == "--padded-seed" && !r.padded) r.padded = true;
        else if (!shift && (option == "--shift=frozen" || option == "--shift=driver")) {
            shift = true;
            r.frozen = option == "--shift=frozen";
        } else if (!workers && option.starts_with("--workers=")) {
            workers = true;
            r.workers = number<int>(option.substr(10));
        } else throw std::invalid_argument("Unknown or repeated AMR option");
    }
    if (r.workers < 1 || r.workers > 256 || (order == 1 && r.workers != 1))
        throw std::invalid_argument("Invalid local worker count");
    if (shift && order != 3) throw std::invalid_argument("Shift controls require DG3");
    r.box.trackOutflow = true;
    if constexpr (order == 3) {
        if (r.audit) throw std::invalid_argument("Restriction audit is for the order-one control");
    }
    if (r.padded && (order != 3 || r.single))
        throw std::invalid_argument("Padded seed control requires a DG3 binary");
    if (r.prefix.empty() || (!r.single && std::string(argv[10]) != "orbit") ||
        r.box.width < 4 || r.box.width > 256 || r.box.levels < 0 || r.box.levels > 6 ||
        !(r.box.length >= 40 && r.box.length <= 4096 && r.h(r.box.levels) <= 3) ||
        r.n < 12 || r.n > 128 || r.frames < 1 || r.frames > 10000 || r.regrid < 0 ||
        !(r.cadence > 0 && r.cadence <= 20 && r.cfl > 0 && r.cfl <= 1))
        throw std::invalid_argument("invalid AMR setup");
    return r;
}

// Independent accounting on the *old* leaves, with the solver's isolated
// exterior trace. Each interior subface appears with both signs in the sum.
double outward(Solver const &solver, Run const &run) {
    double flux = 0;
    solver.visit([&](Position const &x, valencia::State const &u, double, int level) {
        double const dx = run.h(level);
        for (int d = 0; d < 3; ++d) {
            int const sign = int(x[d] > run.box.length-dx)-int(x[d] < dx);
            if (!sign) continue;
            valencia::Point const gas(u.geometry,u.fluid,eos);
            flux += sign*dx*dx*gas.flux(u.geometry,u.fluid,d)[mass];
        }
    });
    return flux;
}

double inventory(Solver const &solver) {
    double total = 0;
    solver.visit([&](auto const &, auto const &u, double dv, int) {
        total += u.fluid[mass]*dv;
    });
    return total;
}

struct Budget {
    double start{}, out{}, remap{};
    std::size_t splits{}, merges{};
    double minDt{}, maxDt{};
};

void record(Solver &solver, Run const &run, Budget &budget, int frame, int step, double t) {
    std::ofstream file;
    file.exceptions(std::ios::failbit | std::ios::badbit);
    file.open(run.prefix+"."+std::to_string(frame),std::ios::binary);
    double const header[]{double(run.box.width),double(run.box.levels),run.box.length,t,
        double(step),run.single ? 0. : separation,run.single ? 0. : momentum};
    file.write(reinterpret_cast<char const *>(header),sizeof header);
    // DG3 supplies nine traces from the element on the positive side
    // of the equator. Never average or interpolate across element faces.
    std::ofstream traces;
    std::array<double,22> face{};
    std::size_t faces = 0, cells = 0;
    if constexpr (order == 3) {
        traces.exceptions(std::ios::failbit | std::ios::badbit);
        traces.open(run.prefix+"."+std::to_string(frame)+".dg",std::ios::binary);
        traces.write(reinterpret_cast<char const *>(header),sizeof header);
    }
    double h2 = 0, m2 = 0, z2 = 0, r2 = 0, volume = 0, total = 0;
    double peak = 0, lapseMin = std::numeric_limits<double>::infinity(), midpoint = 0;
    double xx = 0, xy = 0, heat = 0, area = 0;
    int center = 0;
    std::size_t visited = 0;
    std::array<std::size_t,7> counts{};
    solver.inspect([&](Position x, valencia::State const &u, double dv, int level,
                       Gradient const &du, double) {
        // inspect visits every tensor node in order within an element.
        // Keep all quadrature weights (including distinct interface traces)
        // for integrals. Only the central node represents its footprint.
        int const node = int(visited++ % nodes);
        bool const middle = node == nodes/2;
        if (middle) ++counts[level];
        auto const &g = u.geometry;
        double const dx = run.h(level), dm = u.fluid[mass]*dv;
        for (auto &a : x) a -= run.box.length/2;
        total += dm;
        valencia::Point const gas(g,u.fluid,eos);
        auto const &v = gas.primitive;
        double const pth = std::max(0.,v.pressure-valencia::cold(v.rho).pressure);
        peak = std::max(peak,v.rho);
        lapseMin = std::min(lapseMin,gas.lapse);
        double const radius = std::max({std::abs(x[0]),std::abs(x[1]),std::abs(x[2])});
        if (order == 1 ? radius < dx : radius < .1*dx) {
            midpoint += v.rho;
            ++center;
        }
        if (radius < (run.single ? 9 : 19)) {
            auto const c = valencia::constraints(g,du,gas);
            volume += dv;
            h2 += dv*c.hamiltonian*c.hamiltonian;
            z2 += dv*g[theta]*g[theta];
            for (int d = 0; d < 3; ++d) {
                m2 += dv*c.momentum[d]*c.momentum[d];
                auto square = [](double v) { return v*v; };
                r2 += dv*(square(du[d][logAlpha]-g[A+d])+square(du[d][logPhi]-g[P+d]));
                for (int i = 0; i < 3; ++i) {
                    r2 += dv*square(du[d][beta+i]-g[B(d,i)]);
                    for (int j = i; j < 3; ++j)
                        r2 += dv*square(.5*du[d][metric(i,j)]-g[D(d,i,j)]);
                }
            }
        }
        if (v.rho > 100*floorRho) {
            xx += dm*(x[0]*x[0]-x[1]*x[1]);
            xy += dm*2*x[0]*x[1];
            heat += dm*pth/((eos.gamma-1)*v.rho);
        }
        if constexpr (order == 3) {
            // Tensor order x, y, z with z varying fastest. Index 12
            // gives the face center, 24 its final (x+,y+,z-) trace.
            if (node%3 == 0 && std::abs(x[2]) < 1.e-6*dx) {
                face[4+2*(node/3)] = v.rho;
                face[5+2*(node/3)] = pth;
                if (node == 12) {
                    face[0] = x[0];
                    face[1] = x[1];
                    face[2] = dx;
                    face[3] = level;
                }
                if (node == 24) {
                    traces.write(reinterpret_cast<char const *>(face.data()),sizeof face);
                    ++faces;
                }
            }
        }
        if (middle && x[2] > 0 && x[2] < dx) {
            ++cells;
            double const row[]{x[0],x[1],dx,double(level),v.rho,pth,gas.lapse,
                v.velocity[0],v.velocity[1],g[K],std::exp(g[logPhi])};
            file.write(reinterpret_cast<char const *>(row),sizeof row);
            area += dx*dx;
        }
    });
    file.close();
    if constexpr (order == 3) {
        traces.close();
        if (faces != cells) throw std::runtime_error("Incomplete Lobatto face sheet");
    }
    if (!frame) budget.start = total;
    double const balance = total-budget.start-solver.floorMass()+budget.out;
    if (!(visited == solver.cells()*nodes && peak > 100*floorRho && center == 8 && volume > 0 && lapseMin > 0 &&
          std::isfinite(h2+m2+z2+r2+heat+xx+xy+peak+midpoint+lapseMin) &&
          std::abs(area-run.box.length*run.box.length) < 1.e-9*area &&
          std::abs(balance) <= 1.e-9*budget.start))
        throw std::runtime_error("invalid slice, missing star or mass budget failure");
    std::cout << frame << ' ' << step << ' ' << t << ' ' << peak << ' ' << lapseMin << ' '
              << total << ' ' << solver.floorMass() << ' ' << budget.out << ' ' << balance << ' '
              << std::sqrt(h2/volume) << ' ' << std::sqrt(m2/volume) << ' ' << std::sqrt(z2/volume)
              << ' ' << std::sqrt(r2/volume) << ' ' << xx << ' ' << xy << ' ' << heat << ' '
              << midpoint/center << ' ' << solver.cells() << ' ' << solver.changes() << ' '
              << budget.remap << ' ' << budget.splits << ' ' << budget.merges;
    for (int i = 0; i <= run.box.levels; ++i) std::cout << ' ' << counts[i];
    std::cout << std::endl;
    if constexpr (order == 3) {
        std::cout << "# DG3 " << frame << ' ' << solver.updates() << ' ' << solver.limited() << ' '
                  << solver.retries() << ' ' << solver.rejectedCoarsenings() << ' ' << solver.floorEnergy()
                  << ' ' << budget.minDt << ' ' << budget.maxDt << std::endl;
    }
}

// Each 2^3 leaf block is exactly one child family. If its densitized
// average cannot be recovered in the restricted metric, the solver
// retains the fine data. Audit mode counts FV cases independently.
struct DensityTag {
    Run const &run;
    std::array<valencia::State const *,8> children{};
    std::array<int,3> parent{};
    unsigned seen = 0;
    bool candidate = true;
    std::size_t trials = 0, rejected = 0, cold = 0;

    int operator()(Position const &x, valencia::State const &u, int level) {
        double const d = u.fluid[mass];
        int const desired = d > 1.e-5 ? run.box.levels : (d < 5.e-6 ? 0 : level);
        // DG transfer uses the solver's own conservative projection and
        // positivity checks. The FV restriction guard below needs cell centers.
        if (!run.audit || !level) return desired;

        // Grid::tagged takes a block maximum. Supply any restriction
        // veto on the last member, independent of traversal within a block.
        unsigned child = 0;
        double const inv = (run.box.width << level)/run.box.length;
        for (int i = 0; i < 3; ++i) {
            int const cell = int(x[i]*inv);
            if (!seen) parent[i] = cell/2;
            if (cell/2 != parent[i]) throw std::logic_error("interleaved AMR families");
            child |= unsigned(cell%2) << i;
        }
        if (seen & (1u<<child)) throw std::logic_error("duplicate AMR child");
        children[child] = &u;
        candidate &= desired < level;
        seen |= 1u<<child;
        if (seen != 255) return desired;
        seen = 0;
        if (!candidate) {
            candidate = true;
            return desired;
        }

        // Match Grid::change exactly, including its child summation order.
        valencia::State mean{};
        for (auto const *v : children)
            for (std::size_t f = 0; f < mean.size(); ++f) mean[f] += (*v)[f]/8;
        fo_ccz4::project(mean.geometry);
        ++trials;
        if (valencia::admissible(mean.geometry,mean.fluid,eos)) return desired;
        ++rejected;
        // Classify rejections only for the explicit restriction audit.
        // The alternative recovery is read-only and never used in evolution.
        if (run.audit && valencia::admissible(mean.geometry,mean.fluid,eos,nullptr,true)) ++cold;
        return desired;
    }
};

template<class Grid>
void advance(Grid &solver, double dt, int workers) {
    if constexpr (order == 3) {
        if (workers > 1) return solver.stepLocal(dt,workers);
    }
    solver.step(dt);
}

void run(Run const &r) {
    if (r.box.block != 2) throw std::logic_error("expected dyadic two-cell blocks");
    DensityTag tag{r};
    auto params = parameters();
    params.gravity.frozenShift = r.frozen;
    if (r.single) {
        params.gravity.eta = 1/1.4;
        params.gravity.k1 = .1*params.gravity.eta;
    }
    Solver solver(r.box,params);
    if (r.single) {
        tov::Profile const star(eos,valencia::bsk24CentralDensity);
        solver.initialize([&](Position x) {
            for (auto &a : x) a -= r.box.length/2;
            auto const s = star.sample(x);
            auto const &g = s.geometry;
            return valencia::State{g,s.rho <= floorRho ? air(g) :
                valencia::fromPrimitive(g,{s.rho,{},s.pressure},eos)};
        },[&](Position x, auto const &, int level) {
            for (auto &a : x) a -= r.box.length/2;
            return std::hypot(x[0],x[1],x[2]) < star.radius()+std::sqrt(.75)*r.h(level)
                ? r.box.levels : 0;
        });
    } else initialize(solver,r.box,r.n,r.padded);
    std::cout << std::setprecision(17)
              << "# frame step t peak lapse mass floor out balance H M theta reduction xx xy heat"
                 " center cells changes max_remap net_grows net_shrinks cells_per_level\n";
    if constexpr (order == 3) {
        std::cout << "# setup " << (r.frozen ? "frozen" : "driver") << ' '
                  << r.n << ' ' << r.regrid << ' ' << r.cfl << ' ' << r.padded << '\n';
    }
    Budget b;
    int step = 0;
    double t = 0;
    record(solver,r,b,0,0,t);
    for (int frame = 1; frame <= r.frames; ++frame) {
        double const end = frame*r.cadence;
        bool first = true;
        while (t < end) {
            double const dt = std::min(end-t,solver.timestep(r.cfl));
            if (!(dt > 0 && t+dt > t)) throw std::runtime_error("CFL step underflow");
            if (first) b.minDt = b.maxDt = dt;
            first = false;
            b.minDt = std::min(b.minDt,dt);
            b.maxDt = std::max(b.maxDt,dt);
            if constexpr (order == 1) b.out += dt*outward(solver,r);
            try {
                advance(solver,dt,r.workers);
            } catch (...) {
                std::cerr << "evolution failed on step " << step+1 << " t " << t << " dt " << dt << '\n';
                throw;
            }
            if constexpr (order == 3) b.out = solver.outwardMass();
            else if (std::abs(b.out-solver.outwardMass()) > 1.e-12)
                throw std::runtime_error("Independent FV outer flux mismatch");
            t += dt;
            ++step;
            if (!r.regrid || !r.box.levels || step%r.regrid) continue;
            double const before = inventory(solver);
            double const floor = solver.floorMass();
            auto const cells = solver.cells();
            auto const prior = tag.rejected;
            bool changed;
            try {
                changed = solver.regrid(std::ref(tag));
            } catch (...) {
                std::cerr << "regrid failed after step " << step << " t " << t << " dt " << dt << '\n';
                throw;
            }
            if (changed) {
                double const delta = inventory(solver)-before;
                double const adjustment = solver.floorMass()-floor;
                double const error = std::abs(delta-adjustment);
                if constexpr (order == 3)
                    std::cout << "# remap " << step << ' ' << t << ' ' << cells << ' ' << solver.cells()
                              << ' ' << delta << ' ' << adjustment << ' ' << error << '\n';
                if (!(error <= 1.e-10*before)) throw std::runtime_error("nonconservative regrid");
                b.remap = std::max(b.remap,error);
                b.splits += solver.cells() > cells;
                b.merges += solver.cells() < cells;
            }
            if (r.audit && !prior && tag.rejected)
                std::cerr << "first invalid restricted state step " << step << " t " << t
                          << " dt " << dt << " vetoes " << tag.rejected << " cold " << tag.cold << '\n';
        }
        if (tag.seen) throw std::logic_error("incomplete AMR family");
        record(solver,r,b,frame,step,t);
    }
    if constexpr (order == 3) {
        if (!solver.updates()) throw std::runtime_error("No ADER-DG updates");
        return;
    }
    if (!r.audit) return;
    std::cerr << "low-density families " << tag.trials << " retained " << tag.rejected;
    std::cerr << " requiring cold correction " << tag.cold;
    std::cerr << '\n';
}

} // namespace stars::adaptive

int main(int argc, char **argv) try {
    std::cerr << std::setprecision(12);
    stars::adaptive::run(stars::adaptive::parse(argc,argv));
} catch (std::exception const &e) {
    std::cerr << "BSk24 leaf evolution: " << e.what() << '\n';
    return 1;
}
