#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <iomanip>
#include <stdexcept>
#include <string>
#include <vector>

#include "fo_ccz4_dg.hpp"
#include "kerr_schild.hpp"
#include "options.hpp"
#include "problems.hpp"

namespace fo_ccz4::kerr_schild {
namespace {

// Shift the whole box off the singularity. The same map serves volume
// nodes, exterior face traces and the independent reference evaluation.
Data exact(Vector x, double spin) {
    for (auto &v : x) {
        v += 1;
    }
    return sample(x, spin);
}

struct Stationary : Vacuum {
    struct Parameters : fo_ccz4::Parameters {
        double spin;
        std::vector<Slicing> const &reference;
    };

    // The stationary convergence benchmark in Sec. IV.D uses Rusanov.
    static constexpr int firstFaceField = 0;

    static Fluctuations fluctuations(State const &l, State const &r, int d, Parameters const &p) {
        return fo_ccz4::fluctuations(l, r, d, p, Viscosity::rusanov);
    }

    static State rhsAt(State const &u, Gradient const &du, Parameters const &p, std::size_t node) {
        return stationaryRhs(u, du, p.reference[node]);
    }

    static State exterior(Vector const &x, Parameters const &p) {
        return exact(x, p.spin).state;
    }
};

struct Settings {
    double spin;
    int cells, order;
    double finalTime, cfl, length = 4;
    int interval = 0;
    std::ofstream *history = nullptr;
};

double square(double x) {
    return x * x;
}

template <int N>
Errors measure(Dg<3, N, Stationary> const &grid, Settings const &s) {
    Errors e;
    grid.forEachNodeWithGradient([&](Vector const &x, State const &u, double w, Gradient const &du) {
        auto const reference = exact(x, s.spin).state;
        auto const c = constraints(u, du);
        for (std::size_t i = 0; i < u.size(); ++i) {
            e.fields += w * square(u[i] - reference[i]);
        }
        e.lapse += w * square(std::exp(u[logAlpha]) - std::exp(reference[logAlpha]));
        e.conformalFactor += w * square(std::exp(u[logPhi]) - std::exp(reference[logPhi]));
        e.traceK += w * square(u[K] - reference[K]);
        e.hamiltonian += w * square(c.hamiltonian);
        for (int i = 0; i < 3; ++i) {
            e.shift += w * square(u[beta + i] - reference[beta + i]);
            e.momentum += w * square(c.momentum[i]);
        }
    });
    // Coordinate-volume L2 norms. Sum components before taking the root.
    for (double *value : {&e.lapse, &e.shift, &e.conformalFactor, &e.traceK,
             &e.fields, &e.hamiltonian, &e.momentum}) {
        if (!std::isfinite(*value)) {
            throw std::runtime_error("Nonfinite Kerr-Schild diagnostics");
        }
        *value = std::sqrt(*value);
    }
    return e;
}

void record(std::ofstream &out, Result const &r) {
    auto const &e = r.final;
    out << r.steps << ',' << r.time << ',' << e.lapse << ',' << e.shift << ','
        << e.conformalFactor << ',' << e.traceK << ',' << e.fields << ','
        << e.hamiltonian << ',' << e.momentum << '\n';
}

template <int N>
Result solve(Settings const &s) {
    // Keep just K0 and its three derivatives per node. No second metric grid.
    std::vector<Slicing> reference;
    Stationary::Parameters const p{gauge(), s.spin, reference};
    Dg<3, N, Stationary> grid(s.cells, p, {s.length, false});
    std::size_t const width = std::size_t(s.cells) * N;
    reference.reserve(width * width * width);
    grid.initialize([&](Vector const &x) {
        auto const data = exact(x, s.spin);
        reference.push_back(data.slicing);
        return data.state;
    });
    Result r;
    r.initial = r.final = measure(grid, s);
    if (s.history) {
        *s.history << std::setprecision(17)
            << "step,t,lapse_l2,shift_l2,phi_l2,K_l2,state_l2,hamiltonian_l2,momentum_l2\n";
        record(*s.history, r);
    }
    while (r.time < s.finalTime) {
        double const dt = std::min(grid.stableStep(s.cfl), s.finalTime - r.time);
        if (!(r.time + dt > r.time)) {
            throw std::runtime_error("Kerr-Schild timestep underflow");
        }
        grid.step(dt);
        r.time += dt;
        ++r.steps;
        if (r.time >= s.finalTime || (s.history && s.interval > 0 && r.steps % s.interval == 0)) {
            r.final = measure(grid, s);
            if (s.history) {
                record(*s.history, r);
            }
        }
    }
    return r;
}

Result dispatch(Settings const &s) {
    if (!(s.finalTime > 0 && std::isfinite(s.finalTime) && std::abs(s.spin) < 1)) {
        throw std::invalid_argument("Kerr-Schild requires a positive finite time and |spin| < 1");
    }
    switch (s.order) {
    case 2:
        return solve<2>(s);
    case 3:
        return solve<3>(s);
    case 4:
        return solve<4>(s);
    default:
        throw std::invalid_argument("Kerr-Schild requires grid.order 2, 3 or 4");
    }
}

} // namespace

Result evolve(double spin, int cells, int order, double finalTime, double cfl) {
    return dispatch({spin, cells, order, finalTime, cfl});
}

} // namespace fo_ccz4::kerr_schild

namespace problems {

void runKerrSchild(Run const &run) {
    double const spin = run.name == "kerr" ? 0.9 : 0.;
    std::ofstream out;
    if (run.output) {
        out.exceptions(std::ios::failbit | std::ios::badbit);
        out.open(std::string(run.name) + ".csv");
    }
    auto const r = fo_ccz4::kerr_schild::dispatch({spin, run.width, run.order, run.finalTime,
        0.25, getOptions().grid.boxLength, run.outputEvery, run.output ? &out : nullptr});
    if (out.is_open()) {
        out.close();
    }
    auto const &e = r.final;
    std::printf("%s steps=%zu t=%.12g mass=1 spin=%.12g lapse_l2=%.12g shift_l2=%.12g"
                " phi_l2=%.12g K_l2=%.12g state_l2=%.12g hamiltonian_l2=%.12g momentum_l2=%.12g\n",
        spin == 0 ? "schwarzschild" : "kerr", r.steps, r.time, spin, e.lapse, e.shift,
        e.conformalFactor, e.traceK, e.fields, e.hamiltonian, e.momentum);
}

} // namespace problems
