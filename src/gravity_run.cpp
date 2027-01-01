#include <algorithm>
#include <array>
#include <bit>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <cstdlib>
#include <exception>
#include <fstream>
#include <iomanip>
#include <numeric>
#include <optional>
#include <span>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <utility>
#include <vector>

#ifdef OCTOII_DISTRIBUTED_GRAVITY
#include <hpx/hpx.hpp>
#include <hpx/serialization/array.hpp>
#include <hpx/serialization/string.hpp>
#include <hpx/serialization/vector.hpp>
#endif

#ifdef OCTOII_DISTRIBUTED_GRAVITY
#include "amr_apex.hpp"
#include "amr_collective_sequence.hpp"
#include "amr_collectives.hpp"
#include "amr_composite_poisson.hpp"
#include "amr_launch.hpp"
#include "amr_partition.hpp"
#include "amr_poisson.hpp"
#include "amr_static_gravity.hpp"
#include "amr_static_report.hpp"
#endif
#include "constants.hpp"
#ifdef OCTOII_DISTRIBUTED_GRAVITY
#include "distributed_fft.hpp"
#endif
#include "gravity.hpp"
#include "gravity_problem.hpp"
#include "options.hpp"
#include "problems.hpp"
#include "util.hpp"

namespace problems::static_gravity {

// Retain the full exponent range even if squaring a field overflows double.
struct Errors {
    long double ep = 0, np = 0, eg = 0, ng = 0;
    int cycles = 0;
    double residual = 0;
#ifdef OCTOII_DISTRIBUTED_GRAVITY
    // No allocation for a uniform solve. A mixed owner returns one report.
    std::vector<LeafReport> adaptive;
    double seconds = 0;
#endif

    void serialize(auto &ar, unsigned) {
        ar & ep & np & eg & ng & cycles & residual;
#ifdef OCTOII_DISTRIBUTED_GRAVITY
        ar & adaptive;
        if (!adaptive.empty()) ar & seconds;
#endif
    }
};

struct Example {
    int n, dimensions, order;
    double length, mass, G;
    gravity::Boundary boundary;
    bool output;
    gravity::Method method;
    int degree;
#ifdef OCTOII_DISTRIBUTED_GRAVITY
    std::string label{};
    int block = 0;
    bool tree = false, refined = false, composite = false, time = false;
#endif

    void serialize(auto &ar, unsigned) {
        ar & n & dimensions & order & length & mass & G & boundary & output & method & degree;
#ifdef OCTOII_DISTRIBUTED_GRAVITY
        ar & label;
        if (!label.empty()) ar & block & tree & refined & composite & time;
#endif
    }

    char const *mode() const {
        if (boundary == gravity::Boundary::periodic)
            return "periodic";
        return boundary == gravity::Boundary::james ? "james" : "multipole";
    }

    GravitySample sample(int i, int j, int k, double h) const {
        std::array<double, 3> const x{
            (i + 0.5 - 0.5 * n) * h, (j + 0.5 - 0.5 * n) * h,
            dimensions == 2 ? 0 : (k + 0.5 - 0.5 * n) * h};
        if (boundary == gravity::Boundary::periodic)
            return gravityWave(x, length, mass, G, dimensions);
        double const radius = 0.375 * length;
        return dimensions == 2 ? gravityDisk(x, length, radius, mass, G) :
                                 gravitySphere(x, radius, mass, G);
    }

    Errors evaluate(auto &solver, int first, int count, int rank, auto solve) const {
        bool const planar = dimensions == 2;
        double const h = length / n;
        auto const each = [&](auto visit) {
            std::size_t p = 0;
            for (int i = first; i < first + count; ++i)
                for (int j = 0; j < n; ++j)
                    for (int k = 0; k < (planar ? 1 : n); ++k)
                        visit(p++, i, j, k);
        };
        auto rho = solver.scalarSource();
        each([&](std::size_t p, int i, int j, int k) { rho[p] = sample(i, j, k, h).density; });
        solve(rho);
        // Open files only after every collective. Each slab is written at its owner.
        std::ofstream csv;
        if (output) {
            csv.exceptions(std::ios::badbit | std::ios::failbit);
            std::string path = std::string("gravity_") + mode();
            if (rank >= 0)
                path += "_rank" + std::to_string(rank);
            csv.open(path + ".csv");
            csv << std::setprecision(17)
                << (planar ? "x,y,rho,phi,gx,gy\n" : "x,y,z,rho,phi,gx,gy,gz\n");
        }
        Errors errors;
        each([&](std::size_t, int i, int j, int k) {
            auto const exact = sample(i, j, k, h);
            double const phi = solver.potential(i, j, k);
            auto const g = solver.acceleration(i, j, k);
            long double const reference = exact.potential;
            errors.ep += sqr(phi - reference);
            errors.np += sqr(reference);
            for (int d = 0; d < dimensions; ++d) {
                long double const acceleration = exact.acceleration[d];
                errors.eg += sqr(g[d] - acceleration);
                errors.ng += sqr(acceleration);
            }
            if (output) {
                csv << (i + 0.5) * h << ',' << (j + 0.5) * h;
                if (!planar)
                    csv << ',' << (k + 0.5) * h;
                csv << ',' << exact.density << ',' << phi << ',' << g[0] << ',' << g[1];
                if (!planar)
                    csv << ',' << g[2];
                csv << '\n';
            }
        });
        if (csv.is_open())
            csv.close();
        return errors;
    }
};

#ifdef OCTOII_DISTRIBUTED_GRAVITY
#include "amr_static_gravity.ipp"

Errors solveSlab(Example const &p) {
    if (!p.label.empty()) return solveAdaptive(p);
    if (p.method == gravity::Method::multigrid) {
        amr::distributed::IsolatedPoisson solver(p.n, p.length, p.G, p.degree);
        amr::distributed::Result report{};
        double residual = 0;
        auto errors = p.evaluate(solver, solver.firstPlane(), solver.planeCount(),
            int(hpx::get_locality_id()), [&](auto) { residual = solver.solve(report); });
        errors.cycles = int(report.poissonCycles);
        errors.residual = residual;
        return errors;
    }
    using Split = gravity::DistributedFft::Split;
    gravity::DistributedFft solver(p.n, p.length, p.G, p.boundary, p.dimensions, p.order,
        p.method == gravity::Method::p3m ? Split::grid : Split::none);
    return p.evaluate(solver, solver.firstPlane(), solver.planeCount(), int(hpx::get_locality_id()),
        [&](auto) { solver.solve(); });
}
#endif

}    // namespace problems::static_gravity

#ifdef OCTOII_DISTRIBUTED_GRAVITY
HPX_PLAIN_ACTION(problems::static_gravity::solveSlab, solveStaticGravitySlab_action);

namespace problems::static_gravity {

// Only compact diagnostics come back. Finish all owner actions, including
// any pending file writes, before moving to another source or rethrowing.
static Errors solveOwners(Example const &p, auto const &sites) {
    std::vector<hpx::future<Errors>> jobs(sites.size());
    for (auto const &site : sites) {
        auto const rank = hpx::naming::get_locality_id_from_id(site);
        jobs.at(rank) = hpx::async<solveStaticGravitySlab_action>(site, p);
    }
    Errors errors;
    if (!p.label.empty()) errors.adaptive.emplace_back();
    std::exception_ptr failure;
    for (auto &job : jobs) {
        try {
            auto const part = job.get();
            if (p.label.empty()) {
                errors.ep += part.ep;
                errors.np += part.np;
                errors.eg += part.eg;
                errors.ng += part.ng;
            } else {
                errors.adaptive.front().add(part.adaptive.at(0));
                errors.seconds = std::max(errors.seconds, part.seconds);
            }
            // Every slab reports the same globally accepted residual.
            errors.cycles = part.cycles;
            errors.residual = part.residual;
        } catch (...) {
            if (!failure) failure = std::current_exception();
        }
    }
    if (failure) std::rethrow_exception(failure);
    return errors;
}

void runAdaptive(Options const &options, std::string const &label, int width, double G) {
    auto const &a = options.amr;
    auto const &g = options.gravity;
    if (width < 16 || width > 128 || !std::has_single_bit(unsigned(width)) ||
        a.levels != 1 || a.ratio != 2 || a.partition != AmrPartition::level ||
        (a.layout != "patch" && a.layout != "octree") ||
        (a.blockSize != 2 && a.blockSize != 4) || !(a.threshold > 0 && std::isfinite(a.threshold)))
        throw std::invalid_argument("Invalid static gravity AMR hierarchy");
    if (g.dimensions != 3 || g.solver != gravity::Method::multigrid ||
        (options.grid.order && options.grid.order != 2) ||
        (!options.run.mode.empty() && options.run.mode != "multipole" && options.run.mode != "composite" &&
            !(options.run.mode == "smooth" && label.ends_with("_smooth"))))
        throw std::invalid_argument("Adaptive static gravity requires 3D order-two multipole multigrid");
    auto const count = amr::distributed::sites();
    if (a.distributed != (count > 1))
        throw std::invalid_argument("Static gravity AMR locality count does not match amr.distributed");
    Example const p{width, 3, 2, options.grid.boxLength, options.initial.totalMass, G,
        gravity::Boundary::multipole, options.output.enabled, g.solver, g.multipoleDegree,
        label, a.blockSize, a.layout == "octree", a.threshold <= 1,
        options.run.mode == "composite", std::getenv("OCTOII_TIME_PROBLEM") != nullptr};
    auto const result = count == 1 ? solveAdaptive(p) : solveOwners(p, hpx::find_all_localities());
    std::printf("case=%s width=%d layout=%s dimensions=3 order=2 mode=multipole degree=%d"
                " solver=multigrid field=%s auxiliary_width=%d localities=%zu"
                " G=%.17g cycles=%d residual=%.17g",
        label.c_str(), width, a.layout.c_str(), p.degree, p.composite ? "composite" : "auxiliary",
        p.composite ? 0 : 2 * width, count, G,
        result.cycles, result.residual);
    if (p.time) std::printf(" solve_seconds=%.9f", result.seconds);
    if (label == "gravity") std::printf(" target_mass=%.17g", p.mass);
    result.adaptive.front().print(label, p.length);
}

}    // namespace problems::static_gravity
#endif

namespace problems {

void runGravity(Options const &options) {
    if (options.run.finalTime || !options.checkpoint.restart.empty() || options.output.interval) {
        throw std::invalid_argument("Static gravity does not support time stepping or restart");
    }
    gravity::Options config;
    auto const &mode = options.run.mode;
    if (mode == "james") {
        config.boundary = gravity::Boundary::james;
    } else if (mode == "periodic") {
        config.boundary = gravity::Boundary::periodic;
    } else if (!mode.empty() && mode != "multipole" &&
        !(mode == "composite" && options.amr.levels > 0)) {
        throw std::invalid_argument("Gravity mode must be multipole, james or periodic");
    }
    config.method = options.gravity.solver;
    config.dimensions = options.gravity.dimensions;
    config.order = options.grid.order ? options.grid.order : 2;
    config.degree = options.gravity.multipoleDegree;
    config.gravitationalConstant = getCodeConstants().g;
    int const n = options.grid.cellsPerAxis ? options.grid.cellsPerAxis : 32;
    static_gravity::Example const p{n, config.dimensions, config.order, options.grid.boxLength,
        options.initial.totalMass, config.gravitationalConstant, config.boundary,
        options.output.enabled, config.method, config.degree};
    if (!(p.mass > 0 && std::isfinite(p.mass)) || n < 4) {
        throw std::invalid_argument(
            "Gravity example needs positive mass and at least 4 cells per axis");
    }
    if (options.amr.levels > 0) {
#ifdef OCTOII_DISTRIBUTED_GRAVITY
        return static_gravity::runAdaptive(options, "gravity", n, config.gravitationalConstant);
#else
        throw std::invalid_argument("Gravity AMR requires OCTOII_DISTRIBUTED_GRAVITY=ON");
#endif
    }
    gravity::Result result;
    static_gravity::Errors errors;
    std::size_t localities = 1;
    if (options.amr.distributed) {
#ifdef OCTOII_DISTRIBUTED_GRAVITY
        auto const sites = hpx::find_all_localities();
        localities = sites.size();
        if (localities < 2)
            throw std::invalid_argument("Distributed static gravity requires multiple HPX localities");
        if (config.method != gravity::Method::fft &&
            !(config.method == gravity::Method::p3m && config.dimensions == 3) &&
            !(config.method == gravity::Method::multigrid && config.boundary == gravity::Boundary::multipole &&
                config.dimensions == 3 && config.order == 2))
            throw std::invalid_argument(
                "Distributed static gravity supports FFT, 3D P3M or 3D order-two multipole multigrid");
        errors = static_gravity::solveOwners(p, sites);
        result.final = {errors.cycles, errors.residual};
#else
        throw std::invalid_argument("Distributed static gravity requires OCTOII_DISTRIBUTED_GRAVITY=ON");
#endif
    } else {
        gravity::Solver solver(n, p.length, config);
        errors = p.evaluate(solver, 0, n, -1, [&](auto rho) { result = solver.solve(rho); });
    }
    std::printf("problem=gravity mode=%s width=%d order=%d ", p.mode(), n, config.order);
    if (options.amr.distributed)
        std::printf("localities=%zu ", localities);
    if (options.amr.distributed || config.method != gravity::Method::multigrid)
        std::printf("solver=%s dimensions=%d ", gravity::methodName(config.method), config.dimensions);
    if (config.method == gravity::Method::multigrid) {
        std::printf("screening_cycles=%d screening_residual=%.8g cycles=%d residual=%.8g ",
            result.screening.cycles, result.screening.relativeResidual, result.final.cycles,
            result.final.relativeResidual);
    }
    std::printf("phi_relative_l2=%.10Lg g_relative_l2=%.10Lg\n",
        std::sqrt(errors.ep / errors.np), std::sqrt(errors.eg / errors.ng));
}

}    // namespace problems
