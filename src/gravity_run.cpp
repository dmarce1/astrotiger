#include <array>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <exception>
#include <fstream>
#include <iomanip>
#include <stdexcept>
#include <string>
#include <vector>

#ifdef OCTOII_DISTRIBUTED_GRAVITY
#include <hpx/hpx.hpp>
#endif

#include "constants.hpp"
#ifdef OCTOII_DISTRIBUTED_GRAVITY
#include "amr_launch.hpp"
#include "amr_poisson.hpp"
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

    void serialize(auto &ar, unsigned) {
        ar & ep & np & eg & ng & cycles & residual;
    }
};

struct Example {
    int n, dimensions, order;
    double length, mass, G;
    gravity::Boundary boundary;
    bool output;
    gravity::Method method;
    int degree;

    void serialize(auto &ar, unsigned) {
        ar & n & dimensions & order & length & mass & G & boundary & output & method & degree;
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
Errors solveSlab(Example const &p) {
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
    } else if (!mode.empty() && mode != "multipole") {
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
        std::vector<hpx::future<static_gravity::Errors>> jobs(localities);
        for (auto const &site : sites) {
            auto const rank = hpx::naming::get_locality_id_from_id(site);
            jobs.at(rank) = hpx::async<solveStaticGravitySlab_action>(site, p);
        }
        // Fold just the four norm sums in slab order. Drain every action on failure.
        std::exception_ptr failure;
        for (auto &job : jobs) {
            try {
                auto const part = job.get();
                errors.ep += part.ep;
                errors.np += part.np;
                errors.eg += part.eg;
                errors.ng += part.ng;
                // Every slab reports the same globally accepted residual.
                result.final = {part.cycles, part.residual};
            } catch (...) {
                if (!failure)
                    failure = std::current_exception();
            }
        }
        if (failure)
            std::rethrow_exception(failure);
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
