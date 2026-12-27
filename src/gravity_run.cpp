#include <array>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <fstream>
#include <iomanip>
#include <stdexcept>
#include <string>

#include "constants.hpp"
#include "gravity.hpp"
#include "gravity_problem.hpp"
#include "options.hpp"
#include "problems.hpp"
#include "util.hpp"

namespace problems {

void runGravity(Options const& options) {
    if (options.run.finalTime || !options.checkpoint.restart.empty() || options.output.interval) {
        throw std::invalid_argument("Static gravity does not support time stepping or restart");
    }
    gravity::Options config;
    std::string const mode = options.run.mode.empty() ? "multipole" : options.run.mode;
    if (mode == "james") {
        config.boundary = gravity::Boundary::james;
    } else if (mode == "periodic") {
        config.boundary = gravity::Boundary::periodic;
    } else if (mode != "multipole") {
        throw std::invalid_argument("Gravity mode must be multipole, james or periodic");
    }
    config.method = options.gravity.solver;
    config.dimensions = options.gravity.dimensions;
    config.order = options.grid.order ? options.grid.order : 2;
    config.degree = options.gravity.multipoleDegree;
    config.gravitationalConstant = getCodeConstants().g;
    int const n = options.grid.cellsPerAxis ? options.grid.cellsPerAxis : 32;
    double const length = options.grid.boxLength;
    double const mass = options.initial.totalMass;
    if (!(mass > 0 && std::isfinite(mass)) || n < 4) {
        throw std::invalid_argument(
            "Gravity example needs positive mass and at least 4 cells per axis");
    }
    gravity::Solver solver(n, length, config);
    bool const planar = config.dimensions == 2;
    double const h = length / n;
    auto const sample = [&](int i, int j, int k) {
        std::array<double, 3> const x{
            (i + 0.5 - 0.5 * n) * h, (j + 0.5 - 0.5 * n) * h, planar ? 0 : (k + 0.5 - 0.5 * n) * h};
        double const G = config.gravitationalConstant;
        if (config.boundary == gravity::Boundary::periodic)
            return gravityWave(x, length, mass, G, config.dimensions);
        double const radius = 0.375 * length;
        return planar ? gravityDisk(x, length, radius, mass, G) : gravitySphere(x, radius, mass, G);
    };
    auto const each = [n, depth = planar ? 1 : n](auto&& visit) {
        std::size_t p = 0;
        for (int i = 0; i < n; ++i) {
            for (int j = 0; j < n; ++j) {
                for (int k = 0; k < depth; ++k) {
                    visit(p++, i, j, k);
                }
            }
        }
    };
    auto rho = solver.scalarSource();
    each([&](std::size_t p, int i, int j, int k) { rho[p] = sample(i, j, k).density; });
    auto const result = solver.solve(rho);
    std::ofstream csv;
    if (options.output.enabled) {
        csv.exceptions(std::ios::badbit | std::ios::failbit);
        csv.open("gravity_" + mode + ".csv");
        csv << std::setprecision(17)
            << (planar ? "x,y,rho,phi,gx,gy\n" : "x,y,z,rho,phi,gx,gy,gz\n");
    }
    // The field can be representable even when its square is outside double range.
    long double ep = 0, np = 0, eg = 0, ng = 0;
    each([&](std::size_t, int i, int j, int k) {
        auto const exact = sample(i, j, k);
        double const phi = solver.potential(i, j, k);
        auto const g = solver.acceleration(i, j, k);
        long double const reference = exact.potential;
        ep += sqr(phi - reference);
        np += sqr(reference);
        for (int d = 0; d < config.dimensions; ++d) {
            long double const acceleration = exact.acceleration[d];
            eg += sqr(g[d] - acceleration);
            ng += sqr(acceleration);
        }
        if (options.output.enabled) {
            csv << (i + 0.5) * h << ',' << (j + 0.5) * h;
            if (!planar)
                csv << ',' << (k + 0.5) * h;
            csv << ',' << exact.density << ',' << phi << ',' << g[0] << ',' << g[1];
            if (!planar)
                csv << ',' << g[2];
            csv << '\n';
        }
    });
    if (csv.is_open()) {
        csv.close();
    }
    std::printf("problem=gravity mode=%s width=%d order=%d ", mode.c_str(), n, config.order);
    if (config.method != gravity::Method::multigrid) {
        std::printf("solver=%s dimensions=%d ", gravity::methodName(config.method), config.dimensions);
    } else {
        std::printf("screening_cycles=%d screening_residual=%.8g cycles=%d residual=%.8g ",
            result.screening.cycles, result.screening.relativeResidual, result.final.cycles,
            result.final.relativeResidual);
    }
    std::printf(
        "phi_relative_l2=%.10Lg g_relative_l2=%.10Lg\n", std::sqrt(ep / np), std::sqrt(eg / ng));
}

}    // namespace problems
