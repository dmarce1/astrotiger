#include <array>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <iomanip>
#include <stdexcept>
#include <string>
#include <vector>

#include "constants.hpp"
#include "gravity.hpp"
#include "gravity_problem.hpp"
#include "options.hpp"
#include "problems.hpp"

namespace problems {

void runGravity(Options const& options) {
    if (options.finalTime || !options.restart.empty() || options.outputEvery) {
        throw std::invalid_argument("Static gravity does not support time stepping or restart");
    }
    gravity::Options config;
    std::string const mode = options.mode.empty() ? "multipole" : options.mode;
    if (mode == "james") {
        config.boundary = gravity::Boundary::james;
    } else if (mode == "periodic") {
        config.boundary = gravity::Boundary::periodic;
    } else if (mode != "multipole") {
        throw std::invalid_argument("Gravity mode must be multipole, james or periodic");
    }
    config.order = options.order ? options.order : 2;
    config.degree = options.multipoleDegree;
    config.gravitationalConstant = getCodeConstants().g;
    int const n = options.gridLength ? options.gridLength : 32;
    double const length = options.gridScale;
    double const mass = options.totalMass;
    if (!(mass > 0 && std::isfinite(mass)) || n < 4) {
        throw std::invalid_argument(
            "Gravity example needs positive mass and at least 4 cells per axis");
    }
    gravity::Solver solver(n, length, config);
    double const h = length / n;
    auto const sample = [&](int i, int j, int k) {
        std::array<double, 3> const x{
            (i + 0.5 - n / 2) * h, (j + 0.5 - n / 2) * h, (k + 0.5 - n / 2) * h};
        return config.boundary == gravity::Boundary::periodic ?
            gravityWave(x, length, mass, config.gravitationalConstant) :
            gravitySphere(x, 0.375 * length, mass, config.gravitationalConstant);
    };
    auto const each = [n](auto&& visit) {
        std::size_t p = 0;
        for (int i = 0; i < n; ++i) {
            for (int j = 0; j < n; ++j) {
                for (int k = 0; k < n; ++k) {
                    visit(p++, i, j, k);
                }
            }
        }
    };
    std::vector<double> rho(std::size_t(n) * n * n);
    each([&](std::size_t p, int i, int j, int k) { rho[p] = sample(i, j, k).density; });
    auto const result = solver.solve(rho);
    std::ofstream csv;
    if (!options.noOutput) {
        csv.exceptions(std::ios::badbit | std::ios::failbit);
        csv.open("gravity_" + mode + ".csv");
        csv << std::setprecision(17) << "x,y,z,rho,phi,gx,gy,gz\n";
    }
    double ep = 0, np = 0, eg = 0, ng = 0;
    each([&](std::size_t p, int i, int j, int k) {
        auto const exact = sample(i, j, k);
        double const phi = solver.potential(i, j, k);
        auto const g = solver.acceleration(i, j, k);
        ep += std::pow(phi - exact.potential, 2);
        np += exact.potential * exact.potential;
        for (int d = 0; d < 3; ++d) {
            eg += std::pow(g[d] - exact.acceleration[d], 2);
            ng += std::pow(exact.acceleration[d], 2);
        }
        if (!options.noOutput) {
            csv << (i + 0.5) * h << ',' << (j + 0.5) * h << ',' << (k + 0.5) * h << ',' << rho[p]
                << ',' << phi << ',' << g[0] << ',' << g[1] << ',' << g[2] << '\n';
        }
    });
    if (csv.is_open()) {
        csv.close();
    }
    std::printf(
        "problem=gravity mode=%s width=%d order=%d screening_cycles=%d screening_residual=%.8g "
        "cycles=%d residual=%.8g phi_relative_l2=%.10g g_relative_l2=%.10g\n",
        mode.c_str(), n, config.order, result.screening.cycles, result.screening.relativeResidual,
        result.final.cycles, result.final.relativeResidual, std::sqrt(ep / np), std::sqrt(eg / ng));
}

}    // namespace problems
