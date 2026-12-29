// Uniform periodic Euler with the Q3 Lobatto subcell flux corrector.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <stdexcept>
#include <string>
#include <string_view>

#include "amr_problem_options.hpp"
#include "hydro_problems.hpp"
#include "nodal_io.hpp"
#include "nodal_run.hpp"
#include "options.hpp"

namespace problems {

void checkNodalHydro(Options const &options, std::string_view name) {
    auto const &gas = options.hydro;
    if (!catalog_detail::planarHydro(name) ||
        (!options.run.mode.empty() && options.run.mode != "newtonian") ||
        gas.eos != "ideal" || gas.gamma != 5.0 / 3.0 || gas.species || options.reacting() ||
        options.gravity.selfGravity || options.gravity.darkMatter)
        throw std::invalid_argument("Nodal DG requires periodic 2D Newtonian ideal gas hydro "
                                    "with gamma=5/3 and no species, reactions or gravity");
    if (options.amr.levels || options.amr.layout != "patch" || options.amr.distributed ||
        amr::distributed::sites() > 1)
        throw std::invalid_argument("Nodal DG requires a uniform grid on one locality");
    if (options.grid.order && options.grid.order != kNodalOrder)
        throw std::invalid_argument("Nodal DG requires grid.order=4");
    int const width = options.grid.cellsPerAxis;
    if (width && width < 4)
        throw std::invalid_argument("Nodal DG requires grid.cellsPerAxis >= 4");
    if (name == "sedov" && width % 2)
        throw std::invalid_argument("Nodal Sedov requires even grid.cellsPerAxis");
    if (gas.dualEnergy.pressureSwitch > 1)
        throw std::invalid_argument("Nodal DG requires hydro.dualEnergy.pressureSwitch <= 1");
    if (gas.dualEnergy.updateSwitch != Options::Hydro::DualEnergy{}.updateSwitch)
        throw std::invalid_argument("Nodal DG advects tau without hydro.dualEnergy.updateSwitch");
}

namespace {

using IO = nodal::EulerIO;
using Grid = IO::Grid;

void initialize(Grid &grid, Run const &run) {
    if (run.name == "kelvin_helmholtz" || run.name == "gresho") {
        auto const profile = run.name == "gresho" ? gresho : kelvinHelmholtz;
        grid.initialize([&](auto const &x, std::size_t) { return profile(x); });
        return;
    }
    // Sod and Sedov are piecewise constant with element-aligned jumps. Classify
    // each duplicated endpoint by its owning element, including the hot square.
    std::size_t const n = run.width;
    bool const blast = run.name == "sedov";
    auto const outer = blast ? sedov({0., 0.}, run.width) : initSodShockTube<double, 2>({0., 0.});
    auto const inner = blast ? sedov({0.5, 0.5}, run.width) : initSodShockTube<double, 2>({0.5, 0.5});
    grid.initialize([&](auto const &, std::size_t i) {
        std::size_t const x = i / (n * kNodalOrder) / kNodalOrder;
        std::size_t const y = i % (n * kNodalOrder) / kNodalOrder;
        auto const central = [n](std::size_t k) { return k == n / 2 - 1 || k == n / 2; };
        bool const inside = blast ? central(x) && central(y) : x >= n / 4 && x < 3 * n / 4;
        return inside ? inner : outer;
    });
}

// SimdHydro commits the solution and statistics only after the last stage.
// A failed FV predictor can therefore be retried without another state copy.
double advance(Grid &grid, double remaining, double cfl, std::size_t &retries) {
    for (int attempt = 0;; ++attempt) {
        try {
            return grid.advance(remaining, cfl);
        } catch (std::domain_error const &) {
            if (attempt == 12) throw;
            ++retries;
            cfl *= 0.5;
            remaining *= 0.5;
        }
    }
}

}    // namespace

void runNodalHydro(Run const &run, std::string const &base) {
    bool const ader = run.integrator == "ader";
    Grid grid(run.width, RiemannSolver::hllc,
        ader ? nodal::Integrator::ader : nodal::Integrator::ssprk104);
    checkpoint::Step step{};
    bool const restart = !run.restart.empty();
    if (restart)
        step = IO::transfer<false>(grid, run, run.restart);
    else
        initialize(grid, run);
    auto const initial = grid.integral();
    std::printf("hydro.reconstruction=nodal nodal_bounds=cubic stages=%d surface=hllc subcell=llf\n",
        grid.stageCount());
    if (run.output) IO::output(grid, base, step, restart);
    std::size_t retries = 0;
    while (step.time < run.finalTime) {
        int const cycle = checkpoint::nextCycle(step.cycle);
        double const remaining = run.finalTime - step.time;
        // advance takes the CFL per forward Euler update. SSPRK(10,4) has
        // SSP coefficient six, so the RK startup and target are 3/7 and 6/7.
        double const cfl = !ader && !step.cycle ? 0.5 / 7 : 1. / 7;
        double const dt = advance(grid, remaining, cfl, retries);
        double const end = dt == remaining ? run.finalTime : step.time + dt;
        if (!(end > step.time)) throw std::runtime_error("Nodal time step stalled");
        step = {cycle, end};
        if (run.output) {
            bool const last = end == run.finalTime;
            if (run.checkpointInterval && (last || cycle % run.checkpointInterval == 0))
                IO::transfer<true>(grid, run, base + "." + std::to_string(cycle) + ".chk.h5", step);
            if (last || (run.outputEvery && cycle % run.outputEvery == 0))
                IO::output(grid, base, step, false);
        }
    }
    auto const final = grid.integral();
    for (int f = 0; f < Grid::State::kFields; ++f)
        if (!(std::abs(final[f] - initial[f]) <= 1.e-10 * std::max(1., std::abs(initial[f]))))
            throw std::runtime_error("Nodal Euler conservation failed");
    auto const &s = grid.statistics();
    if (s.interfaces)
        std::printf("limited=%zu interfaces=%zu rescales=%zu fallbacks=%zu retries=%zu "
                    "min_density=%.15g min_pressure=%.15g min_tau=%.15g min_fv_pressure=%.15g\n",
            s.limited, s.interfaces, s.rescales, s.predictorFallbacks, retries, s.minDensity,
            s.minPressure, s.minTau, s.minPredictorPressure);
    std::printf("steps=%d mass=%.15g energy=%.15g\n", step.cycle, final.getDensity(), final.getEnergy());
}

}    // namespace problems
