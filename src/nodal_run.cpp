// Periodic Euler with the Q3 Lobatto subcell flux corrector.
#include <cstddef>
#include <stdexcept>
#include <string>
#include <string_view>

#include "amr_problem_options.hpp"
#include "nodal_evolve.hpp"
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
    if (amr::distributed::sites() > 1 && !options.amr.distributed)
        throw std::invalid_argument("Multiple nodal DG localities require --amr.distributed=true");
    if (options.amr.distributed && !options.amr.levels && options.amr.layout != "octree")
        throw std::invalid_argument("Distributed nodal DG requires refinement or the octree layout");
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
    nodal_driver::InitialData const init(run);
    std::size_t const row = run.width * kNodalOrder;
    grid.initialize([&](auto const &p, std::size_t i) {
        return init(p, i / row / kNodalOrder, i % row / kNodalOrder);
    });
}

}    // namespace

void runNodalHydro(Run const &run, std::string const &base) {
    auto const &amr = getOptions().amr;
    if (amr.levels || amr.layout == "octree") return nodal_driver::runAdaptive(run, base);
    bool const ader = run.integrator == "ader";
    Grid grid(run.width, RiemannSolver::hllc,
        ader ? nodal::Integrator::ader : nodal::Integrator::ssprk104);
    checkpoint::Step step{};
    bool const restart = !run.restart.empty();
    if (restart)
        step = IO::transfer<false>(grid, run, run.restart);
    else
        initialize(grid, run);
    nodal_driver::evolve(grid, run, base, step,
        [&](checkpoint::Step at, bool resume) { IO::output(grid, base, at, resume); },
        [&](std::string const &file, checkpoint::Step at) { IO::transfer<true>(grid, run, file, at); });
}

}    // namespace problems
