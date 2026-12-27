// A narrow catalog for linking only the three production MHD workloads.
#include <cstdio>
#include <stdexcept>
#include <string>

#include "options.hpp"
#include "problems.hpp"

namespace problems {
bool isMHD(std::string name) {
    return name == "alfven_wave" || name == "alfven_wave_3d" || name == "orszag_tang";
}

void list() {
    std::puts("alfven_wave\nalfven_wave_3d\norszag_tang");
}

void run(Options const &options) {
    auto const &name = options.run.problem;
    if (!isMHD(name) || !(options.run.finalTime > 0) || !options.grid.cellsPerAxis ||
        !options.amr.levels) {
        throw std::invalid_argument("Expected an adaptive MHD benchmark with width and final time");
    }
    int const order = name == "orszag_tang" ? kOrszagTang.order : kAlfven.order;
    runMHD({name, options.run.finalTime, options.grid.cellsPerAxis, order, options.output.enabled,
        options.output.interval, options.checkpoint.restart, options.checkpoint.interval, false,
        options.hydro.srhdSolver, options.hydro.integrator});
}
}    // namespace problems
