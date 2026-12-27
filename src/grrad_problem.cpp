#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string_view>

#include "grrad_run.hpp"
#include "options.hpp"
#include "problems.hpp"

namespace problems {

void runGrRad(Run const &request) {
    auto const &options = getOptions();
    if (options.radiation.clightRsla != 1 || options.grid.boxLength != 1 ||
        options.grid.omega.rotating() || options.radiation.grouped()) {
        throw std::invalid_argument("grrad uses c=1, a stationary unit grid and built-in frequency bands");
    }
    std::string_view const mode = options.run.mode.empty() ? "m1" : std::string_view(options.run.mode);
    std::ofstream profile;
    if (request.output) {
        profile.exceptions(std::ios::badbit | std::ios::failbit);
        profile.open("grrad.csv");
    }
    grrad::run(mode, request.width, request.finalTime, std::cout, request.output ? &profile : nullptr);
    if (request.output) {
        profile.close();
    }
}

} // namespace problems
