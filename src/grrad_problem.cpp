#include <cstdlib>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string_view>

#include "grrad_run.hpp"
#include "options.hpp"
#include "pending_output.hpp"
#include "problems.hpp"

namespace problems {

void runGrRad(Run const &request) {
    auto const &options = getOptions();
    if (options.radiation.clightRsla != 1 || options.grid.boxLength != 1 ||
        options.grid.omega.rotating() || options.radiation.grouped()) {
        throw std::invalid_argument("grrad uses c=1, a stationary unit grid and built-in frequency bands");
    }
    std::string_view const mode = options.run.mode.empty() ? "m1" : std::string_view(options.run.mode);
    auto const *value = std::getenv("OCTOII_CUDA");
    std::string_view const backend = value ? value : "auto";
    if (backend != "1" && backend != "0" && backend != "auto") {
        throw std::invalid_argument("OCTOII_CUDA must be 0, 1 or auto");
    }
    output_detail::PendingOutput pending("grrad.csv.tmp");
    std::ofstream profile;
    if (request.output) {
        profile.exceptions(std::ios::badbit | std::ios::failbit);
        profile.open(pending.path, std::ios::noreplace);
        pending.owned = true;
    }
    auto *out = request.output ? &profile : nullptr;
    if (options.amr.distributed || backend == "1") {
        grrad::runParallel(mode, request.width, request.finalTime, std::cout, out,
            options.amr.distributed, backend == "1");
    } else {
        grrad::run(mode, request.width, request.finalTime, std::cout, out);
    }
    if (request.output) {
        profile.close();
        pending.publish("grrad.csv");
    }
}

} // namespace problems
