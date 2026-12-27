// Time a complete periodic Sod step, including the CFL reduction and all limiters.
#include <algorithm>
#include <array>
#include <chrono>
#include <cstddef>
#include <cstdio>
#include <fstream>
#include <string>

#include <hpx/hpx_init.hpp>

#include "hyper_subgrid.hpp"
#include "options.hpp"
#include "runge_kutta.hpp"
#include "util.hpp"

namespace {

constexpr int kWidth = 64;
constexpr int kCells = kWidth * kWidth;
using Grid = HyperSubgrid<double, 2, kWidth, 3, RungeKutta<double, 3>::type, EulerStateHLLC>;

int run(hpx::program_options::variables_map& options) {
    globalOptions.hydro.reconstruction = options["reconstruction"].as<std::string>();
    globalOptions.hydro.checkReconstruction();
    enableFPE();
    Grid grid;
    double dt = 0;
    auto const sample = [&]() {
        grid.initialize(initSodShockTube<double, 2>);
        grid.applyLimiter();
        auto const start = std::chrono::steady_clock::now();
        dt = grid.beginStep();
        for (int stage = 0; stage < Grid::RungeKutta::stageCount(); ++stage) {
            grid.subStep(dt, stage);
        }
        grid.endStep();
        return std::chrono::duration<double, std::nano>(std::chrono::steady_clock::now() - start)
            .count();
    };
    sample();
    std::array<double, 7> times;
    for (double& t : times) {
        t = sample();
    }
    std::sort(times.begin(), times.end());
    double const median = times[times.size() / 2];

    std::ofstream dump;
    if (options.count("dump")) {
        dump.exceptions(std::ios::failbit | std::ios::badbit);
        dump.open(options["dump"].as<std::string>(), std::ios::binary);
    }
    // Padding the high side of axis zero leaves all interior cells contiguous.
    auto const state = grid.createSinglePaddedSubgrid(Face<2>(0, +1));
    double sumSquares = 0;
    for (auto const& field : state) {
        for (auto const& row : field) {
            for (size_t i = 0; i < kCells; ++i) {
                sumSquares += row[i] * row[i];
            }
            if (dump.is_open()) {
                dump.write(reinterpret_cast<char const*>(&row[0]), kCells * sizeof(double));
            }
        }
    }
    if (dump.is_open()) {
        dump.close();
    }
    std::puts("cells,dt,sum_squares,ns_per_step,ns_per_cell");
    std::printf("%d,%.17g,%.17g,%.0f,%.3f\n", kCells, dt, sumSquares, median, median / kCells);
    return hpx::local::finalize();
}

}    // namespace

int main(int argc, char* argv[]) {
    hpx::program_options::options_description options("Subgrid benchmark");
    options.add_options()
        ("reconstruction", hpx::program_options::value<std::string>()->default_value("modal"),
            "modal or weno")
        ("dump", hpx::program_options::value<std::string>(),
            "Write final doubles in field, mode, cell order");
    hpx::init_params params;
    params.cfg = {"hpx.os_threads=1", "hpx.stacks.small_size=1048576"};
    params.desc_cmdline = options;
    return hpx::init(run, argc, argv, params);
}
