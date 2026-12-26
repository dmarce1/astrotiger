// Matched sequential/HPX timings with the same executable, CFL and layout.
#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <cstring>
#include <exception>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <vector>

#include <hpx/hpx_init.hpp>

#include "amr_hydro.hpp"
#include "amr_parallel.hpp"
#include "hydro_problems.hpp"
#include "options.hpp"

namespace {

struct Sample {
    double seconds;
    size_t cells, patches, updates, fineSteps, changes;
    double time;
};

template <typename Mesh>
void compare(int width, int levels, int cycles, int repeats, amr::LayoutMode mode, bool subcycle) {
    constexpr int D = Mesh::dimensions;
    char const *integrator = std::is_same_v<Mesh, amr::Hydro> || std::is_same_v<Mesh, amr::Hydro3D>
        ? "rk" : "ader";
    auto const stepping = subcycle ? amr::TimeStepping::subcycle : amr::TimeStepping::synchronized;
    bool const octree = mode == amr::LayoutMode::octree;
    std::vector<typename Mesh::Fields> reference;
    typename Mesh::Layout layout;
    Sample baseline{};
    for (int pass = 0; pass <= repeats; ++pass) {
        for (int j = 0; j < 2; ++j) {
            bool const parallel = (j + pass) % 2;
            globalOptions.amr.parallel = parallel;
            Mesh mesh(width, levels, mode);
            if constexpr (D == 3) {
                mesh.initialize([&](auto const &x) { return problems::sedov3D(x, width); });
            } else {
                mesh.initialize(initSodShockTube<double, 2>);
            }
            for (int level = 0; level < levels; ++level) {
                if (!mesh.adapt(0.08)) {
                    break;
                }
            }
            auto const initial = mesh.totals();
            Sample s{};
            auto const start = std::chrono::steady_clock::now();
            for (int i = 0; i < cycles; ++i) {
                s.time += mesh.advance(s.time, 1.0, stepping);
                s.updates += mesh.lastCellUpdates();
                s.fineSteps += mesh.lastFineSteps();
                if ((i + 1) % 4 == 0) {
                    s.changes += mesh.adapt(0.08);
                }
            }
            s.seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
            s.cells = mesh.cells();
            s.patches = mesh.size();
            auto const totals = mesh.totals();
            for (size_t f = 0; f < totals.size(); ++f) {
                if (!(std::abs(totals[f] - initial[f]) <= 1.e-10 * std::max(1., std::abs(initial[f])))) {
                    throw std::runtime_error("Conservation failure");
                }
            }
            if (reference.empty()) {
                baseline = s;
                for (size_t p = 0; p < mesh.size(); ++p) {
                    layout.push_back(mesh.region(p));
                    reference.push_back(mesh.state(p));
                }
            } else {
                if (baseline.time != s.time || baseline.updates != s.updates ||
                    baseline.fineSteps != s.fineSteps || baseline.changes != s.changes ||
                    reference.size() != s.patches) {
                    throw std::runtime_error("Different timestep or regrid history");
                }
                for (size_t p = 0; p < mesh.size(); ++p) {
                    if (layout[p].level != mesh.region(p).level || !(layout[p].box == mesh.region(p).box)) {
                        throw std::runtime_error("Different leaf layout");
                    }
                    auto const &state = mesh.state(p);
                    for (size_t f = 0; f < state.size(); ++f) {
                        for (size_t m = 0; m < state[f].size(); ++m) {
                            auto const &a = state[f][m];
                            auto const &b = reference[p][f][m];
                            if (a.size() != b.size() ||
                                std::memcmp(&a[0], &b[0], a.size() * sizeof(double))) {
                                throw std::runtime_error("Patch coefficients differ from sequential");
                            }
                        }
                    }
                }
            }
            if (pass) {
                std::printf("%d,%s,%s,%d,%d,%d,%d,%zu,%d,%d,%zu,%zu,%zu,%zu,%zu,%.17g,%.9g\n",
                    D, octree ? "octree" : "patch", integrator, width, levels, int(subcycle),
                    cycles, amr::patchWorkers(), pass, int(parallel), s.patches, s.cells,
                    s.updates, s.fineSteps, s.changes, s.time, s.seconds);
                std::fflush(stdout);
            }
        }
    }
}

int run(hpx::program_options::variables_map &opts) {
    try {
        int const width = opts["width"].as<int>();
        int const levels = opts["levels"].as<int>();
        int const cycles = opts["cycles"].as<int>();
        int const repeats = opts["repeats"].as<int>();
        if (width < 4 || width % 4 || cycles < 1 || levels < 0 || repeats < 1) {
            throw std::invalid_argument("Expected width divisible by four and positive run lengths");
        }
        std::puts("dimensions,layout,integrator,width,levels,subcycle,cycles,workers,pass,parallel,patches,cells,updates,fine_steps,regrids,time,seconds");
        bool const volume = opts.count("volume");
        auto const mode = opts.count("octree") ? amr::LayoutMode::octree : amr::LayoutMode::patch;
        for (bool local : {false, true}) {
            if (volume) {
                compare<amr::Hydro3D>(width, levels, cycles, repeats, mode, local);
                compare<amr::AderHydro3D>(width, levels, cycles, repeats, mode, local);
            } else {
                compare<amr::Hydro>(width, levels, cycles, repeats, mode, local);
                compare<amr::AderHydro>(width, levels, cycles, repeats, mode, local);
            }
        }
    } catch (std::exception const &e) {
        std::fprintf(stderr, "%s\n", e.what());
        hpx::local::finalize();
        return 1;
    }
    return hpx::local::finalize();
}

}    // namespace

int main(int argc, char *argv[]) {
    using namespace hpx::program_options;
    options_description options("HPX patch comparison");
    options.add_options()("width", value<int>()->default_value(64), "Base width")(
        "levels", value<int>()->default_value(1), "Maximum refinements")(
        "cycles", value<int>()->default_value(4), "Steps per measurement")(
        "repeats", value<int>()->default_value(3), "Measured repetitions after warm-up")(
        "volume", "3D Sedov instead of 2D Sod")("octree", "Use fixed-size blocks");
    hpx::init_params params;
    params.cfg = {"hpx.stacks.small_size=1048576"};
    params.desc_cmdline = options;
    return hpx::init(run, argc, argv, params);
}
