#include <cmath>
#include <cstdio>
#include <exception>
#include <optional>
#include <stdexcept>
#include <string>

#include <hpx/hpx_init.hpp>

#include "hpx_worker_traps.hpp"
#include "relativistic_amr_run.hpp"

namespace {

namespace dist = amr::distributed;
namespace po = hpx::program_options;
using namespace amr::relativistic;

int run(po::variables_map &vm) {
    int result = 0;
    try {
        std::string const name = vm["problem"].as<std::string>();
        bool const wave = name == "gauge_wave";
        Run const r{{vm["width"].as<int>(), vm["levels"].as<int>(), vm["block"].as<int>(),
                        vm.count("length") ? vm["length"].as<double>() : wave ? 1. : 40., !wave},
            vm["end"].as<double>(), vm["cfl"].as<double>(), vm["perturb"].as<double>(),
            vm["regrid"].as<int>(), name,
            vm.count("omega") ? std::optional(vm["omega"].as<double>()) : std::nullopt};
        if (r.interval < 0 || !std::isfinite(r.end) || !std::isfinite(r.cfl) || !std::isfinite(r.perturb) ||
            !(r.cfl > 0 && r.cfl <= 1 && r.end > 0) ||
            !(std::abs(r.perturb) < 1) || (wave && (r.mesh.length != 1 || r.perturb != 0)) ||
            (name != "grhd_rotating_star" && vm.count("omega")))
            throw std::invalid_argument("Unsupported AMR parameters");
        switch (vm["order"].as<int>()) {
        case 1: execute<1>(r); break;
        case 2: execute<2>(r); break;
        case 3: execute<3>(r); break;
        case 4: execute<4>(r); break;
        default: throw std::invalid_argument("Expected order from 1 through 4");
        }
    } catch (std::exception const &e) {
        std::fprintf(stderr, "Relativistic AMR failed: %s\n", e.what());
        result = 1;
    }
    auto const status = dist::maximum({double(result), 0., 0., 0.});
    if (!dist::rank()) hpx::finalize();
    return int(status[0]);
}

} // namespace

int main(int argc, char **argv) {
    po::options_description options("Synchronized relativistic AMR");
    options.add_options()
        ("problem", po::value<std::string>()->default_value("gauge_wave"),
            "gauge_wave, grhd_tov, grhd_rotating_star or grmhd_tov")
        ("order", po::value<int>()->default_value(3), "ADER-DG order 2, 3 or 4, or 1 for cell averages")
        ("width", po::value<int>()->default_value(8), "base cells per axis")
        ("block", po::value<int>()->default_value(2), "even cells per block axis")
        ("levels", po::value<int>()->default_value(1), "additional dyadic levels")
        ("length", po::value<double>(), "box length, defaults to 1 for waves and 40 for stars")
        ("end", po::value<double>()->default_value(0.1), "end time")
        ("cfl", po::value<double>()->default_value(0.5), "multidimensional CFL")
        ("regrid", po::value<int>()->default_value(2), "steps between regrids, 0 freezes the initial mesh")
        ("omega", po::value<double>(), "uniform stellar angular velocity")
        ("perturb", po::value<double>()->default_value(0), "fractional initial stellar pressure offset");
    hpx::init_params params;
    params.cfg = {"hpx.run_hpx_main!=1", "hpx.stacks.small_size=1048576"};
    params.desc_cmdline = options;
    octoII::registerWorkerTraps();
    return hpx::init(run, argc, argv, params);
}
