#include <cstdio>
#include <exception>
#include <string>

#include <fftw3-hpx-runtime.hpp>
#include <hpx/hpx_init.hpp>

#include "study.hpp"

namespace {

int run(hpx::program_options::variables_map& options) {
    try {
        manufactured::study(options["physics"].as<std::string>(), options["min-width"].as<int>(),
            options["max-width"].as<int>(), options.count("check") != 0);
    } catch (std::exception const& error) {
        std::fprintf(stderr, "mms_physics: %s\n", error.what());
        hpx::finalize();
        return 1;
    }
    return hpx::finalize();
}

}    // namespace

int main(int argc, char* argv[]) {
    using namespace hpx::program_options;
    options_description options("Periodic manufactured solutions");
    // clang-format off
    options.add_options()
        ("physics", value<std::string>()->default_value("all"),
            "single, coupled, all, matrix or a + separated set of hydro, mhd, radiation, gravity, gr, nuclear")
        ("min-width", value<int>()->default_value(8), "Coarsest power-of-two width")
        ("max-width", value<int>()->default_value(32), "Finest power-of-two width")
        ("check", "Require convergence in every active block");
    // clang-format on
    hpx::init_params params;
    params.cfg = {"hpx.os_threads=1", "hpx.stacks.small_size=1048576"};
    params.desc_cmdline = options;
    fftw_hpx::configure_runtime(params);
    return hpx::init(run, argc, argv, params);
}
