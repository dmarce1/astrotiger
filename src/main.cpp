// Select a problem once, before entering the physics-specific timestep loop.
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <exception>
#include <string>
#include <utility>
#include <vector>

#include <hpx/hpx_init.hpp>
#include <hpx/program_options/errors.hpp>
#include <hpx/runtime_local/get_locality_id.hpp>
#include <hpx/runtime_local/startup_function.hpp>

#ifdef OCTOII_CUDA
#include "fld_startup.hpp"
#endif
#include "hpx_worker_traps.hpp"
#include "options.hpp"
#include "problems.hpp"
#include "stack_trace.hpp"

int hpx_main(int argc, char* argv[]) {
    try {
        if (processOptions(argc, argv)) {
            auto const& options = getOptions();
            if (options.run.listProblems) {
                problems::list();
            } else {
                // Exclude HPX startup, option distribution and shutdown
                // from matched problem timings. Leave normal CLI output alone.
                using Clock = std::chrono::steady_clock;
                bool const timing = std::getenv("OCTOII_TIME_PROBLEM") != nullptr;
                auto const start = timing ? Clock::now() : Clock::time_point{};
                problems::run(options);
                if (timing) {
                    std::chrono::duration<double> const elapsed = Clock::now() - start;
                    std::printf("problem_seconds=%.9f\n", elapsed.count());
                }
            }
        }
    } catch (std::exception const& error) {
        std::fprintf(stderr, "octoII: %s\n", error.what());
        hpx::finalize();
        return 1;
    }
    return hpx::finalize();
}

int main(int argc, char* argv[]) {
#ifdef OCTOII_CUDA
    auto const fldStartup = fld::gpu::startContext(argc, argv);
#endif
    octoII::registerWorkerTraps();
    // HPX sets its own handlers during initialization. The startup callback
    // also runs on worker localities that never enter hpx_main.
    octoII::debug::stacktrace_handler stacktrace;
    hpx::register_startup_function([&stacktrace]() {
        stacktrace.install(hpx::get_locality_id());
    });
    std::vector<std::string> cfg = {"hpx.commandline.allow_unknown=1"};
    cfg.push_back("hpx.stacks.small_size=1048576");
    hpx::init_params init_params;
    init_params.cfg = std::move(cfg);
    try {
        return hpx::init(argc, argv, init_params);
    } catch (hpx::program_options::invalid_command_line_syntax const& error) {
        std::fprintf(stderr, "octoII: %s\nUse --help to see available options.\n", error.what());
        return 1;
    }
}
