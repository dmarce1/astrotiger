// Select a problem once, before entering the physics-specific timestep loop.
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <exception>
#include <string>
#include <utility>
#include <vector>

#include <hpx/hpx_init.hpp>

#include "options.hpp"
#include "problems.hpp"
#include "util.hpp"

int hpx_main(int argc, char* argv[]) {
    try {
        if (processOptions(argc, argv)) {
            auto const& options = getOptions();
            if (options.run.listProblems) {
                problems::list();
            } else {
                enableFPE();
                // Exclude HPX/MPI startup, option distribution and shutdown
                // from matched problem timings. Leave normal CLI output alone.
                using Clock = std::chrono::steady_clock;
                bool const timing = std::getenv("ASTROTIGER_TIME_PROBLEM") != nullptr;
                auto const start = timing ? Clock::now() : Clock::time_point{};
                problems::run(options);
                if (timing) {
                    std::chrono::duration<double> const elapsed = Clock::now() - start;
                    std::printf("problem_seconds=%.9f\n", elapsed.count());
                }
            }
        }
    } catch (std::exception const& error) {
        std::fprintf(stderr, "astrotiger: %s\n", error.what());
        hpx::finalize();
        return 1;
    }
    return hpx::finalize();
}

int main(int argc, char* argv[]) {
#ifndef NDEBUG
    installFpeHandler();
#endif
    std::vector<std::string> cfg = {"hpx.commandline.allow_unknown=1"};
    cfg.push_back("hpx.stacks.small_size=1048576");
    hpx::init_params init_params;
    init_params.cfg = std::move(cfg);
    auto rc = hpx::init(argc, argv, init_params);
    return rc;
}
