// Link the production entry point and inspect each OS worker independently.
#include <cfenv>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <stdexcept>

#include <hpx/hpx.hpp>

#include "hpx_worker_traps.hpp"
#include "problems.hpp"

bool processOptions(int, char *[]) {
    int const original = fegetexcept();
    try {
        octoII::OptionParsingEnvironment const parsing;
        std::feraiseexcept(FE_OVERFLOW);
        throw std::invalid_argument("Simulated option error");
    } catch (std::invalid_argument const &) {
        if (fegetexcept() != original)
            throw std::runtime_error("Option error changed the worker trap mask");
    }
    return true;
}

void problems::list() {
    throw std::logic_error("Unexpected problem listing");
}

void problems::run(Options const &) {
    auto const count = hpx::this_thread::get_pool()->get_os_thread_count();
    if (count < 2)
        throw std::runtime_error("Expected at least two HPX workers");
    for (std::size_t worker = 0; worker < count; ++worker) {
        hpx::launch::async_policy const policy(hpx::threads::thread_priority::bound,
            hpx::threads::thread_stacksize::default_,
            hpx::threads::thread_schedule_hint(static_cast<std::int16_t>(worker)));
        hpx::async(policy, [worker] {
            if (hpx::get_local_worker_thread_num() != worker)
                throw std::runtime_error("HPX did not run the probe on the requested worker");
            constexpr int traps = FE_INVALID | FE_DIVBYZERO | FE_OVERFLOW;
            // feenableexcept reports the previous mask, or -1 on platforms
            // without hardware trap support. Never credit the newly set bits.
            int const previous = feenableexcept(traps);
            std::fprintf(stderr, "HPX worker %zu trap mask %d, required %d\n", worker, previous, traps);
            if (previous == -1)
                std::fprintf(stderr, "Hardware floating-point traps unavailable\n");
            else if ((previous & traps) != traps)
                throw std::runtime_error("Missing floating-point traps on HPX worker");
        }).get();
    }
}
