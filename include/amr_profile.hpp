// Per-process wall times on the single AMR driver thread of control. HPX
// may migrate that task, so these counters must not be thread-local.
#pragma once

#include <chrono>
#include <cstddef>
#include <cstdio>
#include <cstdlib>

namespace amr::distributed::profile {

using Clock = std::chrono::steady_clock;
inline bool const enabled = std::getenv("ASTROTIGER_AMR_PROFILE") != nullptr;

inline Clock::time_point now() {
    return enabled ? Clock::now() : Clock::time_point{};
}

inline double seconds(Clock::time_point start) {
    return std::chrono::duration<double>(Clock::now() - start).count();
}

struct Counter {
    double seconds = 0;
    std::size_t calls = 0;
};

inline Counter buffers, limits;

struct Measure {
    Counter &counter;
    Clock::time_point start = now();

    ~Measure() {
        if (enabled) {
            ++counter.calls;
            counter.seconds += profile::seconds(start);
        }
    }
};

// Worker elapsed time includes setup, evolution, teardown and all waits.
// Collective times include any skew between the arrival times of the ranks.
struct Worker {
    std::size_t site;
    Clock::time_point start = now(), initialized{}, finished{};
    Counter initialBuffers = buffers, initialLimits = limits;

    ~Worker() {
        if (enabled && finished != Clock::time_point{}) {
            auto const elapsed = seconds(start);
            std::fprintf(stderr,
                "amr_worker site=%zu total=%.9f setup=%.9f evolve=%.9f exchange=%.9f "
                "reduction=%.9f exchanges=%zu reductions=%zu\n",
                site, elapsed, std::chrono::duration<double>(initialized - start).count(),
                std::chrono::duration<double>(finished - initialized).count(),
                buffers.seconds - initialBuffers.seconds, limits.seconds - initialLimits.seconds,
                buffers.calls - initialBuffers.calls, limits.calls - initialLimits.calls);
        }
    }
};

}    // namespace amr::distributed::profile
