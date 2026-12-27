// Per-process wall times on the single AMR driver thread of control. HPX
// may migrate that task, so these counters must not be thread-local.
#pragma once

#include <array>
#include <chrono>
#include <cstddef>
#include <cstdio>
#include <cstdlib>
#include <string_view>

#include "amr_collectives.hpp"

namespace amr::distributed::profile {

using Clock = std::chrono::steady_clock;
inline auto const setting = std::getenv("ASTROTIGER_AMR_PROFILE");
inline bool const enabled = setting != nullptr;
inline bool const sync = enabled && std::string_view(setting) == "sync";

// Use the driver's local clock only. Matching sequence numbers across ranks
// requires no instrumentation messages. Compare timestamps on one host.
inline long long nanoseconds(Clock::time_point time) {
    return std::chrono::duration_cast<std::chrono::nanoseconds>(time.time_since_epoch()).count();
}

inline void ownership(auto const &layout, auto const &owners, std::size_t site) {
    if (!sync) {
        return;
    }
    std::array<std::size_t, 15> cells{}, patches{};
    unsigned populated = 0;
    for (std::size_t p = 0; p < layout.size(); ++p) {
        auto const &[level, box] = layout[p];
        populated |= 1u << level;
        if (owners[p] == site) {
            ++patches[level];
            cells[level] += box.volume();
        }
    }
    for (std::size_t level = 0; level < cells.size(); ++level) {
        if (populated & (1u << level)) {
            std::fprintf(stderr, "amr_level site=%zu level=%zu patches=%zu cells=%zu\n",
                site, level, patches[level], cells[level]);
        }
    }
}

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
            auto const end = Clock::now();
            counter.seconds += std::chrono::duration<double>(end - start).count();
            if (sync && &counter == &limits) {
                std::fprintf(stderr,
                    "amr_maximum site=%zu call=%zu begin_ns=%lld end_ns=%lld\n",
                    rank(), counter.calls, nanoseconds(start), nanoseconds(end));
            }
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
