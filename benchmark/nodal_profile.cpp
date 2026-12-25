// Single-thread Linux benchmark only. No I/O or allocation in the signal handler.
#include <array>
#include <atomic>
#include <bit>
#include <cerrno>
#include <csignal>
#include <cstdlib>
#include <ctime>
#include <ostream>
#include <stdexcept>
#include <system_error>

#include "stellar_profile.hpp"

namespace stellar_profile {
namespace {
    constexpr std::array names{"idle", "hydro_other", "classify", "fv_lines", "fv_outer", "fv_lift",
        "fv_riemann", "fv_balance", "fv_rates", "fv_finish", "fv_empty", "fv_capacity",
        "fv_transport", "dg_outer", "dg_predict", "dg_correct", "gas_work", "projection", "rk_mix",
        "deposit", "gather", "poisson", "james", "forward", "reverse", "ghosts", "restrict_adjoint",
        "prolong"};
    static_assert(names.size() == count && count < 256);
    using Counter = std::atomic<unsigned>;
    static_assert(Counter::is_always_lock_free);
    // Level zero is reserved for regions outside the multigrid cycle.
    std::array<Counter, count + 31 * (count - forward)> hits{};
    Counter missed{};
    timer_t timer;
    long interval;

    constexpr unsigned index(unsigned region, unsigned level) {
        return region + level * (count - forward);
    }

    void sample(int, siginfo_t *info, void *) {
        unsigned const tag = active;
        if (tag == idle)
            return;
        unsigned const width = tag >> 8;
        unsigned region = tag & 255;
        // Keep any actual gas/vacuum interface work in its flux region.
        if ((region == fv_lines || region == fv_finish) && emptyCell)
            region = fv_empty;
        auto const bucket = index(region, width ? std::countr_zero(width) : 0);
        hits[bucket].fetch_add(1, std::memory_order_relaxed);
        if (info->si_overrun > 0)
            missed.fetch_add(info->si_overrun, std::memory_order_relaxed);
    }

    void columns(std::ostream &out, unsigned finest, bool header) {
        for (unsigned r = 1; r < count; ++r) {
            for (unsigned level = r >= forward ? 1 : 0;
                level <= (r >= forward ? std::bit_width(finest) - 1 : 0); ++level) {
                if (header) {
                    out << ",samples_" << names[r];
                    if (level)
                        out << '_' << (1u << level);
                } else {
                    out << ',' << hits[index(r, level)].load();
                }
            }
        }
    }
}    // namespace

void start(std::ostream &out, unsigned finest) {
    auto const *us = std::getenv("ASTROTIGER_SAMPLE_US");
    interval = us ? std::strtol(us, nullptr, 10) : 131;
    if (interval < 50 || interval > 10000)
        throw std::invalid_argument("Expected a sampling interval of 50 to 10000 microseconds");
    struct sigaction action{};
    action.sa_sigaction = sample;
    action.sa_flags = SA_SIGINFO | SA_RESTART;
    sigemptyset(&action.sa_mask);
    sigevent event{};
    event.sigev_notify = SIGEV_SIGNAL;
    event.sigev_signo = SIGPROF;
    active = idle;
    itimerspec spec{};
    spec.it_interval.tv_nsec = spec.it_value.tv_nsec = interval * 1000;
    if (sigaction(SIGPROF, &action, nullptr) || timer_create(CLOCK_MONOTONIC, &event, &timer) ||
        timer_settime(timer, 0, &spec, nullptr))
        throw std::system_error(errno, std::generic_category(), "stellar sampling timer");
    out << ",interval_us,overruns";
    columns(out, finest, true);
}

void print(std::ostream &out, unsigned finest) {
    out << ',' << interval << ',' << missed.load();
    columns(out, finest, false);
}

void stop() {
    timer_delete(timer);
}
}    // namespace stellar_profile
