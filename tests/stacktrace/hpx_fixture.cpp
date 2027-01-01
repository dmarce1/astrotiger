// Copyright (c) 2026 AUTHORS
// Distributed under the Boost Software License, Version 1.0.

// Exercise the production main, HPX startup callback and floating-point traps.
// Only the command-line parser and problem dispatch are replaced.
#include <cfenv>
#include <cstdio>
#include <cstdlib>
#include <stdexcept>

#include <hpx/include/actions.hpp>
#include <hpx/include/async.hpp>
#include <hpx/runtime_distributed/find_all_localities.hpp>
#include <hpx/runtime_local/get_locality_id.hpp>
#include <signal.h>

#include "problems.hpp"

[[gnu::noinline]] void crash_marker_stacktrace_worker(bool crash) {
    std::fprintf(stderr, "WORKER_READY locality=%u\n", hpx::get_locality_id());
    std::fflush(stderr);
    if (crash) {
        raise(SIGABRT);
    }
}
HPX_PLAIN_ACTION(crash_marker_stacktrace_worker, inspect_stacktrace_worker_action);

[[gnu::noinline]] void crash_marker_stacktrace_fpe() {
    // Traps are optional on AArch64. Still exercise the HPX signal handler
    // there, but require main to have enabled the trap wherever supported.
    int const previous = feenableexcept(FE_DIVBYZERO);
    if (previous == -1) {
        std::fprintf(stderr, "FE_DIVBYZERO traps unavailable, raising SIGFPE directly\n");
        raise(SIGFPE);
    } else if (previous & FE_DIVBYZERO) {
        std::feraiseexcept(FE_DIVBYZERO);
    }
}

bool processOptions(int, char*[]) {
    std::fprintf(stderr, "CONSOLE_MAIN locality=%u\n", hpx::get_locality_id());
    std::fflush(stderr);
    return true;
}

void problems::list() {
    throw std::logic_error("Unexpected problem listing");
}

void problems::run(Options const&) {
    auto const remote = hpx::find_remote_localities();
    bool const crash = std::getenv("OCTOII_TEST_STACKTRACE_CRASH") != nullptr;
    if (remote.empty()) {
        if (crash) {
            crash_marker_stacktrace_fpe();
            throw std::runtime_error("Floating-point trap did not fire");
        }
        return;
    }
    if (hpx::get_locality_id() != 0 || remote.size() != 1) {
        throw std::runtime_error("Expected one console and one worker");
    }
    hpx::async<inspect_stacktrace_worker_action>(remote.front(), crash).get();
}
