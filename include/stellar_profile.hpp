// Optional, single-thread sampling for the isolated stellar benchmark.
// The normal solvers do not write markers or start a timer.
#pragma once

#if defined(ASTROTIGER_SMOOTHER_TIMING) || defined(ASTROTIGER_SURFACE_TIMING)
#include <chrono>
#include <cstddef>

namespace stellar_profile {

// Single-thread benchmark counters. Reset after equilibrium recovery.
using Clock = std::chrono::steady_clock;
#ifdef ASTROTIGER_SURFACE_TIMING
inline Clock::duration surfaceTime{};
inline std::size_t surfacePacks = 0;

struct SurfaceTimer {
    Clock::time_point start = Clock::now();
    ~SurfaceTimer() {
        surfaceTime += Clock::now() - start;
    }
};
#else
inline Clock::duration smootherTime{};
inline std::size_t smootherCalls = 0;

struct SmootherTimer {
    Clock::time_point start = Clock::now();
    ~SmootherTimer() {
        smootherTime += Clock::now() - start;
        ++smootherCalls;
    }
};

#endif
}    // namespace stellar_profile
#endif

#ifdef ASTROTIGER_NODAL_PROFILE
#include <csignal>
#include <iosfwd>

namespace stellar_profile {

// Only a single signal-safe store is needed at a region boundary.
// Decode the power-of-two width in the sampler, outside the stencil.
enum Region : unsigned {
    idle,
    hydro_other,
    classify,
    fv_lines,
    fv_outer,
    fv_lift,
    fv_riemann,
    fv_balance,
    fv_rates,
    fv_finish,
    fv_empty,
    fv_capacity,
    fv_transport,
    dg_outer,
    dg_predict,
    dg_correct,
    gas_work,
    projection,
    rk_mix,
    deposit,
    gather,
    poisson,
    james,
    forward,
    reverse,
    ghosts,
    restrict_adjoint,
    prolong,
    count
};
inline std::sig_atomic_t volatile active = idle;
inline std::sig_atomic_t volatile emptyCell = 0;
inline void mark(Region region, unsigned width = 0) {
    active = region + (width << 8);
}

void start(std::ostream &out, unsigned finest);
void print(std::ostream &out, unsigned finest);
void stop();

}    // namespace stellar_profile

#define STELLAR_REGION(region, ...) \
    ::stellar_profile::mark(::stellar_profile::region __VA_OPT__(, ) __VA_ARGS__)
#else
#define STELLAR_REGION(...) ((void) 0)
#endif
