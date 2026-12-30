#pragma once

#include <memory>
#include <mutex>
#include <stdexcept>

#include <fftw3.h>

namespace gravity::detail {

// FFTW execution is independent between solvers, but its planner and
// destruction routines access process-wide state. All local solvers share this guard.
inline std::mutex gravityPlanner;

struct DestroyPlan {
    void operator()(fftw_plan plan) const {
        std::lock_guard guard(gravityPlanner);
        fftw_destroy_plan(plan);
    }
};

using Plan = std::unique_ptr<fftw_plan_s, DestroyPlan>;

inline Plan makePlan(auto planner, auto... args) {
    std::lock_guard guard(gravityPlanner);
    auto *plan = planner(args..., FFTW_ESTIMATE);
    if (!plan)
        throw std::runtime_error("Cannot create local FFTW plan");
    return Plan(plan);
}

}    // namespace gravity::detail
