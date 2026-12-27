#pragma once

#include <cstddef>
#include <memory>

#include "cuda_hydro.hpp"

namespace astro_cuda::hydro {

// Work is retained across a single gas-only hydro attempt. Both kicks
// use the physical half-step. All arrays stay in CUDA batch order.
class EulerWork {
    struct Impl;
    std::unique_ptr<Impl> impl_;

public:
    EulerWork();
    ~EulerWork();

    void first(EulerView view, double const *acceleration, double half);
    // Consumes the accepted face register. A cold cell can reuse the
    // expired mass planes for the two neighboring-cell budgets.
    void finish(EulerView view, double const *acceleration, double half, double const *previous,
        double const *potential, double const *residualWork);
};

std::size_t completedEulerWork() noexcept;
std::size_t eulerHeatSweeps() noexcept;

}    // namespace astro_cuda::hydro
