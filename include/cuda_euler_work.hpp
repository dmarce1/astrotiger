#pragma once

#include <cstddef>
#include <memory>

#include "cuda_hydro.hpp"

namespace astro_cuda::hydro {

// Work is retained across a single hydro attempt. Both kicks
// use the physical half-step. All arrays stay in CUDA batch order.
class EulerWork {
    struct Impl;
    std::unique_ptr<Impl> impl_;
    void settle(EulerView view);

public:
    EulerWork();
    ~EulerWork();

    void first(EulerView view, double const *acceleration, double half);
    // Particle charges accumulate in the same device buffer as the gas.
    double *data() const;
    // Consumes the accepted face register. A cold cell can reuse the
    // expired mass planes for the two neighboring-cell budgets.
    void finish(EulerView view, double const *acceleration, double half, double const *previous,
        double const *potential, double const *residualWork);

    // At fixed time the caller fills the binding difference directly,
    // with one trailing scalar for the periodic background.
    double *beginRemap(EulerView view);
    void settleRemap(EulerView view);
    // Return one byte per cell in CUDA batch order. Reuses the mass register.
    void tag(EulerView view, double threshold, unsigned char *hostTags);
};

std::size_t completedEulerWork() noexcept;
std::size_t eulerHeatSweeps() noexcept;

}    // namespace astro_cuda::hydro
