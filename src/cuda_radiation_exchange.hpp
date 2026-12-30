#pragma once

#include <array>
#include <cstddef>
#include <memory>
#include <vector>

#include "cuda_backend.hpp"
#include "opacities.hpp"

namespace astro_cuda {

// Existing local gray slab representation in stored units. rho = 1, no tracer.
struct SlabCell {
    std::array<double, 2> u;    // E, F_x / c
    double gas, mx;
};

struct SlabExchange {
    double c, amu, kB, aR;
    double mu, gamma, ratio, dt;
    Opacities opacity;
};

// One workspace per HPX owner. Only scratch storage survives a step.
class SlabWorkspace {
    struct Storage;
    std::unique_ptr<Storage> storage_;

public:
    SlabWorkspace();
    ~SlabWorkspace();
    SlabWorkspace(SlabWorkspace const &) = delete;
    SlabWorkspace &operator=(SlabWorkspace const &) = delete;

    // A false result leaves every post-transport input intact for CPU replay.
    // Explicit device errors throw into the existing owner failure vote.
    bool exchange(std::vector<SlabCell> &cells, SlabExchange const &parameters);
};

}    // namespace astro_cuda
