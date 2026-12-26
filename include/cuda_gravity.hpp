#pragma once

#include <memory>
#include <utility>

namespace astro_cuda {

// Reuse the entire V-cycle hierarchy across solves and Hermite planes.
// The caller constructs the physical boundary and scales the source.
class Gravity {
public:
    Gravity(int width, int order, bool periodic);
    ~Gravity();

    // Return cycle count and relative L2 residual. Only the fine grid is
    // exchanged with the caller. Periodic halos are restored on the host.
    std::pair<int, double> solve(double *phi, double const *rhs, double sourceNorm,
        double tolerance, int maxCycles, int symmetricCycles);

private:
    struct Impl;
    std::unique_ptr<Impl> impl_;
};

}    // namespace astro_cuda
