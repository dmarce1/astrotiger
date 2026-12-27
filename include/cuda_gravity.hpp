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

    // The production driver knows when the interior starts at zero and
    // when two solves share the same RHS. Never infer either from pointers.
    enum class Pass {
        supplied,           // Original padded input/output contract of solve().
        compactPeriodic,    // Return n^3 values, without unused halos.
        exterior,           // Upload the supplied halo around a zero interior.
        grounded,           // Zero boundaries, return only interior face layers.
        screened            // Reuse the preceding grounded state with new ghosts.
    };
    std::pair<int, double> solvePass(Pass pass, double *phi, double const *rhs, double sourceNorm,
        double tolerance, int maxCycles, int symmetricCycles);

    // Compact device interiors for a periodic, symmetric Euler solve. Fill
    // the normalized source before solving. The returned potential is in
    // solver units and still needs gauge fixing by the device caller.
    double *periodicSource();
    double *solvePeriodic(double sourceNorm, double tolerance, int cycles, double &residual);

private:
    struct Impl;
    std::unique_ptr<Impl> impl_;
};

}    // namespace astro_cuda
