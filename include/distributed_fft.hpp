#pragma once

#include <array>
#include <cstddef>
#include <memory>
#include <span>

#include "gravity.hpp"

namespace gravity {

// Construct, solve and destroy in the same order on all HPX localities.
// The input is a balanced x slab of the unpadded mesh, last index fastest.
// Empty slabs participate too. Each solve consumes the scalar source.
class DistributedFft {
public:
    // Particle evolution adds its own short-range forces. Cell-centered
    // P3M includes the direct stencil in the returned potential.
    enum class Split { none, particle, grid };
    DistributedFft(int n, double length, double G, Boundary boundary,
        int dimensions = 3, int order = 2, Split split = Split::none);
    ~DistributedFft();

    int firstPlane() const;
    int planeCount() const;
    std::size_t owner(int i) const;
    double spacing() const;
    double background() const;
    std::span<double> scalarSource();
    // Optional local elapsed milliseconds. Packing and unpacking include
    // the HPX plane exchanges. Transforms include hpxfft's transposes.
    struct Timings {
        double redistribute = 0;
        double transforms = 0;
    };
    void solve(Timings *timings = nullptr);
    // Collective on periodic Split::grid. Consume the particle density to
    // compute the cloud mesh field minus the full grid field in place.
    void solveP3mCorrection();

    // Includes order/2 x ghost planes on each side. Isolated fields also
    // store y and (in 3D) z ghosts. Periodic transverse indices wrap.
    std::span<double const> potentialSlab() const;
    double const *potentialRow(int i, int j) const;
    double potential(int i, int j, int k = 0) const;
    bool wideGather() const;
    std::array<double, 3> acceleration(int i, int j, int k = 0) const;

    // Logical outgoing peer payloads for the last solve, excluding reductions.
    std::size_t bytes() const;
    std::size_t packets() const;
    // True only if this locality ran a device multiplier on the last solve.
    bool usedGpu() const;

private:
    struct Impl;
    std::unique_ptr<Impl> impl_;
};

}    // namespace gravity
