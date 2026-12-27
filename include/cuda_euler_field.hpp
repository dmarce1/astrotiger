// Fixed-layout, gas-only periodic Euler-Poisson coupling.
#pragma once

#include <memory>

#include "cuda_hydro.hpp"

namespace astro_cuda::hydro {

// Host descriptors in mesh order. start indexes the resident DG batch.
struct EulerPatch {
    int start, n, lo[3], hi[3];
};

class EulerField {
    struct Impl;
    std::unique_ptr<Impl> impl_;

public:
    EulerField(int width, double length, double constant, EulerPatch const *patches, int count);
    ~EulerField();

    // A fresh solve initializes the field history. An accepted hydro step
    // retains the old potential and forms the field part of the work.
    void solve(EulerView view, bool step);

    // Device pointers in DG batch order. Acceleration is interleaved xyz.
    double const *potential() const;
    double const *previous() const;
    double const *acceleration() const;
    double const *residualWork() const;

    double binding() const;
    double residual() const;
    double maximum() const;
    void read(double *potential, double *acceleration) const;
};

}    // namespace astro_cuda::hydro
