// Host-facing interface for patch-owner work between HPX exchanges.
#pragma once

#include <cstddef>
#include <memory>

#include "cuda_hydro.hpp"

namespace astro_cuda::hydro {

struct GravityCenter {
    double x[3];
};

void correctOwnerGravity(int count, GravityCenter const *centers, double const *fit, double *g);
void kickOwnerGravity(int count, Modes<3, false> *cells, double const *g,
    double dt, double *work, double *heat, double *oldPhi, double const *newPhi);

// Adjacency is in accepted register order per cell. Imported strip cells
// follow the owned prefix and require no rows or energy state.
class OwnerWork {
    struct Impl;
    std::unique_ptr<Impl> impl_;

public:
    OwnerWork();
    ~OwnerWork();
    int start(int cells, int total, int const *row, int const *other, double const *transfer,
        double const *mid, double const *energy, double const *heat, double const *work);
    void balance(int const *levels, double *out);
    void offers(double const *balance, double *out);
    int sweep(double const *share);
    void commit(double *energy);
};

}    // namespace astro_cuda::hydro
