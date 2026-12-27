// Periodic AMR Poisson solve with second-order forces, collective across patch workers.
#pragma once

#include <array>
#include <cstddef>
#include <memory>
#include <span>

#include "gravity.hpp"

namespace amr::distributed {

struct Result;

class PeriodicPoisson {
public:
    static void checkMethod(gravity::Method method);
    PeriodicPoisson(int width, double length, double constant, int symmetricCycles = 0,
        bool gpu = false, gravity::Method method = gravity::Method::multigrid);
    ~PeriodicPoisson();
    bool device() const;
    double spacing() const;

    // Physical potential after solve: low x ghost, owned planes, high
    // x ghost. Empty owners have no ghosts. The device pointer is null
    // when not running the CUDA solver or when there are no owned planes.
    std::span<double const> potentialSlab() const;
    double const *deviceSlab() const;

    // Consecutive global x planes, with k contiguous. Empty ranks still
    // participate in solve(). The source is consumed in place.
    int firstPlane() const;
    int planeCount() const;
    std::size_t owner(int i) const;
    std::span<double> scalarSource();
    double solve(Result &traffic);
    double background() const;    // Physical mean density before centering.

    // Global periodic indices. Potential rows include the two adjoining
    // ghost planes. Acceleration is defined on the owned planes only.
    std::span<double const> potentialRow(int i, int j) const;
    double potential(int i, int j, int k) const;
    std::array<double, 3> acceleration(int i, int j, int k) const;

private:
    struct Impl;
    std::unique_ptr<Impl> impl_;
};

}    // namespace amr::distributed
