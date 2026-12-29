// Slab Poisson solvers with second-order forces, collective across HPX workers.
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
        bool gpu = false, gravity::Method method = gravity::Method::multigrid,
        bool p3mClouds = false);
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
    // Periodic P3M grid only. Consume the local particle density and
    // replace the field by the cloud mesh minus the full grid contribution.
    void solveP3mCorrection(Result &traffic);
    double background() const;    // Physical mean density before centering.

    // Global periodic indices. Potential rows include the two adjoining
    // ghost planes. Acceleration is defined on the owned planes only.
    std::span<double const> potentialRow(int i, int j) const;
    double potential(int i, int j, int k) const;
    std::array<double, 3> acceleration(int i, int j, int k) const;
    // Retain the derivative through the full weighted gather when individual
    // samples could exceed double range. Use wideAcceleration only in this mode.
    bool wideGather() const;
    std::array<long double, 3> wideAcceleration(int i, int j, int k) const;

private:
    friend class IsolatedPoisson;
    struct Impl;
    std::unique_ptr<Impl> impl_;
};

#ifdef OCTOII_DISTRIBUTED_GRAVITY
// 3D free-space V-cycle with fixed multipole face values. Fill the owned
// density slab before each solve. Empty owners participate in collectives.
// Fields use global indices on owned cells, without periodic wrapping.
class IsolatedPoisson {
public:
    IsolatedPoisson(int width, double length, double constant, int degree = 4);
    ~IsolatedPoisson();
    int firstPlane() const;
    int planeCount() const;
    std::size_t owner(int i) const;
    double spacing() const;
    std::span<double> scalarSource();
    // Optional local timing covers the moment fold and physical face fill.
    double solve(Result &traffic, double *boundarySeconds = nullptr);
    bool outsideExpansion() const;
    double potential(int i, int j, int k) const;
    std::array<double, 3> acceleration(int i, int j, int k) const;

private:
    std::unique_ptr<PeriodicPoisson::Impl> impl_;
};
#endif

}    // namespace amr::distributed
