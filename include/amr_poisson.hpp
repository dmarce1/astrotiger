// Second-order periodic AMR Poisson solve, collective across patch workers.
#pragma once

#include <array>
#include <memory>
#include <span>

namespace amr::distributed {

struct Result;

class PeriodicPoisson {
public:
    PeriodicPoisson(int width, double length, double constant, int symmetricCycles = 0);
    ~PeriodicPoisson();

    // The console's compact projection buffer doubles as the returned field.
    // Only the console deposits density and samples the finished solution.
    std::span<double> scalarSource();
    double solve(Result &traffic);
    std::span<double const> potentialRow(int i, int j) const;
    double potential(int i, int j, int k) const;
    std::array<double, 3> acceleration(int i, int j, int k) const;

private:
    struct Impl;
    std::unique_ptr<Impl> impl_;
};

}    // namespace amr::distributed
