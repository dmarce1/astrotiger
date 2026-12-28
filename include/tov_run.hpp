// Three-dimensional, dynamical-spacetime Valencia star benchmarks.
#pragma once

#include <cstddef>

#include "tov.hpp"
#include "valencia_limiter.hpp"

namespace tov {

struct Diagnostics {
    double centralDensity{}, centralLapse{}, baryonMass{}, maxSpeed{};
    double hamiltonianL2{}, momentumL2{}, maxAbsK{};
    double magneticEnergy{}, maxField{}, divBL2{};
};

struct Result {
    Diagnostics initial{}, final{};
    valencia::Statistics stats{};
    std::size_t steps{};
    double time{};
};

// Canonical test settings, with no filesystem output.
Result evolve(bool magnetized, int width, int order, double length, double finalTime,
    double cfl = 0.25, valencia::Eos eos = gamma);

} // namespace tov

namespace problems {

struct Run;
void runTov(Run const &run);

} // namespace problems
