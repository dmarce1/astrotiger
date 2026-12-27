// Stationary ingoing Kerr-Schild solution in Cartesian coordinates, G=c=M=1.
#pragma once

#include <array>
#include <cstddef>

#include "fo_ccz4.hpp"

namespace fo_ccz4::kerr_schild {

using Vector = std::array<double, 3>;

// Static spatial profile for advective 1+log slicing.
struct Slicing {
    double k0;
    Vector dK0;
};

struct Data {
    State state;
    Slicing slicing;
};

Data sample(Vector const &x, double spin);
Parameters gauge();
State stationaryRhs(State const &u, Gradient const &du, Slicing const &reference);

struct Errors {
    double lapse{}, shift{}, conformalFactor{}, traceK{}, fields{};
    double hamiltonian{}, momentum{};
};

struct Result {
    Errors initial, final;
    std::size_t steps{};
    double time{};
};

// The cube [1,5]^3 avoids the ring singularity. Spin is J/M^2 about +z.
Result evolve(double spin, int cells, int order, double finalTime, double cfl = 0.25);

} // namespace fo_ccz4::kerr_schild

namespace problems {

struct Run;
void runKerrSchild(Run const &run);

} // namespace problems
