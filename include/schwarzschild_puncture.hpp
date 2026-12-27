// Single nonspinning, unboosted Schwarzschild puncture. G = c = M = 1.
#pragma once

#include <array>
#include <cstddef>
#include <iosfwd>

#include "fo_ccz4.hpp"

namespace fo_ccz4::puncture {

using Position = std::array<double, 3>;

State initial(Position const &x);
Parameters gauge();

struct Diagnostics {
    double minLapse{}, minPhi{}, maxShift{}, maxK{}, maxTheta{};
    double hamiltonian{}, momentum{}, reduction{};
};

struct Result {
    Diagnostics initial, final;
    std::size_t limitedElements{}, nodes{}, steps{};
    double time{};
};

// P3 DG on the outer elements and seven WENO points per dimension
// on the inner elements. The puncture lies between subcell centers.
Result evolve(int cells, double finalTime, double length = 12., double cfl = 0.25,
    std::ostream *history = nullptr, int interval = 0);

} // namespace fo_ccz4::puncture

namespace problems {

struct Run;
void runSchwarzschildPuncture(Run const &run);

} // namespace problems
