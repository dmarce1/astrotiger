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
    double time{}, maxDisplacement{}; // peak distance of the grid origin from its initial location
};

enum class Symmetry { none, cubic };

// The requested cells and length describe the analysis cube. A stretched
// exterior buffer adds cells/4 DG elements to each end of each axis.
// Symmetry::cubic evolves just x >= y >= z >= 0 for a centered hole.
// Counts and norms refer to the corresponding full grid in either mode.
// P3 DG on the outer elements and seven WENO points per dimension
// on the inner elements. A translating grid keeps the puncture between
// subcell centers. A nonzero thetaDipole seeds an optional antisymmetric
// constraint perturbation Theta = thetaDipole * x * exp(-r^2) at t=0.
Result evolve(int cells, double finalTime, double length = 12., double cfl = 0.25,
    std::ostream *history = nullptr, int interval = 0, double thetaDipole = 0,
    Symmetry symmetry = Symmetry::none);

} // namespace fo_ccz4::puncture

namespace problems {

struct Run;
void runSchwarzschildPuncture(Run const &run);

} // namespace problems
