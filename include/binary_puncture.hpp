// Equal-mass, time-symmetric Brill–Lindquist data. G = c = M_ADM = 1.
#pragma once

#include <array>
#include <cstddef>
#include <iosfwd>
#include <span>

#include "fo_ccz4.hpp"

namespace fo_ccz4::binary {

State initial(std::array<double, 3> const &x);
Parameters gauge();

struct Diagnostics {
    double time{}, separation{}, minLapse{}, minPhi{}, maxK{}, maxTheta{};
    double hamiltonian{}, momentum{}, reduction{};
    std::size_t steps{};
};

// The observer receives the evolved half-plane at t=0, output steps and
// final time. Samples are in standard FO-CCZ4 variables, with x fastest.
// The view expires on return. Both positive axes have the same map.
struct Frame {
    Diagnostics diagnostics;
    std::span<double const> axis;
    std::span<State const> values;
    double centralSpacing, edge;
};

struct Run {
    int width = 48;    // cells per positive axis, x and cylindrical radius
    double endTime = 8.4;
    double edge = 16;
    double cfl = 0.32;
    int interval = 0;
    std::ostream *history = nullptr;
    void (*observe)(Frame const &, void *) = nullptr;
    void *context = nullptr;
};

Diagnostics evolve(Run const &run);

}    // namespace fo_ccz4::binary
