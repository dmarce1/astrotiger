#pragma once

#include <array>
#include <iosfwd>
#include <span>

#include "fo_ccz4.hpp"

namespace fo_ccz4::inspiral {

// QC-0 in code units. Punctures at (+/-halfSeparation,0,0) with
// P_y = +/-momentum. Neither the masses nor time are rescaled after solving.
struct Diagnostics {
    int step{}, sweeps{};
    double t{}, adm{}, residual{}, x{}, y{}, turns{}, minLapse{}, minPhi{}, maxTheta{};
    double hamiltonian{}, momentum{}, reduction{};
};

// The rotated half-plane symmetry identifies (-x,-y,z) with (x,y,z).
// Grid order is [z][y][x], -n <= i < n, 0 <= j,k < n, without halos.
// Entries are in the library's logarithmic representation. Valid during observe only.
struct Frame {
    Diagnostics diagnostics;
    int n;
    double h, edge;
    std::span<State const> fields;
};

struct Run {
    int n = 64;    // half the full cell count per axis
    double halfSeparation = 1.17, mass = .453, momentum = .333;
    double centralSpan = 2.8, edge = 38;
    double endTime = 23.52, cfl = .35;
    int interval = 32;    // always record the initial and final state
    std::ostream* history = nullptr;
    void (*observe)(Frame const&, void*) = nullptr;
    void* context = nullptr;
};

Diagnostics evolve(Run const& run);
void writeSnapshot(std::ostream& out, Frame const& frame);

}    // namespace fo_ccz4::inspiral
