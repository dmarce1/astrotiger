// Three-dimensional gray radiation moments through cubic order.
#pragma once

#include <array>

#include "m2_closure.hpp"

namespace radiation {

// M2 followed by Qxxx,Qxxy,Qxxz,Qxyy,Qxyz,Qyyy,Qyyz. Repeated traces
// satisfy Pii = E and Qijj = Fi/c.
using M3 = std::array<double, 16>;

struct FourthMoment {
    // Symmetric components in lexicographic order xxxx, xxxy, ..., zzzz.
    std::array<double, 15> r{};

    double operator()(int i, int j, int k, int l) const {
        // Each group with a fixed number of x indices is ordered by z count.
        int const nonX = (i != 0) + (j != 0) + (k != 0) + (l != 0);
        int const z = (i == 2) + (j == 2) + (k == 2) + (l == 2);
        return r[nonX * (nonX + 1) / 2 + z];
    }
};

ThirdMoment thirdMoment(M3 const& u);
// Analytic boundary states can lie outside the discrete cone. Exclude
// them when bisecting toward the grid interior during modal limiting.
// The mean check reports underresolved axial data separately so an
// angular resolution failure cannot trigger indefinite timestep retries.
enum class M3Check { admissible, interior, mean };
bool m3Realizable(M3 const& u, bool slab = false, M3Check check = M3Check::admissible,
    double roundoff = kMomentRoundoff<double>);

// Gray entropy inversion on a fixed angular grid. Unresolved states throw
// std::domain_error. The slab uses x as its polar axis.
FourthMoment closeM3(M3 const& u, double roundoff = kMomentRoundoff<double>);
FourthMoment closeM3Slab(M3 const& u, double roundoff = kMomentRoundoff<double>);

// Outgoing hemisphere of the axisymmetric slab intensity, in +x coordinates.
// Input (E, Fx/c, Pxx, Qxxx), outward normal +/-1. Returns (Fx/c, Pxx, Qxxx, Rxxxx).
std::array<double, 4> outgoingM3Slab(
    double energy, double flux, double pressure, double third, int outward);

// Unit-speed flux, optionally reusing a closure across coordinate directions.
M3 m3Flux(M3 const& u, FourthMoment const& r, int dimension);
M3 m3Flux(M3 const& u, int dimension);

}    // namespace radiation
