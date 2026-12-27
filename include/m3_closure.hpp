// Three-dimensional gray radiation moments through cubic order.
#pragma once

#include <algorithm>
#include <array>
#include <cmath>

#include "m2_closure.hpp"

namespace radiation {

// M2 followed by Qxxx,Qxxy,Qxxz,Qxyy,Qxyz,Qyyy,Qyyz. Repeated traces
// satisfy Pii = E and Qijj = Fi/c.
using M3 = std::array<double, 16>;

namespace detail {

    // Sufficient certificate near isotropy. Bound each nonconstant
    // spherical harmonic block of the P3 reconstruction by Cauchy-Schwarz.
    // Use normalized moments here so all the squared terms stay in range.
    template <typename T>
    inline auto positiveP3(std::array<T, 16> const& u) {
        using std::max;
        using std::sqrt;
        auto const square = [](T x) { return x * x; };
        T const e = u[0];
        T const h2 = square(u[1]) + square(u[2]) + square(u[3]);
        T const p2 = square(u[4]) + square(u[7]) + square(e - u[4] - u[7]) +
            2 * (square(u[5]) + square(u[6]) + square(u[8]));
        T const q2 = square(u[9]) + square(u[14]) + square(u[3] - u[11] - u[15]) +
            6 * square(u[13]) + 3 * (square(u[10]) + square(u[11]) + square(u[12]) +
                square(u[1] - u[9] - u[12]) + square(u[15]) + square(u[2] - u[10] - u[14]));
        return 3 * sqrt(h2) + 7.5 * sqrt(max(T(0), p2 - e * e / 3)) +
            17.5 * sqrt(max(T(0), q2 - 0.6 * h2)) < 0.99 * e;
    }

}    // namespace detail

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
// Retry a failed full 3D cell mean without moving its moments or angular nodes.
FourthMoment closeM3MeanExtended(M3 const& u);
FourthMoment closeM3Slab(M3 const& u, double roundoff = kMomentRoundoff<double>);

// Independent powers of mu in a rotationally symmetric slab, starting at E.
using AxialM3 = std::array<double, 4>;
bool axialM3Realizable(AxialM3 const& u, M3Check check = M3Check::admissible,
    double roundoff = kMomentRoundoff<double>);
double closeAxialM3(AxialM3 const& u, double roundoff = kMomentRoundoff<double>);

// Outgoing hemisphere of the axisymmetric slab intensity, in +x coordinates.
// Input (E, Fx/c, Pxx, Qxxx), outward normal +/-1. Returns (Fx/c, Pxx, Qxxx, Rxxxx).
std::array<double, 4> outgoingM3Slab(
    double energy, double flux, double pressure, double third, int outward);

// Unit-speed flux, optionally reusing a closure across coordinate directions.
M3 m3Flux(M3 const& u, FourthMoment const& r, int dimension);
M3 m3Flux(M3 const& u, int dimension);

}    // namespace radiation
