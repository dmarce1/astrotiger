// Gray photon moments in three spatial dimensions, in energy density units.
#pragma once

#include <algorithm>
#include <array>
#include <limits>

namespace radiation {

// (E, Fx/c, Fy/c, Fz/c, Pxx, Pxy, Pxz, Pyy, Pyz). Pzz = E - Pxx - Pyy.
using M2 = std::array<double, 9>;

struct ThirdMoment {
    // Symmetric components in lexicographic order xxx, xxy, ..., zzz.
    std::array<double, 10> q{};

    double operator()(int i, int j, int k) const {
        static constexpr int index[3][3][3] = {{{0, 1, 2}, {1, 3, 4}, {2, 4, 5}},
            {{1, 3, 4}, {3, 6, 7}, {4, 7, 8}}, {{2, 4, 5}, {4, 7, 8}, {5, 8, 9}}};
        return q[index[i][j][k]];
    }
};

// Normalizing stored moments and forming P/E - (H/E)^2 retain the
// input rounding error even when the inversion itself uses double.
template <typename Scalar>
inline constexpr double kMomentRoundoff = std::max<double>(
    64 * std::numeric_limits<double>::epsilon(), 4 * std::numeric_limits<Scalar>::epsilon());

// Gray maximum entropy on a fixed angular grid, plus exact vacuum and
// one- and two-beam limits. Throws std::domain_error for unresolved states.
ThirdMoment closeM2(M2 const& u, double roundoff = kMomentRoundoff<double>);

// Use x as the polar axis for slab transport. Axisymmetry reduces the
// entropy inversion to (E, Fx/c, Pxx). Transverse states use all nine moments.
ThirdMoment closeM2Slab(M2 const& u, double roundoff = kMomentRoundoff<double>);

// Independent powers of mu in a rotationally symmetric slab, starting at E.
using AxialM2 = std::array<double, 3>;
double closeAxialM2(AxialM2 const& u, double roundoff = kMomentRoundoff<double>);

// Outgoing hemisphere of the axisymmetric slab intensity, in +x coordinates.
// Input (E, Fx/c, Pxx), outward normal +/-1. Returns (Fx/c, Pxx, Qxxx).
std::array<double, 3> outgoingM2Slab(double energy, double flux, double pressure, int outward);

// Unit-speed physical flux. Reuse the same closure along all three axes.
M2 m2Flux(M2 const& u, ThirdMoment const& q, int dimension);
M2 m2Flux(M2 const& u, int dimension);

}    // namespace radiation
