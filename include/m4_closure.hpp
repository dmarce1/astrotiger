// Independent Cartesian moments through degree four on the unit sphere.
#pragma once

#include <array>

#include "m3_closure.hpp"

namespace radiation {

// M3 followed by Rxxxx, Rxxxy, Rxxxz, Rxxyy, Rxxyz, Rxyyy, Rxyyz, Ryyyy, Ryyyz.
// The six omitted components follow from Rijkk = Pij.
using M4 = std::array<double, 25>;

// Isotropic source contributions during scattering or emission.
inline void addIsotropicFourth(M4& u, double energy) {
    double const pure = energy / 5;
    u[16] += pure;
    u[19] += energy / 15;
    u[23] += pure;
}

inline void setIsotropicFourth(auto& u) {
    u[16] = u[23] = u[0] / 5;
    u[19] = u[0] / 15;
    u[17] = u[18] = u[20] = u[21] = u[22] = u[24] = 0;
}

struct FifthMoment {
    // Symmetric components in lexicographic order xxxxx, xxxxy, ..., zzzzz.
    std::array<double, 21> s{};

    double operator()(int i, int j, int k, int l, int m) const {
        int const nonX = (i != 0) + (j != 0) + (k != 0) + (l != 0) + (m != 0);
        int const z = (i == 2) + (j == 2) + (k == 2) + (l == 2) + (m == 2);
        return s[nonX * (nonX + 1) / 2 + z];
    }
};

ThirdMoment thirdMoment(M4 const& u);
FourthMoment fourthMoment(M4 const& u);
namespace detail {
    bool positiveP4(M4 const& normalized);
}

bool m4Realizable(M4 const& u, bool slab = false, M3Check check = M3Check::admissible,
    double roundoff = kMomentRoundoff<double>);
FifthMoment closeM4(M4 const& u, double roundoff = kMomentRoundoff<double>);
FifthMoment closeM4Slab(M4 const& u, double roundoff = kMomentRoundoff<double>);

// Axisymmetric angular data only, ordered E, Hx, Pxx, Qxxx, Rxxxx.
using AxialM4 = std::array<double, 5>;
bool axialM4Realizable(AxialM4 const& u, M3Check check = M3Check::admissible,
    double roundoff = kMomentRoundoff<double>);
double closeAxialM4(AxialM4 const& u, double roundoff = kMomentRoundoff<double>);

// Outgoing hemisphere flux in +x coordinates for axial (E, Hx, Pxx, Qxxx, Rxxxx).
std::array<double, 5> outgoingM4Slab(
    double energy, double flux, double pressure, double third, double fourth, int outward);

M4 m4Flux(M4 const& u, FifthMoment const& s, int dimension);
M4 m4Flux(M4 const& u, int dimension);

}    // namespace radiation
