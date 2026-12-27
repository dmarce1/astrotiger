// Canonical cold, nonrotating Gamma=2 star in G=c=M_sun=1 units.
#pragma once

#include <array>

#include "fo_ccz4.hpp"

namespace tov {

inline constexpr double gamma = 2, kappa = 100, centralDensity = 1.28e-3;

struct Sample {
    fo_ccz4::State geometry;
    double rho, pressure; // rest-mass density and gas pressure, zero in vacuum
};

// All instances share one immutable radial table. Input coordinates are
// isotropic, relative to the stellar center, with no numerical atmosphere.
class Profile {
public:
    Profile();
    Sample sample(std::array<double, 3> const &x) const;
    double pressureAt(double isotropicRadius) const;
    double mass() const;
    double arealRadius() const;
    double radius() const; // isotropic surface radius

private:
    struct Table;
    Table const *table_;
};

} // namespace tov
