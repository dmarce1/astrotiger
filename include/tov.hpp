// Cold, nonrotating stars in G=c=M_sun=1 units.
#pragma once

#include <array>
#include <memory>

#include "bsk24.hpp"
#include "fo_ccz4.hpp"

namespace tov {

inline constexpr double gamma = 2, kappa = 100, centralDensity = 1.28e-3;

struct Sample {
    fo_ccz4::State geometry;
    double rho, pressure; // rest-mass density and gas pressure, zero in vacuum
};

// The two reference models cache immutable radial tables. Coordinates are
// isotropic, relative to the stellar center, with no numerical atmosphere.
class Profile {
public:
    Profile(valencia::Eos eos = gamma);
    Profile(valencia::Eos eos, double rhoC);
    valencia::Eos eos() const {
        return eos_;
    }
    Sample sample(std::array<double, 3> const &x) const;
    double mass() const;
    double arealRadius() const;
    double radius() const; // isotropic surface radius

private:
    struct Table;
    valencia::Eos eos_;
    std::shared_ptr<Table const> table_;
};

} // namespace tov
