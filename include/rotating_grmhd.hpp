// Stationary, aligned poloidal field. G = c = M_sun = mu_0 = 1.
#pragma once

#include <array>
#include <memory>

#include "rotating_star.hpp"

namespace tov {

struct MagneticSample : RotatingSample {
    // Contravariant Eulerian fields. A_i = potential * (-y, x, 0).
    // Electric data in the electrovac exterior are independent of the fluid.
    std::array<double, 3> magnetic{}, electric{};
    double potential{}, at{};
};

struct MagneticEquilibrium : Equilibrium {
    double baryonMass{}, moment{}, centralField{}, polarField{};
};

// j^phi - omega_star j^t = (energy + pressure) * current in the star.
// Conductor inside, neutral electrovac outside, no imposed surface current.
class MagneticStar {
public:
    MagneticStar(double spin, double current, valencia::Eos eos = gamma,
        int radial = 384, int modes = 10);
    MagneticStar(double spin, double current, valencia::Eos eos, double rhoC,
        int radial, int modes);

    MagneticEquilibrium const &equilibrium() const;
    MagneticSample sample(std::array<double, 3> const &x) const;
    valencia::Eos eos() const;

private:
    struct Table;
    std::shared_ptr<Table const> table_;
};

// Perturbation only. The unmagnetized star and metric are left unchanged.
// Match a regular interior to the flat dipole potential at the polar radius.
class DipoleSeed {
public:
    DipoleSeed(RotatingStar const &star, double moment);
    MagneticSample sample(std::array<double, 3> const &x) const;
private:
    RotatingStar star_;
    double moment_;
};

} // namespace tov
