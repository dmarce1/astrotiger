// Uniform rotation about z, G = c = M_sun = 1. Coordinates are quasi-isotropic.
#pragma once

#include <array>
#include <memory>

#include "tov.hpp"

namespace tov {

struct RotatingSample : Sample {
    std::array<double, 3> velocity; // Eulerian contravariant three-velocity
};

struct Equilibrium {
    double mass, angularMomentum; // Komar integrals
    double equator, pole, circumferentialRadius;
    double residual; // maximum unmixed field update, omega scaled by the TOV radius
    int iterations;
};

class RotatingStar {
public:
    // omega is d(phi)/dt at infinity. radial is the number of compactified
    // intervals, modes counts even angular harmonics, including the monopole.
    explicit RotatingStar(double omega, valencia::Eos eos = gamma, int radial = 384,
        int modes = 10);
    RotatingStar(double omega, valencia::Eos eos, double rhoC, int radial, int modes);

    Equilibrium const &equilibrium() const;
    RotatingSample sample(std::array<double, 3> const &x) const;

private:
    struct Table;
    std::shared_ptr<Table const> table_;
};

} // namespace tov
