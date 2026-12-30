#pragma once

#include <array>
#include <cstddef>
#include <memory>
#include <string>
#include <vector>

#include "gravity.hpp"

namespace scf {

class MesaProfile;
class Flow;

struct Star {
    double index = 1.5;           // Envelope or single polytropic index.
    double coreIndex = 0;         // Zero selects a simple polytrope.
    double interface = 0.5;       // Interface enthalpy / central enthalpy.
    double densityJump = 1;       // Core / envelope density at equal pressure.
    double fill = 0.95;           // Fraction of central potential depth to L1.
    std::string mesaProfile{};    // MESA profile.data or OctoTiger profile.
    double mesaCoreRadius = 0;    // Fraction of input radius replaced by n=3 gas.
    bool mesaParticle = false;    // Fit a spline-softened mass inside that gas.
    bool mesaRotation = false;    // Preserve the imported circulation distribution.
    double mesaMass = 0;          // Physical mass in solar units, zero reads it from the file.
};

struct Parameters {
    std::array<Star, 2> star{};
    double size = 0.32;      // Equatorial radius or initial separation in box lengths.
    double axisRatio = 1;    // Polar / equatorial radius for a single star.
    double massRatio = 1;    // Secondary / primary for a binary.
    double contact = 0;      // Zero uses independent fills, positive shares the envelope.
    double flowTolerance =
        .025;    // Resolved detached velocity/force residuals in dynamical units.
    double relaxation = 0.6;
    double tolerance = 1.e-5;    // Relative unrelaxed mass defect.
    int maxIterations = 400;
    bool binary = false;
    bool freeMassRatio = false;    // Contact only. massRatio sets the seed, not the final masses.

    void serialize(auto& ar, unsigned) {
        for (auto& s : star)
            ar & s.index & s.coreIndex & s.interface & s.densityJump & s.fill & s.mesaProfile &
                s.mesaCoreRadius & s.mesaParticle & s.mesaRotation & s.mesaMass;
        ar & size & axisRatio & massRatio & contact & flowTolerance & relaxation & tolerance &
            maxIterations & binary & freeMassRatio;
    }
};

// The enthalpy origin is the free surface, also on the core branch.
// In the envelope rho = A H^n and K = A^(-1/n)/(n+1).
struct Structure {
    double index = 0, coreIndex = 0, amplitude = 0;
    double interfaceH = 0, envelopeDensity = 0, coreDensity = 0, coreH = 0;

    // MESA amplitude is a density scale. The two factors convert the
    // unscaled profile's CGS density and enthalpy to this equilibrium.
    std::shared_ptr<MesaProfile const> mesa{};
    double mesaH = 0;
    double mesaDensityScale() const;
    double mesaEnthalpyScale() const;

    static Structure make(Star const& star, double centralH, double amplitude);
    double density(double h) const;
    double enthalpy(double rho) const;
    double pressure(double rho) const;
    bool core(double rho) const {
        return coreIndex > 0 && rho > envelopeDensity;
    }
};

struct Particle {
    double mass = 0, x = 0, softening = 0;    // On the x-axis, corotating with the gas.
    double acceleration = 0;                  // Residual x acceleration in the rotating frame.
    // Newtonian outside 2*softening. Radius is distance from the particle.
    double potential(double radius, double gravitationalConstant) const;
    double enclosedMass(double radius) const;
};

struct Component {
    Structure eos;
    std::shared_ptr<Flow const> flow;
    double referenceSpin = 0, spin = 0;    // Gas angular momentum about the local axis.
    double forceError = 0, fluxError = 0;
    double unresolvedSpin = 0;    // Intrinsic spin assigned to an excised mass.
    Particle particle;            // Included in both mass and coreMass, excluded from gas cells.
    double mass = 0, coreMass = 0, center = 0, constant = 0;
};

struct Saddle {
    double x = 0, potential = 0;
};

struct CellState {
    double enthalpy, pressure;
    bool core;
};

struct Model {
    // Cell centers are (i + 1/2 - width/2) * spacing on each axis.
    // Box order, k contiguous. No ghosts or atmospheric floor.
    int width = 0, iterations = 0;
    double spacing = 0, axis = 0, omega = 0;
    double virial = 0;    // Gravitational virial, distinct from binding for softened forces.
    double defect = 0, virialError = 0, kinetic = 0, binding = 0, pressureIntegral = 0;
    std::array<Component, 2> star{};
    Saddle l1, l2, l3;              // Between stars, right outer saddle, left outer saddle.
    std::vector<double> density;    // Gas alone.

    // Sparse entries for cells whose EOS was integrated over a linear
    // enthalpy profile. Only one y,z quadrant is needed by reflection.
    struct Average {
        std::size_t index;
        double enthalpy, pressure;
    };
    std::vector<Average> averages;
    bool reflectedX = false;

    // Signed center enthalpy and volume-averaged pressure for occupied cells.
    CellState state(int i, int j, int k) const;
    double primaryFraction(int i) const;

    // Center label for visualization only. Use primaryFraction for integrals.
    int component(int i) const {
        return star[1].mass > 0 && (i + 0.5 - width / 2) * spacing > l1.x;
    }
    // Inertial gas velocity. omega is the frame rate (zero for an isolated MESA rotator).
    std::array<double, 3> velocity(double x, double y, double z = 0) const;
    // B - |velocity in rotating frame|^2 / 2, for the gas at x,y,z.
    double level(double x, double y, double z) const;
};

// Uniform grid, isolated gravity. Synchronous rotation unless mesaRotation is enabled.
// Optional initial density for free-q contact on the same or a doubled grid.
// Throws on invalid data, unresolved geometry or failure to converge.
Model solve(int width, double length, double totalMass, Parameters const& parameters = {},
    gravity::Options gravity = {.order = 4}, Model const* initial = nullptr);

}    // namespace scf
