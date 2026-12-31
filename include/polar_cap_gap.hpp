// Open, one-dimensional kinetic accelerator. See docs/polar_cap_gap.md.
#pragma once

#include <array>
#include <cstddef>
#include <span>
#include <vector>

#include "physical_constants.hpp"

namespace radiation::gap {

// Physical Gaussian units throughout. Momenta are in m_e c.
inline constexpr double c = PhysicalConstants::speedOfLight<double>();
inline constexpr double e = PhysicalConstants::elementaryCharge<double>();
inline constexpr double rest = PhysicalConstants::electronRestEnergy<double>();

enum class Sign : int { electron = -1, positron = 1 };

struct Momentum {
    double parallel, perpendicular = 0;
    double gamma() const;
};

struct Particle {
    double s;    // Proper distance in cm, positive away from the star
    Momentum p;
    double weight;    // Number of physical leptons
    Sign sign;
};

// n links of proper length ds. Areas at link centers, static lapse and
// corotation charge density at n+1 nodes. Zero shift along the tube.
struct Geometry {
    double ds;
    std::vector<double> area, lapse, corotation;

    static Geometry uniform(std::size_t n, double ds, double area, double rho);
};

struct Flow {
    double electrons = 0, positrons = 0, energy = 0;
    double charge() const {
        return e * (positrons - electrons);
    }
};

struct Exchange {
    Flow returned, escaped;
    double driver = 0, work = 0;    // Redshifted erg, positive into field and particles
};

class Tube {
public:
    // Initialize Gauss from the surface E (statV/cm) and optional interior particles.
    Tube(Geometry geometry, double surfaceE, std::vector<Particle> initial = {});

    // Sources return their energy change at infinity, including rest mass.
    // Supply crosses the stellar surface into the tube along +s.
    double supply(Sign sign, double weight, Momentum p);
    double inject(double s, double weight, Momentum electron, Momentum positron);
    template <class Pair>
    double inject(double s, Pair const &pair, bool outwardB) {
        double const direction = outwardB ? 1 : -1;
        return inject(s, pair.weight, {direction * pair.electron.parallel, pair.electron.perpendicular},
            {direction * pair.positron.parallel, pair.positron.perpendicular});
    }

    // Apply a prescribed local energy loss in m_e c^2 per particle along
    // its current direction. Returns positive emitted energy at infinity.
    double cool(std::size_t particle, double deltaGamma);

    // Coordinate seconds and signed total current (statC/s). A failed
    // nonlinear solve leaves sources and physical state intact for retry.
    [[nodiscard]] Exchange advance(double dt, double current);

    std::span<Particle const> particles() const {
        return particles_;
    }
    // Index 0 is the surface, 1..n are link centers, n+1 is the open end.
    std::span<double const> electricFlux() const {
        return flux_;    // AE/(4 pi), statC
    }
    std::span<double const> transported() const {
        return charge_;    // Signed statC along +s, invalidated on next attempt
    }
    double electric(std::size_t face) const;
    double voltage() const;
    double fieldEnergy() const;
    Flow inventory() const;
    // Independent CIC deposition on demand, including both boundary half cells.
    std::vector<double> nodalCharge() const;

private:
    Geometry mesh_;
    std::vector<Particle> particles_;
    std::vector<double> flux_, charge_, mid_;
    double maxStep_, supplied_ = 0;
    bool tapered_;

    std::size_t link(double s) const;
    double lapse(double s) const;
    void depositNodes(std::span<double> result) const;
    void validate(Particle const &particle, bool surface = false) const;
    template <bool deposit>
    int move(Particle &particle, double dt);
};

// Separate local, prescribed-field orbit. No transverse current closure in Tube.
using Vector = std::array<double, 3>;
struct Orbit {
    Vector position, momentum;
    void advance(Sign sign, Vector const &electric, Vector const &magnetic, double dt);
};

}    // namespace radiation::gap
