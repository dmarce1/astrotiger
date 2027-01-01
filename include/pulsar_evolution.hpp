// Whole-step orchestration for the stationary-metric pulsar exterior.
// See docs/pulsar_evolution.md for signs, energy ownership and source versions.
#pragma once

#include <cmath>
#include <cstdint>
#include <optional>
#include <stdexcept>
#include <utility>

#include "ffe_gr.hpp"
#include "physical_constants.hpp"

namespace pulsar::v1 {

namespace gr = ffe::gr;

// One code length, time, triad field, Killing energy and charge, in Gaussian CGS.
struct Scale {
    double lengthCm, seconds, fieldGauss, erg, statC;

    static Scale solar() {
        using P = PhysicalConstants;
        constexpr auto l = P::solarGravitationalRadius();
        constexpr auto e = P::solarMass() * P::speedOfLightSquared();
        constexpr auto fourPi = 4 * P::pi();
        auto const b = std::sqrt(fourPi * e / (l * l * l));
        return {static_cast<double>(l), static_cast<double>(l / P::speedOfLight()),
            static_cast<double>(b), static_cast<double>(e), static_cast<double>(b * l * l / fourPi)};
    }
};

// Sequence numbers start at zero. The whole interval belongs to one accepted
// exterior step, regardless of the number of stages or kinetic subcycles.
struct Interval {
    std::uint64_t sequence;
    double start, dt;
    double end() const {
        return start + dt;
    }
};

// Each return is a TOTAL over the interval. Energies and charges are converted
// exactly once at the boundary. A patch's end charge is an inventory.
struct Patches {
    double storage{}, supply{}, returned{}, heat{}, escaped{}, incident{}, photons{}, pairs{};
    double exteriorWork{}, driver{}, fieldChange{};
    double chargeChange{}, chargeSupply{}, chargeReturned{}, chargeEscaped{};

    void add(Scale const &s, double chargeBefore, auto const &r) {
        storage += r.storage / s.erg;
        supply += r.supplied / s.erg;
        returned += r.returned / s.erg;
        heat += r.heat / s.erg;
        escaped += r.escaped / s.erg;
        incident += r.photonsIn / s.erg;
        photons += r.photonsOut / s.erg;
        pairs += r.pairs;
        exteriorWork += r.exteriorWork; // already in code units
        driver += r.driver / s.erg;
        fieldChange += r.fieldChange / s.erg;
        chargeChange += (r.charge - chargeBefore) / s.statC;
        chargeSupply += r.suppliedCharge / s.statC;
        chargeReturned += r.returnedCharge / s.statC;
        chargeEscaped += r.escapedCharge / s.statC;
    }

    double netCost() const {
        return storage + returned + escaped + incident + photons - supply;
    }

    // These two residuals distinguish a kinetic conservation error from
    // a mismatch between the tube driver and the actual Maxwell update.
    double kineticError() const {
        return netCost() + fieldChange - driver;
    }

    double couplingError() const {
        return driver - fieldChange - exteriorWork;
    }

    double chargeError() const {
        return chargeChange + chargeReturned + chargeEscaped - chargeSupply;
    }
};

// Positive stellar losses. No inferred change of the prescribed star.
struct SpinLoss {
    double energy, angularMomentum;
};

struct Step {
    Interval interval;
    gr::Budget fields;
    Patches patches{};
    std::optional<SpinLoss> spin{};
    double impulse{}; // integrated outward axial torque
};

struct Totals {
    std::uint64_t steps{};
    gr::Budget fields{};
    Patches patches{};
    std::optional<SpinLoss> spin{};
    double impulse{};

    void accept(Interval window, Step const &s, double advancedTo) {
        if (!(window.dt > 0 && window.end() > window.start) ||
            window.sequence != steps || s.interval.sequence != steps ||
            s.interval.start != window.start || s.interval.dt != window.dt ||
            advancedTo != window.end() || (steps && spin.has_value() != s.spin.has_value())) {
            throw std::logic_error("Unsynchronized pulsar step or changed stellar source");
        }
        ++steps;
        fields.injected += s.fields.injected;
        fields.escaped += s.fields.escaped;
        fields.killingLoss += s.fields.killingLoss;
        fields.local.parallel += s.fields.local.parallel;
        fields.local.dominance += s.fields.local.dominance;
        fields.local.nullField += s.fields.local.nullField;
        fields.local.caps += s.fields.local.caps;
        fields.local.nulls += s.fields.local.nulls;
        impulse += s.impulse;
        if (s.spin) {
            if (!spin) {
                spin.emplace();
            }
            spin->energy += s.spin->energy;
            spin->angularMomentum += s.spin->angularMomentum;
        }
        auto const &p = s.patches;
        patches.storage += p.storage;
        patches.supply += p.supply;
        patches.returned += p.returned;
        patches.heat += p.heat;
        patches.escaped += p.escaped;
        patches.incident += p.incident;
        patches.photons += p.photons;
        patches.pairs += p.pairs;
        patches.exteriorWork += p.exteriorWork;
        patches.driver += p.driver;
        patches.fieldChange += p.fieldChange;
        patches.chargeChange += p.chargeChange;
        patches.chargeSupply += p.chargeSupply;
        patches.chargeReturned += p.chargeReturned;
        patches.chargeEscaped += p.chargeEscaped;
    }

    double shellError(double change) const {
        return change + fields.escaped + fields.killingLoss - fields.injected + patches.exteriorWork;
    }

    double surfaceError() const {
        return spin ? fields.injected - spin->energy : 0.;
    }

    double angularMomentumError() const {
        return spin ? impulse - spin->angularMomentum : 0.;
    }

    // Computed independently of the internal interface work. The rotational
    // energy replaces the surface injection when a responding surface is used.
    double energyError(double change) const {
        double const input = spin ? spin->energy : fields.injected;
        return change + fields.escaped + fields.killingLoss - input + patches.netCost();
    }
};

struct Sample {
    gr::Diagnostics field;
    gr::Flux surface, outer;
    double enclosedCharge;
};

// The physical surface is tilted. density().x includes the coframe determinant,
// area and normal projection. This Gauss integral is independent of tube charge.
inline Sample sample(gr::Magnetosphere const &shell) {
    auto const &m = shell.mesh();
    auto const shape = m.grid();
    int const outer = shape.radial - 1;
    double q = 0;
    for (int j = 0; j < shape.polar; ++j) {
        auto const &a = m.point(0, j), &b = m.point(outer, j);
        for (int k = 0; k < shape.azimuth; ++k) {
            q += b.density(shell.fields(outer, j, k).e).x - a.density(shell.fields(0, j, k).e).x;
        }
    }
    return {shell.diagnostics(), shell.flux(0), shell.flux(outer), q * m.solidAngleStep()};
}

class Evolution {
    gr::Magnetosphere shell_;
    double omega_;
    Totals totals_{};
    bool ready_ = true;

public:
    Evolution(gr::Mesh mesh, double omega, auto field)
      : shell_(std::move(mesh), omega, field)
      , omega_(omega) {
    }

    gr::Magnetosphere const &shell() const {
        return shell_;
    }
    double omega() const {
        return omega_;
    }
    Totals const &totals() const {
        return totals_;
    }

    // No shadow copy of the grid for rollback. If an owner fails during a
    // coupled step discard the run or restore a complete synchronized state.
    void advance(double dt, auto &&advanceOwners) {
        Interval const window{totals_.steps, shell_.time(), dt};
        if (!ready_ || !(dt > 0 && dt <= shell_.mesh().maxStep() && window.end() > window.start)) {
            throw std::invalid_argument("Invalid pulsar interval or incomplete prior exchange");
        }
        ready_ = false;
        Step const update = advanceOwners(shell_, window);
        totals_.accept(window, update, shell_.time());
        ready_ = true;
    }

    // For a rigid spinning conductor, P = Omega T at every RK stage. At
    // zero spin only instantaneous torque is available from this API.
    void advance(double dt) {
        if (omega_ == 0) {
            throw std::invalid_argument("Prescribed spin-down requires nonzero spin");
        }
        advance(dt, [&](gr::Magnetosphere &s, Interval w) {
            auto const budget = s.step<true>(w.dt);
            return Step{w, budget, {}, {}, budget.injected / omega_};
        });
    }
};

}    // namespace pulsar::v1
