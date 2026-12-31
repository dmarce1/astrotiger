// Frozen local discharge, coupled once per full exterior step.
#pragma once

#include <cmath>
#include <cstddef>
#include <memory>
#include <stdexcept>
#include <utility>
#include <vector>

#include "gap_feedback_volume.hpp"
#include "polar_cap_cascade.hpp"

namespace ffe::gr::gap {

class Cascade {
    struct Totals {
        double supply{}, returned{}, escaped{}, heat{}, supplyQ{}, returnQ{}, escapeQ{};
        double incident{}, outgoing{}, pairs{}, driver{}, work{}, stored{}, moment{};
    };

    double dt_, proper_, alpha_, field_, driftLimit_, fieldTolerance_;
    unsigned substeps_;
    std::unique_ptr<radiation::cascade::Discharge> discharge_;
    Totals last_{};

    Totals totals(double length, double &charge) const {
        auto const &r = discharge_->record();
        auto const &tube = state();
        Totals x;
        x.supply = r.supply.energy;
        x.returned = r.returned.energy;
        x.escaped = r.escaped.energy;
        x.heat = x.returned - kinetic::rest * (r.returned.electrons + r.returned.positrons);
        x.supplyQ = r.supply.charge();
        x.returnQ = r.returned.charge();
        x.escapeQ = r.escaped.charge();
        for (auto const &bin : r.downward) {
            x.incident += bin.energy;
        }
        for (auto const &bin : r.upward) {
            x.outgoing += bin.energy;
        }
        x.pairs = r.absorbed.number;
        x.driver = r.driver;
        x.work = r.work;
        double count = 0, particles = 0;
        for (auto const &p : tube.particles()) {
            double const signedWeight = static_cast<int>(p.sign) * p.weight;
            count += signedWeight;
            x.moment += signedWeight * p.s;
            particles += p.weight * p.p.gamma();
        }
        x.moment *= kinetic::e / length;
        charge = kinetic::e * count;
        x.stored = tube.fieldEnergy() + particles * kinetic::rest + discharge_->inFlight().energy;
        return x;
    }

public:
    // dt is the fixed coordinate step in code units. The source ticks use
    // proper seconds. A nonzero drift tolerance explicitly opts into neglecting
    // the small transverse field in the local photon transport.
    Cascade(Site const &site, std::size_t links, double dt, unsigned substeps,
        radiation::cascade::Options options, std::vector<kinetic::Particle> initial = {},
        double driftLimit = 0, double fieldTolerance = 1.e-3)
      : dt_(dt)
      , proper_(site.lapse * (dt * site.units.seconds()))
      , alpha_(site.lapse)
      , field_(site.initial.magnetic / site.units.fieldGauss)
      , driftLimit_(driftLimit)
      , fieldTolerance_(fieldTolerance)
      , substeps_(substeps) {
        if (!(links && substeps && dt > 0 && std::isfinite(dt) && driftLimit >= 0 &&
                driftLimit < 1 && fieldTolerance >= 0 && fieldTolerance < 1)) {
            throw std::invalid_argument("Invalid cascade exchange parameters");
        }
        auto const &d = site.initial;
        double const ds = d.length / links;
        double const tick = proper_ / substeps;
        if (options.dt != 0 && options.dt != tick) {
            throw std::invalid_argument("Cascade cadence disagrees with proper time");
        }
        options.dt = tick;
        auto const [i, j, k] = site.cell;
        auto const f = site.owner->fields(i, j, k);
        checkFrame(f, Axis::from(site.owner->mesh().point(i, j), f.b));
        radiation::cascade::FieldLine line{kinetic::Geometry::uniform(links, ds, d.area, d.corotation),
            std::vector<double>(links, std::abs(d.magnetic)),
            std::vector<double>(links, ds / d.curvatureRadius), d.magnetic > 0};
        double const inner = surfaceField(d, initial);
        discharge_ = std::make_unique<radiation::cascade::Discharge>(
            std::move(line), inner, options, std::move(initial));
        double charge;
        last_ = totals(d.length, charge);
    }

    double maxStep(Site const &) const {
        return dt_;
    }

    void checkFrame(Fields f, Axis axis) const {
        auto const transverse = f.e - dot(f.e, axis.s) * axis.s;
        if (dot(transverse, transverse) > driftLimit_ * driftLimit_ * dot(f.b, f.b) ||
            std::abs(axis.signedField - field_) > fieldTolerance_ * std::abs(field_)) {
            throw std::domain_error("Exterior outside frozen cascade field model");
        }
    }

    kinetic::Tube const &state() const {
        return discharge_->tube();
    }
    radiation::cascade::Discharge const &discharge() const {
        return *discharge_;
    }

    void supply(kinetic::Sign sign, double weight, kinetic::Momentum p) {
        if (p.perpendicular != 0) {
            throw std::invalid_argument("Discharge supply requires parallel motion");
        }
        discharge_->supply(sign, weight, p.parallel);
    }

    Return advance(Drive const &d) {
        double const tick = alpha_ * d.seconds;
        if (d.properSeconds != proper_ || tick != proper_) {
            throw std::invalid_argument("Cascade cadence or lapse changed");
        }
        for (unsigned k = 0; k < substeps_; ++k) {
            discharge_->advance(d.requiredCurrent / alpha_);
        }
        Return out;
        auto const x = totals(d.length, out.charge);
        out.supplied = alpha_ * (x.supply - last_.supply);
        out.returned = alpha_ * (x.returned - last_.returned);
        out.escaped = alpha_ * (x.escaped - last_.escaped);
        out.heat = alpha_ * (x.heat - last_.heat);
        out.suppliedCharge = x.supplyQ - last_.supplyQ;
        out.returnedCharge = x.returnQ - last_.returnQ;
        out.escapedCharge = x.escapeQ - last_.escapeQ;
        out.photonsIn = alpha_ * (x.incident - last_.incident);
        out.photonsOut = alpha_ * (x.outgoing - last_.outgoing);
        out.pairs = x.pairs - last_.pairs;
        out.driver = alpha_ * (x.driver - last_.driver);
        out.work = alpha_ * (x.work - last_.work);
        out.storage = alpha_ * (x.stored - last_.stored);
        // Integrate the uniform link current over every source tick,
        // including any accepted bisections. Birth at one site cancels
        // between charges. Only exits at s=L carry unit endpoint weight.
        out.current = ((x.moment - last_.moment) + out.escapedCharge) / d.seconds;
        out.voltage = alpha_ * state().voltage();
        last_ = x;
        return out;
    }
};

}    // namespace ffe::gr::gap
