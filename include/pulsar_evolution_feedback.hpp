// Sparse kinetic feedback in a stationary metric. The exterior owns the RK
// stages. A receiving column sees a single integrated return per accepted dt.
#pragma once

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <stdexcept>
#include <utility>
#include <vector>

#include "gap_feedback_volume.hpp"
#include "pulsar_evolution.hpp"
#include "stellar_magnetosphere.hpp"

namespace pulsar::v1 {

struct Balance {
    Totals total;
    stellar::Diagnostics endpoint;
    double escapedAngular{}, removedAngular{}, surfaceWorkError{};
    // The conductor reaction is already in surface work and impulse.
    // Outgoing is an alternative characteristic flux at the same outer face.
    stellar::Exchange reaction{}, outgoing{};

    // Heat is already contained in the returning beam. If it is deposited,
    // replace this subset with the measured receiver gains, never both.
    double energyError(double initialEM, double gasGain, double radiationGain) const {
        double const delta = endpoint.exterior.energy - initialEM;
        return total.energyError(delta) + (gasGain + radiationGain - total.patches.heat);
    }

    double numericalEnergyError(double initialEM, double gasGain, double radiationGain) const {
        return energyError(initialEM, gasGain, radiationGain) + (outgoing.energy - total.fields.escaped);
    }

    // Includes any unresolved angular transfer to particles and photons.
    double angularRemainder(double initialJ) const {
        return endpoint.exterior.angular - initialJ + escapedAngular + removedAngular -
            (total.spin ? total.spin->angularMomentum : total.impulse);
    }

    double numericalAngularRemainder(double initialJ) const {
        return angularRemainder(initialJ) + (outgoing.angular - escapedAngular);
    }
};

template <class Backend = gr::gap::Tube>
class Coupled;

// No dense auxiliary fields. Store one additional charge inventory per
// occupied site, including its sign, from before the first supply.
template <class Backend = gr::gap::Tube>
class Volume {
    friend class Coupled<Backend>;

    Scale const scale_ = Scale::solar();
    gr::gap::Patches<Backend> sites_;
    std::vector<double> previous_;
    std::uint64_t next_{};

    Patches collect(Interval w, auto &&receive) {
        // Seal the site list before any receiver can run or throw.
        ++next_;
        Patches sum;
        for (std::size_t i = 0; i < sites_.size(); ++i) {
            auto const &p = sites_[i];
            if (p.drive.seconds != w.dt * p.site.units.seconds() ||
                p.drive.properSeconds != p.site.lapse * p.drive.seconds) {
                throw std::logic_error("Kinetic and exterior clocks differ");
            }
            sum.add(scale_, previous_[i], p.result);
            previous_[i] = p.result.charge;
            receive(i, w, p);
        }
        return sum;
    }

public:
    explicit Volume(gr::Magnetosphere const &shell)
      : sites_(shell) {
        if (shell.time() != 0) {
            throw std::invalid_argument("Attach kinetic volume before step zero");
        }
    }

    Volume(Volume const &) = delete;
    Volume &operator=(Volume const &) = delete;

    void add(gr::gap::Site const &site, Backend backend, double initialCharge) {
        if (next_ || site.units.lengthCm != scale_.lengthCm ||
            site.units.fieldGauss != scale_.fieldGauss || !std::isfinite(initialCharge)) {
            throw std::invalid_argument("Invalid pulsar units, attachment time or charge");
        }
        previous_.push_back(initialCharge);
        try {
            sites_.add(site, std::move(backend));
        } catch (...) {
            previous_.pop_back();
            throw;
        }
    }

    auto const &operator[](std::size_t i) const {
        return sites_[i];
    }
    std::size_t size() const {
        return sites_.size();
    }
    double maxStep() const {
        return sites_.maxStep();
    }

    // Rigid nonzero rotation only. The integrated traction on a responding
    // surface is supplied by stellar::System instead.
    void advance(Evolution &wind, double dt, auto &&receive) {
        if (wind.omega() == 0 || wind.totals().steps != next_ || !(dt <= maxStep())) {
            throw std::invalid_argument("Invalid prescribed kinetic step");
        }
        wind.advance(dt, [&](gr::Magnetosphere &shell, Interval w) {
            auto const em = shell.stepVolume<true>(w.dt, sites_);
            return Step{w, em, collect(w, receive), {}, em.injected / wind.omega()};
        });
    }
};

template <class Backend>
class Coupled {
    stellar::System star_;
    Volume<Backend> volume_;
    Totals totals_;
    double escapedAngular_{}, removedAngular_{}, surfaceWorkError_{};
    stellar::Exchange reaction_{}, outgoing_{};
    bool ready_ = true;

public:
    // Keep the system at its final address while sites point into it.
    explicit Coupled(stellar::System star)
      : star_(std::move(star))
      , volume_(star_.exterior()) {}

    stellar::System const &star() const {
        return star_;
    }
    Volume<Backend> const &volume() const {
        return volume_;
    }
    void add(gr::gap::Site const &site, Backend backend, double initialCharge) {
        if (!ready_) {
            throw std::logic_error("Cannot modify a stellar step in progress or failed");
        }
        volume_.add(site, std::move(backend), initialCharge);
    }

    double maxStep() const {
        return std::min(star_.maxStep(), volume_.maxStep());
    }

    void advance(double dt, auto &&receive) {
        auto const &shell = star_.exterior();
        Interval const w{totals_.steps, shell.time(), dt};
        if (!ready_ || !(dt > 0 && dt <= maxStep() && w.end() > w.start)) {
            throw std::invalid_argument("Invalid interval or prior incomplete stellar step");
        }
        ready_ = false;
        auto const b = star_.template step<true>(dt, volume_.sites_);
        gr::Budget const fields{b.surface.energy, b.escaped.energy, b.removed.energy, b.local};
        totals_.accept(w, {w, fields, volume_.collect(w, receive), {}, b.surface.angular}, shell.time());
        escapedAngular_ += b.escaped.angular;
        removedAngular_ += b.removed.angular;
        surfaceWorkError_ += b.workError;
        reaction_ += b.reaction;
        outgoing_ += b.outgoing;
        ready_ = true;
    }

    void advance(double dt) {
        advance(dt, [](std::size_t, Interval, auto const &) {});
    }

    // Only output points require a stellar and exterior volume reduction.
    Balance balance() const {
        if (!ready_) {
            throw std::logic_error("Cannot report an incomplete stellar step");
        }
        Balance b{totals_, star_.diagnostics(), escapedAngular_, removedAngular_, surfaceWorkError_,
            reaction_, outgoing_};
        if (star_.mode() == stellar::Mode::live) {
            auto const change = b.endpoint.change;
            b.total.spin = SpinLoss{-change.energy, -change.angular};
        }
        return b;
    }
};

}    // namespace pulsar::v1
