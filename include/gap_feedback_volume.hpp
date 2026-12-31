// Sparse volume policy. The exterior still owns both curls and the surface.
#pragma once

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <stdexcept>
#include <utility>
#include <vector>

#include "gap_feedback.hpp"

namespace ffe::gr::gap {

template <class Backend = Tube>
class Patches {
public:
    struct Patch {
        Site site;
        Backend backend;
        Drive drive{};
        Return result{};
        double endField{}, chargeMismatch{};
    };

private:
    Magnetosphere const *owner_;
    std::vector<Patch> patches_;
    std::size_t cursor_{};

public:
    explicit Patches(Magnetosphere const &owner)
      : owner_(&owner) {}

    void add(Site site, Backend backend) {
        if (site.owner != owner_) {
            throw std::invalid_argument("Site belongs to another exterior");
        }
        if (!patches_.empty() && site.index <= patches_.back().site.index) {
            throw std::invalid_argument("Supply unique active sites in increasing i,j,k order");
        }
        patches_.push_back({site, std::move(backend)});
    }

    Patch &operator[](std::size_t n) {
        return patches_.at(n);
    }
    Patch const &operator[](std::size_t n) const {
        return patches_.at(n);
    }
    std::size_t size() const {
        return patches_.size();
    }

    double maxStep() const {
        double dt = owner_->mesh().maxStep();
        for (auto const &p : patches_) {
            dt = std::min(dt, p.backend.maxStep(p.site));
        }
        return dt;
    }

    void beginStage(Magnetosphere const &m) {
        if (&m != owner_) {
            throw std::invalid_argument("Patches attached to another magnetosphere");
        }
        cursor_ = 0;
    }

    bool active(std::size_t id) const {
        return cursor_ < patches_.size() && patches_[cursor_].site.index == id;
    }

    // Called instead of both the ideal current and its stage projection.
    // SSPRK abscissae at the outputs are 1, 1/2 and 1. Only stage 1
    // advances physical particle and photon time, even for subcycled tubes.
    template <int Stage, bool Track>
    Fields update(Point const &g, Fields old, Fields f, Vector ce, Vector ch, double rho, double dt) {
        static_assert(Stage >= 1 && Stage <= 3);
        auto &p = patches_[cursor_++];
        auto const &site = p.site;
        auto const &scale = site.units;
        auto const axis = Axis::from(g, f.b);
        auto const &d = p.drive;
        auto &r = p.result;
        if constexpr (Stage == 1) {
            p.drive = site.sample(dt, f, axis, ce, ch);
            if (std::signbit(d.magnetic) != std::signbit(site.initial.magnetic)) {
                throw std::domain_error("Gap magnetic polarity changed");
            }
            if constexpr (requires { p.backend.checkFrame(f, axis); }) {
                p.backend.checkFrame(f, axis);
            }
            r = p.backend.advance(d);
            // Constant area, uniform lapse. The kinetic solution owns
            // the mean parallel field. Its fluctuations remain subgrid.
            p.endField = r.voltage / (site.lapse * d.length);
            r.fieldChange = site.resolved(p.endField) - site.resolved(d.parallel);
            r.storage -= r.fieldChange;
        }

        double const current = r.current / scale.current(d.area);
        double const q = r.charge / (scale.density() * d.area * d.length);
        Vector const drift = (q / dot(f.b, f.b)) * cross(g.electric(f), f.b);
        Vector const de = ch - drift - current * axis.s;
        Fields out = detail::advance<Stage>(old, f, de, -1 * ce, dt);

        auto const next = Axis::from(g, out.b);
        if (std::signbit(next.signedField) != std::signbit(d.magnetic)) {
            throw std::domain_error("Field reversal inside active gap");
        }
        double const target = (Stage == 2 ? .5 * (d.parallel + p.endField) : p.endField) /
            scale.fieldGauss;
        double const before = dot(out.e, next.s);
        out.e = out.e + (target - before) * next.s;
        if (!(dot(out.e, out.e) < dot(out.b, out.b))) {
            throw std::domain_error("Magnetic dominance lost in active gap");
        }
        if constexpr (requires { p.backend.checkFrame(out, next); }) {
            p.backend.checkFrame(out, next);
        }
        if constexpr (Track) {
            // SSPRK quadrature for E.J and the exact Killing energy of
            // the parallel synchronization. Both are signed. The latter
            // measures the field splitting error, separate from FFE repair.
            constexpr double w = Stage == 3 ? 2. / 3 : 1. / 6;
            double const volume = g.volume() * owner_->mesh().solidAngleStep();
            double const sync = .5 * detail::lossWeight<Stage> * (before - target) * (before + target);
            r.exteriorWork += g.alpha * volume * (dt * w * dot(f.e, axis.s) * current + sync);
            if constexpr (Stage == 1) {
                double const start = r.charge + r.returnedCharge + r.escapedCharge - r.suppliedCharge;
                p.chargeMismatch = start / (d.area * d.length) - rho * scale.density();
            }
        }
        return out;
    }
};

}    // namespace ffe::gr::gap
