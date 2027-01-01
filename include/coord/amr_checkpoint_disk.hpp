// The synchronized disk reference. A generation is complete only after any
// refinement scheduled at the accepted step time has been applied.
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <limits>
#include <stdexcept>
#include <utility>
#include <vector>

#include "coord/amr_modal.hpp"
#include "options.hpp"

namespace coord::adaptivity {

class DiskCheckpoint;

class DiskEuler {
public:
    using Op = modal::Operator<2, 2>;
    using State = Op::State;
    using Amount = std::array<long double, Op::fields>;
    using Count = std::uint64_t;

    struct Parameters {
        int level = 2;
        double core = 0.5, radius = 2.;
        double cfl = 0.62, finish = 0.25;
        double refineRadius = 0.36, wedgeRadius = 0.24;
        Point<2> center{-0.14, 0.38}, velocity{0.54, 1.};
        double pressure = 0.3, amplitude = 0.2, decay = 32.;
        static constexpr Count events = 8;
        bool operator==(Parameters const &) const = default;

        double eventTime(Count event) const { return finish * (double(event) / events); }

        double distance2(Point<2> const &x, double t) const {
            double const dx = x[0] - center[0] - velocity[0] * t;
            double const dy = x[1] - center[1] - velocity[1] * t;
            return dx * dx + dy * dy;
        }

        State exact(Point<2> const &x, double t) const {
            double const rho = 1. + amplitude * std::exp(-decay * distance2(x, t));
            double const heat = pressure * State::kInverseGammaMinusOne;
            State u;
            double energy = heat;
            for (int d = 0; d < 2; ++d) {
                u[d] = rho * velocity[d];
                energy += 0.5 * velocity[d] * u[d];
            }
            u.setDensity(rho);
            u.setTau(State::entropyTracer(heat));
            u.setEnergy(energy);
            return u;
        }
    };

    struct Ledger {
        Count steps = 0, event = 0, splits = 0, merges = 0, limited = 0, retries = 0;
        double time = 0, lastDt = 0, minTheta = 1;
        Amount initial{}, boundary{}, source{}, remap{}, limiter{};
        bool operator==(Ledger const &) const = default;
    };

    explicit DiskEuler(Parameters const &p)
      : DiskEuler(p, [](Op const &) {}) {}

    DiskEuler(Parameters const &p, auto const &inspectInitialGrid)
      : params_(checked(p))
      , op_(build(p, forest::uniform<2>(std::array{p.level, p.level, p.level, p.level, p.level})))
      , field_(op_.project([&](auto const &x) { return p.exact(x, 0.); })) {
        for (Index i = 0; i < op_.size(); ++i) {
            auto const q = op_.cell(i).integral(field_[i]);
            for (int f = 0; f < Op::fields; ++f) ledger_.initial[f] += q[f];
        }
        refine(0.);
        inspectInitialGrid(std::as_const(op_));
        refine(0.);
        inspectInitialGrid(std::as_const(op_));
    }

    Parameters const &parameters() const { return params_; }
    Op const &op() const { return op_; }
    Op::Field const &field() const { return field_; }
    Ledger const &ledger() const { return ledger_; }
    bool finished() const { return ledger_.event == Parameters::events; }

    // Scratch belongs to the caller. It is disposable at every step boundary.
    void advance(Op::Scratch &work) { advance(work, modal::NoAudit{}); }

    // An inspector may reject a rebuilt grid before it replaces the old one.
    void advance(Op::Scratch &work, auto const &inspectNextGrid) {
        auto &h = ledger_;
        if (finished() || h.steps == std::numeric_limits<std::uint32_t>::max())
            throw std::logic_error("No further synchronized disk step");
        if (pressureSwitch_ != getOptions().hydro.dualEnergy.pressureSwitch)
            throw std::logic_error("Changed disk dual energy setting");
        double const stop = params_.eventTime(h.event + 1);
        double const remaining = stop - h.time;
        auto const step = op_.advance(field_, work, h.time, remaining, params_.cfl,
            [&](auto, auto const &face, double t, auto const &) { return params_.exact(face.x, t); });
        double const next = step.dt == remaining ? stop : h.time + step.dt;
        if (next == stop) {
            try {
                refine(next, inspectNextGrid);
            } catch (...) {
                // Successful RK swapped the original field into stage.
                // Regrid publishes only on success and the clock is still old.
                field_.swap(work.stage);
                throw;
            }
            ++h.event;
        }
        ++h.steps;
        h.time = next;
        h.lastDt = step.dt;
        h.retries += step.retries;
        h.minTheta = std::min(h.minTheta, step.minTheta);
        for (int f = 0; f < Op::fields; ++f) {
            h.boundary[f] += step.boundary[f];
            h.source[f] += step.source[f];
        }
    }

private:
    friend class DiskCheckpoint;
    Parameters params_;
    double pressureSwitch_ = getOptions().hydro.dualEnergy.pressureSwitch;
    Op op_;
    Op::Field field_;
    Ledger ledger_;

    static Parameters checked(Parameters const &p) {
        for (double v : {p.core, p.radius, p.cfl, p.finish, p.refineRadius, p.wedgeRadius,
                 p.pressure, p.decay})
            if (!(std::isfinite(v) && v > 0)) throw std::invalid_argument("Invalid disk control");
        for (double v : {p.amplitude, p.center[0], p.center[1], p.velocity[0], p.velocity[1]})
            if (!std::isfinite(v)) throw std::invalid_argument("Invalid contact");
        if (p.level < 0 || p.level > forest::maxLevel - 2 || p.cfl > 1 || p.amplitude <= -1 ||
            p.wedgeRadius > p.refineRadius ||
            !std::isfinite(getOptions().hydro.dualEnergy.pressureSwitch))
            throw std::invalid_argument("Invalid disk schedule");
        for (Count i = 1; i <= Parameters::events; ++i)
            if (!(p.eventTime(i) > p.eventTime(i - 1)))
                throw std::invalid_argument("Indistinguishable disk event times");
        // Validate the wedge parameters before any layout allocation.
        Root<2>::disk(1, p.core, p.radius);
        return p;
    }

    static Op build(Parameters const &p, std::vector<Leaf<2>> leaves) {
        std::vector<Root<2>> roots;
        roots.reserve(5);
        for (Index r = 0; r < 5; ++r) roots.push_back(Root<2>::disk(r, p.core, p.radius));
        return Op(forest::coreWedges<2>(), std::move(roots), std::move(leaves));
    }

    DiskEuler(Parameters const &p, Ledger const &h, std::vector<Leaf<2>> leaves)
      : params_(p)
      , op_(build(p, std::move(leaves)))
      , field_(op_.size())
      , ledger_(h) {}

    template <class Inspect = modal::NoAudit>
    void refine(double time, Inspect const &inspectNextGrid = {}) {
        std::vector<Tag> tags(op_.size());
        for (Index i = 0; i < op_.size(); ++i) {
            auto const &leaf = op_.leaf(i);
            auto const x = evaluate(op_.root(i), forest::bounds(leaf), {}).x;
            double const r2 = params_.distance2(x, time);
            int const goal = params_.level + int(r2 < params_.refineRadius * params_.refineRadius) +
                int(leaf.root == 3 && r2 < params_.wedgeRadius * params_.wedgeRadius);
            tags[i] = goal > leaf.level ? Tag::refine :
                goal < leaf.level ? Tag::coarsen : Tag::keep;
        }
        auto const b = regrid<2>(op_, field_, tags, [&](auto leaves) {
            auto next = build(params_, std::move(leaves));
            inspectNextGrid(std::as_const(next));
            return next;
        }, ModalTransfer<2, 2>{});
        ledger_.splits += b.splits;
        ledger_.merges += b.merges;
        ledger_.limited += b.limited;
        ledger_.minTheta = std::min(ledger_.minTheta, b.minTheta);
        for (int f = 0; f < Op::fields; ++f) {
            ledger_.remap[f] += b.delta[f];
            ledger_.limiter[f] += b.limiterDelta[f];
        }
    }
};

}    // namespace coord::adaptivity
