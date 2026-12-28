// One accepted interval on a fixed pair of periodic resident meshes.
// Same split as dust::Hydro::advanceWith: gas, pressureless FV, then drag.
#pragma once

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <exception>
#include <limits>
#include <stdexcept>

#include "amr_dust_drag.hpp"
#include "amr_dust_transport.hpp"

namespace dust {

struct StepReport {
    double dt = 0;
    std::size_t gasUpdates = 0;
    Traffic gas;
    TransportTraffic dust;
    DragTraffic drag;
};

class CoupledStep {
    using Gas = amr::Hydro3D;
    using Stamp = amr::distributed::MeshStamp;

    Gas &gas_;
    LeafTransport transport_;
    OwnerDrag<Gas> source_;
    amr::distributed::CouplingPlan plan_;
    double time_;
    std::size_t steps_ = 0;

    double endpoint(Stamp gas, Stamp dust, double finalTime) const {
        // Share the dust CFL reduction with clock agreement. Retain a
        // donor error until all peers have reached the same vote.
        double limit = 0;
        std::exception_ptr error;
        try {
            limit = transport_.localLimit();
        } catch (...) {
            error = std::current_exception();
        }
        auto const bounds = amr::distributed::maximum(
            {time_, finalTime, -limit, double(steps_)});
        double end = 0;
        Links::checked([&] {
            if (error) std::rethrow_exception(error);
            if (!gas_.partitioned() || gas_.reacting() || gas_.speciesCount() ||
                gas_.omega().rotating() || gas_.scale().enabled() || getOptions().hydro.weno())
                throw std::invalid_argument("Coupled dust step requires stationary resident Euler DG");
            if (!plan_.matches(gas, dust))
                throw std::invalid_argument("Stale gas-dust overlap plan");
            if (!(std::isfinite(time_) && std::isfinite(finalTime) && time_ < finalTime &&
                    time_ == bounds[0] && finalTime == bounds[1] && double(steps_) == bounds[3] &&
                    steps_ < std::numeric_limits<std::size_t>::max()))
                throw std::invalid_argument("Inconsistent gas-dust clock");
            limit = -bounds[2];
            end = std::min(finalTime, time_ + limit);
            if (end - time_ > limit) end = std::nextafter(end, time_);
            if (!(end > time_)) throw std::runtime_error("Dust transport time step underflow");
        });
        return end;
    }

public:
    CoupledStep(Gas &gas, Stamp g, LeafMesh &dust, Stamp d, Grain grain, double time = 0)
      : gas_(gas), transport_(dust), source_(gas, dust, grain), plan_(gas, g, dust, d), time_(time) {}

    double time() const { return time_; }
    std::size_t steps() const { return steps_; }

    // The optional owner check runs inside the final drag vote, after
    // replies and candidate validation. It may reject by throwing. It must
    // not mutate either mesh or enter any collective.
    StepReport advance(Links const &links, Stamp gas, Stamp dust, double finalTime,
        auto const &check) {
        double const end = endpoint(gas, dust, finalTime);
        auto const updates = gas_.lastCellUpdates();
        auto const fineSteps = gas_.lastFineSteps();
        auto const bytes = gas_.payloadBytes(), packets = gas_.packets();
        StepReport result;
        result.dt = gas_.advance(time_, end, amr::TimeStepping::synchronized);
        bool transported = false;
        try {
            double const dt = result.dt;
            Links::checkInterval(dt > 0 && dt <= end - time_ && time_ + dt > time_ ? dt : -1.);
            result.gasUpdates = gas_.lastCellUpdates();
            result.gas = {gas_.payloadBytes() - bytes, gas_.packets() - packets};
            result.dust = transport_.transport(links, dt, true);
            transported = true;
            source_.exchangeChecked(links, plan_, gas, dust, dt, [&](DragTraffic const &traffic) {
                result.drag = traffic;
                check(result);
            });
        } catch (...) {
            // For synchronized, unforced DG, snapshotSpeeds saved every
            // owned start mode in nState_ and no substep replaced it.
            // Replay needs no allocation. Count actual network traffic
            // even on failure, but restore the accepted step counters.
            if (transported) transport_.undo();
            for (std::size_t p = 0; p < gas_.size(); ++p)
                if (gas_.owns(p)) gas_.sourceScratch(p).swap(gas_.state(p));
            gas_.lastCellUpdates_ = updates;
            gas_.lastFineSteps_ = fineSteps;
            throw;
        }
        time_ += result.dt;
        ++steps_;
        return result;
    }

    StepReport advance(Links const &links, Stamp gas, Stamp dust, double finalTime) {
        return advance(links, gas, dust, finalTime, [](StepReport const &) {});
    }
};

}    // namespace dust
