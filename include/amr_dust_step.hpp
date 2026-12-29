// One accepted interval on periodic resident meshes, with dust regrids at synchronization.
// Same split as dust::Hydro::advanceWith: gas, pressureless FV, then drag.
#pragma once

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <exception>
#include <limits>
#include <memory>
#include <optional>
#include <span>
#include <stdexcept>
#include <type_traits>
#include <utility>
#include <vector>

#include "amr_dust_drag.hpp"
#include "amr_dust_remap.hpp"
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

    double endpoint(Stamp gas, Stamp dust, double finalTime, DragSampling sampling) const {
        // Share the dust CFL reduction with clock agreement. Retain a
        // donor error until all peers have reached the same vote.
        double limit = 0;
        std::exception_ptr error;
        try {
            limit = transport_.localLimit();
        } catch (...) {
            error = std::current_exception();
        }
        // Encode the per-step choice in the sign of the existing count
        // check. Distinguish both choices at step zero without a new vote.
        bool const common = sampling == DragSampling::gasVolume;
        double const phase = common ? -1. - double(steps_) : double(steps_);
        auto const bounds = amr::distributed::maximum({time_, finalTime, -limit, phase});
        double end = 0;
        Links::checked([&] {
            if (error) std::rethrow_exception(error);
            if (common && transport_.mesh_.bins() != 1)
                throw std::invalid_argument("Common-volume drag requires a single grain size");
            if (!gas_.partitioned() || gas_.reacting() || gas_.speciesCount() ||
                gas_.omega().rotating() || gas_.scale().enabled() || getOptions().hydro.weno())
                throw std::invalid_argument("Coupled dust step requires stationary resident Euler DG");
            if (!plan_.matches(gas, dust))
                throw std::invalid_argument("Stale gas-dust overlap plan");
            if (!(std::isfinite(time_) && std::isfinite(finalTime) && time_ < finalTime &&
                    time_ == bounds[0] && finalTime == bounds[1] && phase == bounds[3] &&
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
    CoupledStep(Gas &gas, Stamp g, LeafMesh &dust, Stamp d, Grain grain, double time = 0,
        std::size_t steps = 0)
      : CoupledStep(gas, g, dust, d, std::span<Grain const>(&grain, 1), time, steps) {}

    CoupledStep(Gas &gas, Stamp g, LeafMesh &dust, Stamp d, std::span<Grain const> grains,
        double time = 0, std::size_t steps = 0)
      : gas_(gas), transport_(dust), source_(gas, dust, grains), plan_(gas, g, dust, d),
        time_(time), steps_(steps) {}

    double time() const { return time_; }
    std::size_t steps() const { return steps_; }

private:
    friend class AdaptiveRun;

    // Only scratch from a completed or vetoed interval is discarded.
    // A retry recreates it in prepare() and transport().
    void releaseScratch() {
        for (auto &v : transport_.next_) std::vector<State>().swap(v);
        for (auto &v : source_.momentum_) std::vector<Vector>().swap(v);
        for (auto &v : source_.gasChange_) decltype(source_.gasChange_)::value_type().swap(v);
    }

    std::unique_ptr<LeafMesh> stageDust(Links const &links, Stamp gas, Stamp &next,
        double threshold, RegridReport &report) {
        source_.checkConfiguration();
        namespace remap = remap_detail;
        auto &mesh = transport_.mesh_;
        int const block = mesh.region(0).box.span(0);
        auto const bounds = amr::distributed::maximum({time_, double(steps_), threshold, -threshold});
        std::vector<remap::Mark> marks;
        Links::checked([&] {
            if (!steps_ || bounds[0] != time_ || bounds[1] != double(steps_) ||
                !plan_.matches(gas, next))
                throw std::logic_error("Stale dust regrid or missing synchronization");
            if (!(threshold > 0 && std::isfinite(threshold) && bounds[2] == -bounds[3]))
                throw std::invalid_argument("Invalid or inconsistent dust density threshold");
            marks = remap::mark(mesh, block, threshold);
        });
        std::unique_ptr<LeafMesh> candidate;
        Links::checked([&] {
            auto layout = remap::layout(links, mesh, block, std::move(marks), report);
            if (std::equal(layout.begin(), layout.end(), mesh.layout().begin(), mesh.layout().end(),
                    [](auto const &a, auto const &b) { return a.level == b.level && a.box == b.box; }))
                return;
            if (!++next.revision) throw std::overflow_error("Dust revision exhausted");
            releaseScratch();
            candidate = std::make_unique<LeafMesh>(mesh.baseWidth(), mesh.maxLevel(),
                std::move(layout), mesh.reversed(), mesh.bins());
        });
        if (candidate) {
            remap::transfer(links, mesh, *candidate, report, source_.slots_);
            report.changed = true;
        }
        return candidate;
    }

public:
    // Regrid between accepted steps. Gas and the common clock stay put.
    // A veto leaves the caller's dust stamp and every live plan usable.
    RegridReport adapt(Links const &links, Stamp gas, Stamp &dust, double threshold,
        auto const &check) {
        namespace remap = remap_detail;
        auto &mesh = transport_.mesh_;
        RegridReport report;
        Stamp next = dust;
        auto candidate = stageDust(links, gas, next, threshold, report);
        if (!candidate) return report;
        std::optional<LeafTransport> routes;
        std::optional<remap::Plan> plan;
        std::vector<std::vector<Vector>> momentum;
        Links::checked([&] {
            routes.emplace(*candidate);
            plan.emplace(gas_, gas, *candidate, next);
            momentum.resize(candidate->size());
            check(std::as_const(*candidate), std::as_const(report));
        });
        // The live transport and drag keep their references to mesh.
        // Publish the new contents and all indexing together without allocation.
        static_assert(std::is_nothrow_move_assignable_v<LeafMesh>);
        static_assert(std::is_nothrow_move_assignable_v<remap::Plan>);
        mesh = std::move(*candidate);
        transport_.boundary_.swap(routes->boundary_);
        transport_.routes_.swap(routes->routes_);
        transport_.next_.swap(routes->next_);
        transport_.counts_ = routes->counts_;
        source_.momentum_.swap(momentum);
        plan_ = std::move(*plan);
        dust = next;
        return report;
    }

    RegridReport adapt(Links const &links, Stamp gas, Stamp &dust, double threshold) {
        return adapt(links, gas, dust, threshold, [](LeafMesh const &, RegridReport const &) {});
    }

    // The optional owner check runs inside the final drag vote, after
    // replies and candidate validation. It may reject by throwing. It must
    // not mutate either mesh or enter any collective.
    StepReport advance(Links const &links, Stamp gas, Stamp dust, double finalTime,
        auto const &check, DragSampling sampling = DragSampling::leaf) {
        source_.checkConfiguration();
        double const end = endpoint(gas, dust, finalTime, sampling);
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
            result.dust = transport_.transport(links, dt, true, source_.slots_);
            transported = true;
            source_.exchangeChecked(links, plan_, gas, dust, dt, [&](DragTraffic const &traffic) {
                result.drag = traffic;
                check(result);
            }, sampling);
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
