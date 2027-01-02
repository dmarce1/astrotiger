// One owner-local gas interval with periodic gravity and gray M1.
// Gravity advances the gas once. The radiation hierarchy then subcycles
// over that accepted interval, as in the existing RadiationHydro driver.
// See Skinner & Ostriker (2013), arXiv:1306.0010 for operator splitting
// and Mullen et al. (2021), arXiv:2012.01340 for conservative gravity work.
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <exception>
#include <limits>
#include <optional>
#include <span>
#include <stdexcept>
#include <utility>
#include <vector>

#include "amr_coupling_source.hpp"
#include "amr_gravity.hpp"
#include "amr_particles.hpp"
#include "gravity_kick.hpp"
#include "options.hpp"

namespace amr::coupling {

namespace d = distributed;

struct GravityClock {
    double time = 0;
    std::size_t steps = 0, cycles = 0;
};

struct GravityInterval {
    double dt = 0;
    std::size_t cycles = 0;
    double bindingBefore = 0, bindingAfter = 0;
    d::CouplingTraffic exchange;
};

struct GravityPhysics {
    double constant, mu, ratio;
    Opacities opacity;
};

// A local run borrows the live array. Distributed particles must belong
// to the installed store. After a veto, rebuilding the field must use the
// accepted remote positions for torque, not a previous checkpoint's x.
struct GravityMatter {
    std::span<dark_matter::Particle> particles{};
    d::ParticleStore *store = nullptr;
};

// Lifetime is one fixed pair of layouts. Keep links across rebuilds, but
// reacquire the gas, light and particle views after regrid or restart.
class GravityCycle {
    // Both counters must remain representable in the coupled checkpoint.
    static constexpr std::size_t countLimit = std::numeric_limits<int>::max();
    using Gas = Hydro3D;
    using Field = PeriodicGravity<Gas>;
    using Source = RadiationHydro<Gas>::OwnerSource;
    using Moments = std::vector<RadiationState<double, 3>>;

    Gas &gas_;
    M1Mesh &light_;
    GravityMatter matter_;
    double constant_, ratio_;
    Source source_;
    d::CouplingLinks const &links_;
    d::CouplingPlan plan_;
    d::Result traffic_;
    std::optional<Field> gravity_;

    // Source exchange reuses the RK scratch. Save only the local active
    // patches and the local ID block, never ghosts, solver slabs, mesh
    // potentials or exchanged traces.
    std::vector<Gas::Fields> gasStart_;
    std::vector<Moments> lightStart_;
    std::vector<d::Body> ownedStart_;
    std::vector<d::ParticleStore::Sample> samplesStart_;
    gravity::KickMoments momentsStart_;
    double potentialStart_ = 0.;
    std::vector<dark_matter::Particle> localStart_;

    static void checkMoment(RadiationState<double, 3> const &u) {
        if (!std::isfinite(u[3]) || !u.sanityCheck())
            throw std::runtime_error("Invalid coupled M1 moment");
    }

    void save() {
        std::size_t g = 0, l = 0;
        for (std::size_t p = 0; p < gas_.size(); ++p) {
            if (!gas_.owns(p)) continue;
            if (g == gasStart_.size()) gasStart_.emplace_back();
            gasStart_[g++] = std::as_const(gas_).state(p);
        }
        for (std::size_t p = 0; p < light_.size(); ++p) {
            if (!light_.owns(p)) continue;
            if (l == lightStart_.size()) lightStart_.emplace_back();
            lightStart_[l++] = light_.state(p);
        }
        if (auto const *store = matter_.store) {
            ownedStart_ = store->bodies;
            momentsStart_ = store->moments;
            potentialStart_ = store->potential;
        } else {
            localStart_.assign(matter_.particles.begin(), matter_.particles.end());
        }
    }

    void restore() {
        // Discard the candidate field. Its slab buffers and particle force
        // cache are derived from the rejected positions. Rebuild only on retry.
        gravity_.reset();
        std::size_t g = 0, l = 0;
        for (std::size_t p = 0; p < gas_.size(); ++p)
            if (gas_.owns(p)) gas_.state(p).swap(gasStart_[g++]);
        for (std::size_t p = 0; p < light_.size(); ++p)
            if (light_.owns(p)) light_.state(p).swap(lightStart_[l++]);
        if (auto *store = matter_.store) {
            store->bodies.swap(ownedStart_);
            store->samples.swap(samplesStart_);
            store->moments = momentsStart_;
            store->potential = potentialStart_;
        } else {
            std::copy(localStart_.begin(), localStart_.end(), matter_.particles.begin());
        }
    }

    // No peer enters the subsequent distributed phase when a local
    // preparation or final physical acceptance test fails.
    static void agree(auto const &local) {
        std::exception_ptr error;
        try {
            local();
        } catch (...) {
            error = std::current_exception();
        }
        if (d::maximum({double(bool(error)), 0., 0., 0.})[0]) {
            if (error) std::rethrow_exception(error);
            throw std::runtime_error("A peer rejected the coupled gravity step");
        }
    }

    void prepareField() {
        if (!constant_ || gravity_) return;
        auto *owned = matter_.store ? &matter_.store->bodies : nullptr;
        bool const mixed = owned || !matter_.particles.empty();
        gravity_.emplace(gas_, 1., constant_, d::sites() > 1 ? &traffic_ : nullptr,
            matter_.particles, mixed, owned);
    }

    GravityInterval evolve(GravityClock const &clock, double end,
        d::MeshStamp g, d::MeshStamp l) {
        constexpr auto method = TimeStepping::synchronized;
        GravityInterval result;
        prepareField();
        if (gravity_) {
            result.bindingBefore = gravity_->potentialEnergy();
            result.dt = gravity_->advance(clock.time, end, method);
            result.bindingAfter = gravity_->potentialEnergy();
        } else {
            result.dt = gas_.advance(clock.time, end, method);
        }
        if (!(result.dt > 0 && result.dt <= end - clock.time && clock.time + result.dt > clock.time))
            throw std::runtime_error("Invalid coupled gravity interval");
        double elapsed = 0;
        while (elapsed < result.dt) {
            double const dt = light_.advance(result.dt - elapsed, method, 0., ratio_,
                false, checkMoment, elapsed, 1.);
            if (!(elapsed + dt > elapsed && dt <= result.dt - elapsed))
                throw std::runtime_error("Invalid coupled M1 interval");
            auto const work = source_.exchange(links_, plan_, g, l, dt);
            auto &s = result.exchange;
            s.bytes += work.bytes;
            s.packets += work.packets;
            s.inputs += work.inputs;
            s.replies += work.replies;
            s.gasFiner += work.gasFiner;
            s.lightFiner += work.lightFiner;
            elapsed += dt;
            ++result.cycles;
        }
        return result;
    }

public:
    GravityCycle(Gas &gas, d::MeshStamp g, M1Mesh &light, d::MeshStamp l,
        d::CouplingLinks const &links, GravityPhysics physics, GravityMatter matter = {})
      : gas_(gas), light_(light), matter_(matter)
      , constant_(physics.constant), ratio_(physics.ratio)
      , source_(gas, light, physics.mu, physics.opacity, ratio_)
      , links_(links), plan_(gas, g, light, l) {
        if (gas.scale().enabled() || gas.omega().rotating() || gas.speciesCount() ||
            !(physics.constant >= 0 && std::isfinite(physics.constant)) ||
            (d::sites() == 1 && matter.store) ||
            (d::sites() > 1 && !matter.particles.empty()) ||
            (matter.store && (matter.store != d::resident || getOptions().starFormation.feedback)) ||
            (!physics.constant && (matter.store || !matter.particles.empty())))
            throw std::invalid_argument("Expected stationary periodic gas and optional self-gravitating particles");
    }

    GravityCycle(GravityCycle const &) = delete;
    GravityCycle &operator=(GravityCycle const &) = delete;

    d::Result const &traffic() const { return traffic_; }

    // A review may throw on one owner after the final radiation exchange.
    // It must neither mutate the solution nor enter a collective. Physical
    // vetoes are recoverable; allocation and HPX transport failures are fatal.
    GravityInterval advance(GravityClock &clock, double end, d::MeshStamp g, d::MeshStamp l,
        auto const &review) {
        // As in the coupled dust step, compare each local clock to the
        // maxima and vote before evolving. A mismatch on any one owner
        // rejects the step without adding an extra collective.
        std::array<double, 4> const phase{clock.time, end, double(clock.steps), double(clock.cycles)};
        auto const bounds = d::maximum(phase);
        agree([&] {
            if (phase != bounds || !plan_.matches(g, l) ||
                (matter_.store && matter_.store != d::resident) ||
                !(end > clock.time && clock.time >= 0 && std::isfinite(end)) ||
                clock.cycles < clock.steps || clock.cycles >= countLimit)
                throw std::invalid_argument("Stale coupled gravity plan or invalid clock");
            save();
        });
        // As in ParticleChange, preserve the accepted ID block by swapping
        // buffers. The next gravity solve fills the other block. Wait until
        // every owner has passed preflight before changing any live storage.
        if (matter_.store) matter_.store->samples.swap(samplesStart_);
        auto const previous = traffic_;
        GravityInterval result;
        try {
            result = evolve(clock, end, g, l);
            agree([&] {
                if (result.cycles > countLimit - clock.cycles)
                    throw std::overflow_error("M1 cycle count overflow");
                review(std::as_const(result));
            });
        } catch (...) {
            restore();
            traffic_ = previous;
            throw;
        }
        clock.time = Gas::Grid::stepEndTime(clock.time, result.dt, end);
        ++clock.steps;
        clock.cycles += result.cycles;
        return result;
    }

    GravityInterval advance(GravityClock &clock, double end, d::MeshStamp g, d::MeshStamp l) {
        return advance(clock, end, g, l, [](GravityInterval const &) {});
    }
};

}    // namespace amr::coupling
