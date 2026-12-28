// One owner action per interval, from one common endpoint to the next
// regrid, checkpoint or final time. Included only by the coupled driver.
#pragma once

#include <cmath>
#include <cstddef>
#include <exception>
#include <optional>
#include <stdexcept>
#include <vector>

#include <hpx/hpx.hpp>

#include "amr_coupled_io.hpp"
#include "amr_coupling_initial.hpp"
#include "amr_coupling_source.hpp"
#include "amr_gas.hpp"
#include "amr_light.hpp"
#include "amr_workers.hpp"

namespace problems::coupled {

namespace d = amr::distributed;

enum class Phase : unsigned char { initialize, evolve, close };

struct Job {
    Phase phase;
    bool ader = false;
    d::MeshToken gas = 0, light = 0;
    d::MeshStamp g{}, l{};
    double time = 0, end = 0;
    int limit = 0;

    void serialize(auto &ar, unsigned) {
        ar & phase;
        if (phase != Phase::close) ar & ader & gas;
        if (phase == Phase::evolve)
            ar & light & g.id & g.revision & l.id & l.revision & time & end & limit;
    }
};

struct Reply {
    double time = 0;
    int steps = 0;
    std::size_t cycles = 0, gas = 0, light = 0;
    std::size_t gasFiner = 0, lightFiner = 0, bytes = 0, packets = 0;

    void serialize(auto &ar, unsigned) {
        ar & steps;
        if (steps) ar & time & cycles & gas & light & gasFiner & lightFiner & bytes & packets;
    }
};

// The two resident meshes have one driver. Keep channels alive across
// adaptations, but never hold a reference to an owner across actions.
struct Stream {
    d::CouplingLinks links;
    std::optional<d::CouplingPlan> plan;
};

static std::optional<Stream> stream;

template <class Gas>
Reply advance(Job const &job) {
    if (job.phase == Phase::initialize) {
        gasMesh<Gas>(job.gas).initialize(amr::coupling::material);
        return {};
    }
    if (!stream) stream.emplace();
    auto &plan = stream->plan;
    auto const &options = getOptions();
    auto const method = options.amr.subcycle ?
        amr::TimeStepping::subcycle : amr::TimeStepping::synchronized;
    double const ratio = options.radiation.clightRsla;
    Gas *gas = nullptr;
    std::optional<typename amr::RadiationHydro<Gas>::OwnerSource> source;
    std::exception_ptr error;
    try {
        gas = &gasMesh<Gas>(job.gas);
        auto &light = d::lightMesh(job.light);
        if (!plan || !plan->matches(job.g, job.l))
            plan.emplace(*gas, job.g, light, job.l);
        source.emplace(*gas, light, amr::coupledMu(Gas::State::kGamma), amr::coupledOpacity, ratio);
    } catch (...) {
        error = std::current_exception();
    }
    // A bad token or missing intersection on one owner must prevent the
    // others from entering the hydro collectives.
    if (d::maximum({double(bool(error)), 0., 0., 0.})[0]) {
        if (error) std::rethrow_exception(error);
        throw std::runtime_error("A peer rejected the coupled AMR layout");
    }
    auto const before = d::lightStats(job.light).updates;
    Reply result{job.time};
    while (result.steps < job.limit && result.time < job.end) {
        double const dt = gas->advance(result.time, job.end, method);
        if (!(result.time + dt > result.time && std::isfinite(dt)))
            throw std::runtime_error("Coupled hydro step made no progress");
        // Use the accepted step directly, without subtracting two rounded clocks.
        double elapsed = 0;
        while (elapsed < dt) {
            double const step = d::advanceLight(job.light, dt - elapsed, method, ratio, elapsed);
            if (!(elapsed + step > elapsed && std::isfinite(step)))
                throw std::runtime_error("Coupled radiation step made no progress");
            auto const traffic = source->exchange(stream->links, *plan, job.g, job.l, step);
            result.gasFiner += traffic.gasFiner;
            result.lightFiner += traffic.lightFiner;
            result.bytes += traffic.bytes;
            result.packets += traffic.packets;
            elapsed += step;
            ++result.cycles;
        }
        result.time += dt;
        ++result.steps;
    }
    // The occupied levels and stepping method are fixed for this interval.
    result.gas = gasOwnedUpdates(*gas) * result.steps;
    result.light = d::lightStats(job.light).updates - before;
    return result;
}

Reply run(Job job) {
    if (job.phase == Phase::close) {
        stream.reset();
        return {};
    }
    return job.ader ? advance<amr::AderHydro3D>(job) : advance<amr::Hydro3D>(job);
}

}    // namespace problems::coupled

HPX_PLAIN_ACTION(problems::coupled::run, advanceCoupledAmr_action);

namespace problems::coupled {

class Workers {
    std::vector<hpx::future<Reply>> pending_;
    std::vector<unsigned char> active_;
    bool open_ = false;

public:
    Reply work;

    Workers() : pending_(d::sites()), active_(pending_.size()) {}

    Reply dispatch(Job const &job) {
        auto const &targets = d::workerTargets();
        if (job.phase == Phase::evolve) open_ = true;
        for (std::size_t i = 1; i < targets.size(); ++i)
            pending_[i] = hpx::async<advanceCoupledAmr_action>(targets[i], job);
        std::exception_ptr error;
        Reply first;
        for (std::size_t i = 0; i < targets.size(); ++i) {
            try {
                auto const r = i ? pending_[i].get() : run(job);
                if (!i) first = r;
                if (first.time != r.time || first.steps != r.steps || first.cycles != r.cycles)
                    throw std::runtime_error("Inconsistent coupled AMR clocks");
                if (r.gas) active_[i] |= 1;
                if (r.light) active_[i] |= 2;
                if (i) {
                    work.gas += r.gas;
                    work.light += r.light;
                }
                work.gasFiner += r.gasFiner;
                work.lightFiner += r.lightFiner;
                work.bytes += r.bytes;
                work.packets += r.packets;
            } catch (...) {
                if (!error) error = std::current_exception();
            }
        }
        if (error) std::rethrow_exception(error);
        return first;
    }

    std::size_t owners(unsigned mask) const {
        std::size_t n = 0;
        for (auto a : active_) n += (a & mask) != 0;
        return n;
    }

    void close() {
        if (open_) dispatch({Phase::close});
        open_ = false;
    }

    ~Workers() {
        try {
            close();
        } catch (...) {
            // Preserve the interval failure during stack unwinding.
        }
    }
};

}    // namespace problems::coupled
