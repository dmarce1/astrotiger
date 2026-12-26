#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <exception>
#include <iterator>
#include <memory>
#include <span>
#include <stdexcept>
#include <type_traits>
#include <utility>
#include <valarray>
#include <vector>

#include <hpx/hpx.hpp>
#include <hpx/serialization/vector.hpp>

#include "amr_collectives.hpp"
#include "amr_gravity.hpp"
#include "amr_hydro.hpp"
#include "amr_launch.hpp"
#include "amr_profile.hpp"
#include "amr_workers.hpp"
#include "dark_matter.hpp"
#ifdef ASTROTIGER_HELMHOLTZ
#include "helmholtz_state.hpp"
#endif
#include "options.hpp"
#include "srhd_state.hpp"

namespace amr::distributed {

enum class Model : std::uint8_t { euler, ader, srhdHll, srhdHllc, helmholtz };

// Each destination gets the same level and bounds per patch, then
// only its own modal coefficients. Both sides iterate in layout order.
struct Job {
    enum Flag : std::uint8_t { subcycle = 1, mixed = 2 };
    int width, levels, dimensions, maxCycles;
    Model model;
    std::uint8_t flags;
    double time, end, length, constant;
    static constexpr size_t headerBytes =
        4 * sizeof(int) + sizeof(Model) + sizeof(flags) + 4 * sizeof(double);
    std::vector<std::uint16_t> topology;
    std::vector<double> values;

    void serialize(auto &ar, unsigned) {
        ar & width & levels & dimensions & maxCycles & model & flags & time & end &
            length & constant & topology & values;
    }
};

namespace {

void pack(std::vector<double> &out, auto const &fields, size_t cells) {
    for (auto const &field : fields) {
        for (auto const &mode : field) {
            if (mode.size() != cells) {
                throw std::runtime_error("Incorrect distributed AMR field size");
            }
            out.insert(out.end(), std::begin(mode), std::end(mode));
        }
    }
}

void unpack(std::span<double const> &in, auto &fields, size_t cells) {
    for (auto &field : fields) {
        for (auto &mode : field) {
            if (mode.size() != cells || cells > in.size()) {
                throw std::runtime_error("Incorrect distributed AMR field size");
            }
            std::copy_n(in.data(), cells, std::begin(mode));
            in = in.subspan(cells);
        }
    }
}

template <typename Mesh>
Result evolve(Mesh &grid, double time, double end, int maxCycles, TimeStepping stepping,
    double length, double constant, std::span<dark_matter::Particle> particles, bool mixed) {
    if constexpr (Mesh::dimensions == 3 && Mesh::hasTracer) {
        if (length > 0) {
            return evolveGravity(grid, time, end, maxCycles, stepping, length, constant, mixed, particles);
        }
    }
    Result result{time};
    while (result.time < end && result.cycles < maxCycles) {
        double const dt = grid.advance(result.time, end, stepping);
        if (!(dt > 0 && std::isfinite(dt) && dt <= end - result.time)) {
            throw std::runtime_error("Invalid distributed AMR CFL step");
        }
        double const next = Mesh::Grid::stepEndTime(result.time, dt, end);
        if (next <= result.time) {
            throw std::runtime_error("Distributed AMR time step stalled");
        }
        result.time = next;
        ++result.cycles;
        result.fineSteps += grid.lastFineSteps();
        result.updates += grid.lastCellUpdates();
    }
    result.bytes = grid.payloadBytes();
    result.packets = grid.packets();
    return result;
}

template <typename Mesh>
WorkerReply run(Job job, std::span<dark_matter::Particle> particles = {}) {
    constexpr int D = Mesh::dimensions;
    size_t const me = rank();
    size_t const count = sites();
    size_t const values = job.values.size();
    size_t owned = 0;
    profile::Worker timing{rank()};
    std::unique_ptr<Mesh> grid;
    std::exception_ptr failure;
    try {
        auto const layout = unpackLayout<D>(std::move(job.topology), job.levels);
        auto owners = partition<D>(layout, job.levels, count, job.flags & Job::subcycle);
        owned = std::count(owners.begin(), owners.end(), me);
        auto const &frame = getOptions().grid;
        grid = std::make_unique<Mesh>(job.width, job.levels, layout, std::move(owners),
            frame.omega, frame.scale);
        auto input = std::span<double const>(job.values);
        for (size_t p = 0; p < grid->size(); ++p) {
            if (grid->owns(p)) {
                unpack(input, grid->state(p), grid->region(p).box.volume());
            }
        }
        if (!input.empty()) {
            throw std::runtime_error("Unexpected distributed AMR payload size");
        }
        std::vector<double>().swap(job.values);
    } catch (...) {
        failure = std::current_exception();
    }
    // A malformed partition must not leave other ranks entering the CFL solve.
    timing.initialized = profile::now();
    if (maximum({failure ? 1.0 : 0.0, 0, 0, 0})[0]) {
        if (failure) {
            std::rethrow_exception(failure);
        }
        throw std::runtime_error("A peer failed to initialize distributed AMR");
    }
    auto const stepping = job.flags & Job::subcycle ? TimeStepping::subcycle : TimeStepping::synchronized;
    auto const result = evolve(*grid, job.time, job.end, job.maxCycles, stepping,
        job.length, job.constant, particles, job.flags & Job::mixed);
    timing.finished = profile::now();
    // Detach completed arrays by moving their handles. Release RK/ADER scratch,
    // rollback states and halos before allocating the contiguous reply.
    std::vector<typename Mesh::Fields> completed;
    completed.reserve(owned);
    for (size_t p = 0; p < grid->size(); ++p) {
        if (grid->owns(p)) {
            completed.push_back(std::move(grid->state(p)));
        }
    }
    grid.reset();
    WorkerReply reply{result, {}};
    reply.values.reserve(values);
    for (auto &fields : completed) {
        pack(reply.values, fields, fields[0][0].size());
        fields = typename Mesh::Fields{};
    }
    return reply;
}

template <int D>
WorkerReply dispatch(Job job) {
    switch (job.model) {
    case Model::euler:
        return run<HydroImpl<Hydro::RK, D>>(std::move(job));
    case Model::ader:
        return run<HydroImpl<Ader, D>>(std::move(job));
    case Model::srhdHll:
        return run<HydroImpl<Hydro::RK, D, SRHDStateHLL>>(std::move(job));
    case Model::srhdHllc:
        return run<HydroImpl<Hydro::RK, D, SRHDStateHLLC>>(std::move(job));
    case Model::helmholtz:
#ifdef ASTROTIGER_HELMHOLTZ
        return run<HydroImpl<Hydro::RK, D, HelmholtzState>>(std::move(job));
#else
        break;
#endif
    }
    throw std::invalid_argument("Unknown distributed hydro model");
}

}    // namespace

WorkerReply runWorker(Job job) {
    return job.dimensions == 2 ? dispatch<2>(std::move(job)) : dispatch<3>(std::move(job));
}

}    // namespace amr::distributed

HPX_PLAIN_ACTION(amr::distributed::runWorker, runAmrWorker_action);

namespace amr::distributed {

template <typename Mesh>
Result advance(Mesh &grid, double time, double end, int maxCycles, TimeStepping stepping,
    double length, double constant, std::span<dark_matter::Particle> particles) {
    if (rank() || grid.size() == 0 || maxCycles <= 0 || !std::isfinite(time) ||
        !std::isfinite(end) || end < time ||
        ((length != 0 || constant != 0 || !particles.empty()) &&
            (!(length > 0 && std::isfinite(length) && constant > 0 && std::isfinite(constant)) ||
                Mesh::dimensions != 3 || !Mesh::hasTracer || grid.scale().enabled() ||
                grid.omega().rotating()))) {
        throw std::invalid_argument("Invalid distributed AMR launch");
    }
    if (time == end) {
        return Result{time};
    }
    if (sites() == 1) {
        return evolve(grid, time, end, maxCycles, stepping, length, constant,
            particles, !particles.empty());
    }
    // Worker construction uses the run options already broadcast to all sites.
    auto const &frame = getOptions().grid;
    auto const &omega = grid.omega();
    if (grid.scale() != frame.scale || omega.x != frame.omega.x || omega.y != frame.omega.y ||
        omega.z != frame.omega.z || omega.clock != frame.omega.clock) {
        throw std::invalid_argument("Distributed mesh motion must match the run options");
    }
    constexpr int D = Mesh::dimensions;
    size_t const coefficients = Mesh::State::fieldCount() * grid.state(0)[0].size();
    constexpr bool ader = std::is_same_v<typename Mesh::Grid::RungeKutta, Ader>;
    constexpr auto model = [] {
        if constexpr (Mesh::isSrhd) {
            return std::is_same_v<typename Mesh::State, SRHDStateHLL<double, D>> ?
                Model::srhdHll : Model::srhdHllc;
        } else if constexpr (Mesh::isHelmholtz) {
            return Model::helmholtz;
        } else {
            return ader ? Model::ader : Model::euler;
        }
    }();
    std::uint8_t const flags = (stepping == TimeStepping::subcycle ? Job::subcycle : 0) |
        (particles.empty() ? 0 : Job::mixed);
    Job common{grid.baseWidth(), grid.maxLevel(), D, maxCycles, model, flags,
        time, end, length, constant, {}, {}};
    // Only the local invocation captures particle storage. No particle data
    // or process-local addresses are serialized into a worker action.
    auto const local = [particles](Job job) { return run<Mesh>(std::move(job), particles); };
    return distribute<runAmrWorker_action>(grid.layout(), grid.maxLevel(),
        stepping == TimeStepping::subcycle, coefficients, std::move(common), local,
        [&](auto &out, size_t p) { pack(out, grid.state(p), grid.region(p).box.volume()); },
        [&](auto &in, size_t p) { unpack(in, grid.state(p), grid.region(p).box.volume()); });
}

template Result advance(Hydro &, double, double, int, TimeStepping, double, double, std::span<dark_matter::Particle>);
template Result advance(AderHydro &, double, double, int, TimeStepping, double, double, std::span<dark_matter::Particle>);
template Result advance(Hydro3D &, double, double, int, TimeStepping, double, double, std::span<dark_matter::Particle>);
template Result advance(AderHydro3D &, double, double, int, TimeStepping, double, double, std::span<dark_matter::Particle>);
template Result advance(HydroImpl<Hydro::RK, 2, SRHDStateHLL> &,
    double, double, int, TimeStepping, double, double, std::span<dark_matter::Particle>);
template Result advance(HydroImpl<Hydro::RK, 3, SRHDStateHLL> &,
    double, double, int, TimeStepping, double, double, std::span<dark_matter::Particle>);
template Result advance(HydroImpl<Hydro::RK, 2, SRHDStateHLLC> &,
    double, double, int, TimeStepping, double, double, std::span<dark_matter::Particle>);
template Result advance(HydroImpl<Hydro::RK, 3, SRHDStateHLLC> &,
    double, double, int, TimeStepping, double, double, std::span<dark_matter::Particle>);
#ifdef ASTROTIGER_HELMHOLTZ
template Result advance(HydroImpl<Hydro::RK, 2, HelmholtzState> &,
    double, double, int, TimeStepping, double, double, std::span<dark_matter::Particle>);
template Result advance(HydroImpl<Hydro::RK, 3, HelmholtzState> &,
    double, double, int, TimeStepping, double, double, std::span<dark_matter::Particle>);
#endif

}    // namespace amr::distributed
