#include <algorithm>
#include <bit>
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
#include "amr_particles.hpp"
#include "amr_profile.hpp"
#include "amr_workers.hpp"
#include "dark_matter.hpp"
#ifdef OCTOII_HELMHOLTZ
#include "helmholtz_state.hpp"
#endif
#include "options.hpp"
#include "species.hpp"
#include "srhd_state.hpp"

namespace amr::distributed {

enum class Model : std::uint8_t { euler, ader, srhdHll, srhdHllc, helmholtz };

// Each destination gets the same level and bounds per patch, then
// only its own modal coefficients. Both sides iterate in layout order.
struct Job {
    // The spatial dimension needs only one bit. Keep the header size fixed
    // and carry the console mesh's species count independently of run options.
    enum Flag : std::uint8_t { subcycle = 1, mixed = 2, refresh = 4, volume = 8, binding = 16, retained = 32 };
    int width, levels, speciesCount, maxCycles;
    Model model;
    std::uint8_t flags;
    double time, end, length, constant;
    static constexpr size_t headerBytes =
        4 * sizeof(int) + sizeof(Model) + sizeof(flags) + 4 * sizeof(double);
    std::vector<std::uint16_t> topology;
    std::vector<double> values;

    size_t replyCoefficients(size_t request) const {
        return flags & refresh ? 0 : request;
    }

    void serialize(auto &ar, unsigned) {
        ar & width & levels & speciesCount & maxCycles & model & flags & time & end &
            length & constant & topology & values;
    }
};

namespace {

void reserveBodies(std::vector<double> &out, size_t prefix, size_t count) {
    if (prefix > out.max_size() || count > (out.max_size() - prefix) / bodySize) {
        throw std::overflow_error("Distributed AMR particle payload exceeds vector capacity");
    }
    out.reserve(prefix + bodySize * count);
}

// The console's synchronized span stays untouched throughout the batch.
// Stable IDs are its indices, independent of the current patch decomposition.
template <typename Mesh>
struct ParticleTransfer {
    Mesh const &grid;
    double length;
    std::span<dark_matter::Particle> particles;
    bool refresh;

    size_t reserve(std::span<Job> jobs, std::span<size_t const> owners,
        std::span<size_t const> sizes) const {
        dark_matter::validate(particles, length);
        std::vector<size_t> counts(jobs.size());
        for (auto const &body : particles) {
            ++counts[owners[particlePatch(grid, length, body.position)]];
        }
        for (size_t i = 0; i < jobs.size(); ++i) {
            reserveBodies(jobs[i].values, sizes[i], counts[i]);
        }
        return (particles.size() - counts[0]) * bodySize * sizeof(double);
    }

    void pack(std::span<Job> jobs, std::span<size_t const> owners) const {
        for (size_t id = 0; id < particles.size(); ++id) {
            auto const &body = particles[id];
            auto const site = owners[particlePatch(grid, length, body.position)];
            packBody(jobs[site].values, {id, body});
        }
    }

    // Check the entire permutation and final ownership before committing
    // either species. Keep the records in the replies until then.
    void validate(std::span<std::span<double const>> input, std::span<size_t const> owners,
        std::span<size_t const> sizes, Result &result) const {
        // A field refresh cannot move or kick particles. Keep the original
        // records on the console and omit both the return trip and counters.
        if (refresh) {
            for (size_t i = 0; i < input.size(); ++i) {
                if (input[i].size() != sizes[i]) {
                    throw std::runtime_error("Unexpected particles in a gravity refresh reply");
                }
            }
            return;
        }
        std::vector<bool> seen(particles.size());
        size_t returned = 0;
        for (size_t i = 0; i < input.size(); ++i) {
            if (i) {
                if (input[i].size() - sizes[i] < 2) {
                    throw std::runtime_error("Missing distributed AMR particle counters");
                }
                auto const counters = input[i].last(2);
                result.particleMigrations += std::bit_cast<std::uint64_t>(counters[0]);
                result.remoteParticleSteps += std::bit_cast<std::uint64_t>(counters[1]);
                input[i] = input[i].first(input[i].size() - 2);
            }
            auto in = input[i].subspan(sizes[i]);
            if (in.size() % bodySize) {
                throw std::runtime_error("Incomplete distributed AMR particle reply");
            }
            while (!in.empty()) {
                auto const [id, body] = unpackBody(in);
                dark_matter::validate({&body, 1}, length);
                if (id >= particles.size() || seen[id] || body.mass != particles[id].mass ||
                    owners[particlePatch(grid, length, body.position)] != i) {
                    throw std::runtime_error("Inconsistent distributed AMR particle reply");
                }
                seen[id] = true;
                ++returned;
            }
        }
        if (returned != particles.size()) {
            throw std::runtime_error("Missing distributed AMR particles");
        }
    }

    void commit(std::span<std::span<double const> const> input) const {
        for (auto in : input) {
            while (!in.empty()) {
                auto const [id, body] = unpackBody(in);
                particles[id] = body;
            }
        }
    }
};

// Workers retain mixed 2LPT particles when the gas returns to the
// synchronized driver. The only reply tail is a fixed set of counters.
struct ResidentTransfer {
    size_t reserve(std::span<Job> jobs, std::span<size_t const>, std::span<size_t const> sizes) const {
        for (size_t i = 0; i < jobs.size(); ++i) jobs[i].values.reserve(sizes[i]);
        return 0;
    }
    void pack(std::span<Job>, std::span<size_t const>) const {}
    void commit(std::span<std::span<double const> const>) const {}

    void validate(std::span<std::span<double const>> input, std::span<size_t const>,
        std::span<size_t const> sizes, Result &result) const {
        size_t total = 0;
        for (size_t i = 0; i < input.size(); ++i) {
            if (input[i].size() != sizes[i] + 3)
                throw std::runtime_error("Unexpected resident particle reply");
            auto const counters = input[i].last(3);
            total += particleId(counters[0]);
            if (i) {
                result.particleMigrations += std::bit_cast<std::uint64_t>(counters[1]);
                result.remoteParticleSteps += std::bit_cast<std::uint64_t>(counters[2]);
            }
            input[i] = input[i].first(sizes[i]);
        }
        if (total != resident->count) throw std::runtime_error("Lost AMR particles");
    }
};

// On initial dispatch or a changed hierarchy, send only particles whose
// leaf ownership changed. Ordinary intervals already end on the right owner.
void distributeBodies(auto const &mesh, double length, bool refresh, Result &traffic) {
    if (!resident->repartition && !refresh) return;
    auto &bodies = resident->bodies;
    auto const me = rank();
    GravityBuffers out(sites());
    auto const checked = [](auto const &work) {
        std::exception_ptr error;
        try { work(); } catch (...) { error = std::current_exception(); }
        if (maximum({double(bool(error)), 0, 0, 0})[0]) {
            if (error) std::rethrow_exception(error);
            throw std::runtime_error("A peer could not assign AMR particles");
        }
    };
    checked([&] {
        size_t n = 0;
        for (auto const &body : bodies) {
            auto const owner = mesh.owner(particlePatch(mesh, length, body.particle.position));
            if (owner == me) bodies[n++] = body;
            else packBody(out[owner], body);
        }
        bodies.resize(n);
    });
    auto const packets = exchangeGravity(std::move(out), traffic);
    checked([&] {
        auto const kept = bodies.size();
        for (auto const &packet : packets) {
            std::span<double const> input(packet);
            while (!input.empty()) bodies.push_back(unpackBody(input));
        }
        if (kept != bodies.size())
            std::sort(bodies.begin(), bodies.end(), [](auto const &a, auto const &b) {
                return a.id < b.id;
            });
        resident->repartition = false;
    });
}

void appendResident(std::vector<double> &out, Result const &result) {
    out.insert(out.end(), {double(resident->bodies.size()),
        std::bit_cast<double>(std::uint64_t(result.particleMigrations)),
        std::bit_cast<double>(std::uint64_t(result.remoteParticleSteps))});
}

// A diagnostic solve uses density means and the three linear modes for
// mass centroids. The complete console mesh already has all the gas
// modes needed to limit the remap work.
void visitModes(auto &fields, size_t cells, std::uint8_t flags, int count,
    species::Field *composition, auto const &visit) {
    if (flags & Job::refresh) {
        for (size_t m = 0; m < 4; ++m) {
            visit(fields[3][m], cells);
        }
        return;
    }
    for (auto &field : fields) {
        for (auto &mode : field) {
            visit(mode, cells);
        }
    }
    // Two contiguous ranges per patch, before the optional particle tail.
    if (count) {
        size_t const means = cells * count;
        visit(composition->density, means);
        visit(composition->higher, means * (fields[0].size() - 1));
    }
}

void packMode(std::vector<double> &out, auto const &mode, size_t cells) {
    if (mode.size() != cells) {
        throw std::runtime_error("Incorrect distributed AMR field size");
    }
    out.insert(out.end(), std::begin(mode), std::end(mode));
}

void unpackMode(std::span<double const> &in, auto &mode, size_t cells) {
    if (mode.size() != cells || cells > in.size()) {
        throw std::runtime_error("Incorrect distributed AMR field size");
    }
    std::copy_n(in.data(), cells, std::begin(mode));
    in = in.subspan(cells);
}

template <typename Mesh>
Result evolve(Mesh &grid, double time, double end, int maxCycles, TimeStepping stepping,
    double length, double constant, std::span<dark_matter::Particle> particles, bool mixed,
    std::vector<Body> *owned = nullptr, Endpoint *endpoint = nullptr) {
    if constexpr (Mesh::dimensions == 3 && Mesh::hasTracer) {
        if (length > 0) {
            return evolveGravity(grid, time, end, maxCycles, stepping, length, constant,
                mixed, particles, owned, endpoint, getOptions().gravity.solver);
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
        if constexpr (requires { grid.lastSourceHeat(); })
            if (Mesh::reacting())
                result.sourceHeat += grid.lastSourceHeat();
    }
    result.bytes = grid.payloadBytes();
    result.packets = grid.packets();
    return result;
}

template <typename Mesh>
WorkerReply run(Job job, std::span<dark_matter::Particle> particles = {},
    Endpoint *endpoint = nullptr) {
    constexpr int D = Mesh::dimensions;
    size_t const me = rank();
    size_t const count = sites();
    bool const mixed = D == 3 && Mesh::hasTracer && (job.flags & Job::mixed);
    bool const refresh = job.flags & Job::refresh;
    bool const retained = job.flags & Job::retained;
    Endpoint localBinding;
    if (me && (job.flags & Job::binding)) {
        endpoint = &localBinding;
    }
    size_t values = job.values.size();
    size_t owned = 0;
    std::vector<Body> bodies;
    profile::Worker timing{rank()};
    std::unique_ptr<Mesh> grid;
    std::exception_ptr failure;
    try {
        auto const layout = unpackLayout<D>(std::move(job.topology), job.levels);
        auto owners = partition<D>(layout, job.levels, count, job.flags & Job::subcycle);
        owned = std::count(owners.begin(), owners.end(), me);
        auto const &frame = getOptions().grid;
        grid = std::make_unique<Mesh>(job.width, job.levels, layout, std::move(owners),
            frame.omega, frame.scale, mixed);
        if (job.speciesCount) {
            grid->allocateSpecies(job.speciesCount);
        }
        auto input = std::span<double const>(job.values);
        for (size_t p = 0; p < grid->size(); ++p) {
            if (grid->owns(p)) {
                size_t const cells = grid->region(p).box.volume();
                visitModes(grid->state(p), cells, job.flags, job.speciesCount,
                    job.speciesCount ? &grid->speciesField(p) : nullptr,
                    [&](auto &mode, size_t n) { unpackMode(input, mode, n); });
            }
        }
        if (retained) {
            if (!mixed || !resident || !input.empty())
                throw std::runtime_error("Invalid resident particle launch");
        } else if (mixed && input.size() % bodySize == 0) {
            values -= input.size();
            bodies.reserve(input.size() / bodySize);
            while (!input.empty()) {
                bodies.push_back(unpackBody(input));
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
    Result routing;
    if constexpr (D == 3 && Mesh::hasTracer) {
        if (retained) {
            resident->comparing = refresh && endpoint;
            distributeBodies(*grid, job.length, refresh, routing);
        }
    }
    auto *ownedBodies = retained ? &resident->bodies : (mixed ? &bodies : nullptr);
    auto result = evolve(*grid, job.time, refresh ? job.time : job.end, job.maxCycles,
        stepping, job.length, job.constant, particles, mixed, ownedBodies, endpoint);
    result.gravityBytes += routing.gravityBytes;
    result.gravityPackets += routing.gravityPackets;
    timing.finished = profile::now();
    if constexpr (D == 3 && Mesh::hasTracer) {
        if (refresh) {
            WorkerReply reply{result, {}};
            if (retained) appendResident(reply.values, result);
            return reply;
        }
    }
    // Detach completed arrays by moving their handles. Release RK/ADER scratch,
    // rollback states and halos before allocating the contiguous reply.
    std::vector<typename Mesh::Fields> completed;
    completed.reserve(owned);
    std::vector<species::Field> composition;
    if (job.speciesCount) {
        composition.reserve(owned);
    }
    for (size_t p = 0; p < grid->size(); ++p) {
        if (grid->owns(p)) {
            completed.push_back(std::move(grid->state(p)));
            if (job.speciesCount) {
                composition.push_back(std::move(grid->speciesField(p)));
            }
        }
    }
    grid.reset();
    WorkerReply reply{result, {}};
    if (retained) {
        reply.values.reserve(values + 3);
    } else if (mixed) {
        reserveBodies(reply.values, values + (me ? 2 : 0), bodies.size());
    } else {
        reply.values.reserve(values);
    }
    for (size_t i = 0; i < completed.size(); ++i) {
        auto &fields = completed[i];
        visitModes(fields, fields[0][0].size(), job.flags, job.speciesCount,
            job.speciesCount ? &composition[i] : nullptr,
            [&](auto const &mode, size_t n) { packMode(reply.values, mode, n); });
        fields = typename Mesh::Fields{};
        if (job.speciesCount) {
            composition[i] = {};
        }
    }
    if (retained) {
        appendResident(reply.values, result);
    } else if (mixed) {
        for (auto const &body : bodies) {
            packBody(reply.values, body);
        }
        if (me) {
            // Only mixed remote replies need these counters. Preserve all
            // integer bits without increasing the common worker header.
            reply.values.push_back(std::bit_cast<double>(std::uint64_t(result.particleMigrations)));
            reply.values.push_back(std::bit_cast<double>(std::uint64_t(result.remoteParticleSteps)));
        }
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
#ifdef OCTOII_HELMHOLTZ
        return run<HydroImpl<Hydro::RK, D, HelmholtzState>>(std::move(job));
#else
        break;
#endif
    }
    throw std::invalid_argument("Unknown distributed hydro model");
}

}    // namespace

WorkerReply runWorker(Job job) {
    return job.flags & Job::volume ? dispatch<3>(std::move(job)) : dispatch<2>(std::move(job));
}

}    // namespace amr::distributed

HPX_PLAIN_ACTION(amr::distributed::runWorker, runAmrWorker_action);

namespace amr::distributed {

namespace {

template <typename Mesh>
Result launchInterval(Mesh &grid, double time, double end, int maxCycles, TimeStepping stepping,
    double length, double constant, std::span<dark_matter::Particle> particles,
    bool refresh, Endpoint *endpoint) {
    if (rank() || grid.size() == 0 || (!refresh && maxCycles <= 0) || !std::isfinite(time) ||
        !std::isfinite(end) || end < time ||
        ((refresh || length != 0 || constant != 0 || !particles.empty()) &&
            (!(length > 0 && std::isfinite(length) && constant > 0 && std::isfinite(constant)) ||
                Mesh::dimensions != 3 || !Mesh::hasTracer || grid.scale().enabled() ||
                grid.omega().rotating()))) {
        throw std::invalid_argument("Invalid distributed AMR launch");
    }
    if (!refresh && time == end) {
        return Result{time};
    }
    if (sites() == 1) {
        return evolve(grid, time, end, maxCycles, stepping, length, constant,
            particles, !particles.empty(), nullptr, endpoint);
    }
    // Worker construction uses the run options already broadcast to all sites.
    auto const &frame = getOptions().grid;
    auto const &omega = grid.omega();
    if (grid.scale() != frame.scale || omega.x != frame.omega.x || omega.y != frame.omega.y ||
        omega.z != frame.omega.z || omega.clock != frame.omega.clock) {
        throw std::invalid_argument("Distributed mesh motion must match the run options");
    }
    constexpr int D = Mesh::dimensions;
    size_t const modes = grid.state(0)[0].size();
    // A single partial density is identical to the gas on every mode.
    // Reconstruct it on gather instead of sending it in both directions.
    int const speciesCount = refresh || grid.speciesCount() == 1 ? 0 : grid.speciesCount();
    size_t const coefficients =
        refresh ? 4 : (size_t(Mesh::State::fieldCount()) + speciesCount) * modes;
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
    bool const retained = D == 3 && Mesh::hasTracer && length > 0 && resident && particles.empty();
    std::uint8_t const flags = (stepping == TimeStepping::subcycle ? Job::subcycle : 0) |
        (retained ? Job::mixed | Job::retained : (particles.empty() ? 0 : Job::mixed)) | (refresh ? Job::refresh : 0) |
        (D == 3 ? Job::volume : 0) | (endpoint ? Job::binding : 0);
    Job common{grid.baseWidth(), grid.maxLevel(), speciesCount, maxCycles, model, flags,
        time, end, length, constant, {}, {}};
    // The Poisson solve reads starting positions and immutable masses.
    // Each worker advances only the records assigned to its patches.
    auto const local = [particles, endpoint](Job job) {
        return run<Mesh>(std::move(job), particles, endpoint);
    };
    auto const launch = [&](auto const &...tail) {
        return distribute<runAmrWorker_action>(grid.layout(), grid.maxLevel(),
            stepping == TimeStepping::subcycle, coefficients, std::move(common), local,
            [&](auto &out, size_t p) {
                size_t const cells = grid.region(p).box.volume();
                visitModes(grid.state(p), cells, flags, speciesCount,
                    speciesCount ? &grid.speciesField(p) : nullptr,
                    [&](auto const &mode, size_t n) { packMode(out, mode, n); });
            },
            [&](auto &in, size_t p) {
                size_t const cells = grid.region(p).box.volume();
                if (!refresh) {
                    visitModes(grid.state(p), cells, flags, speciesCount,
                        speciesCount ? &grid.speciesField(p) : nullptr,
                        [&](auto &mode, size_t n) { unpackMode(in, mode, n); });
                    if (grid.speciesCount() == 1)
                        grid.speciesField(p).template limit<D, Mesh::order, Degree::total>(
                            1, grid.state(p).getDensity());
                }
            },
            tail...);
    };
    if constexpr (D == 3 && Mesh::hasTracer) {
        if (retained) return launch(ResidentTransfer{});
        if (!particles.empty()) {
            return launch(ParticleTransfer<Mesh>{grid, length, particles, refresh});
        }
    }
    return launch();
}

}    // namespace

template <typename Mesh>
Result advance(Mesh &grid, double time, double end, int maxCycles, TimeStepping stepping,
    double length, double constant, std::span<dark_matter::Particle> particles,
    Endpoint *endpoint) {
    return launchInterval(grid, time, end, maxCycles, stepping, length, constant,
        particles, false, endpoint);
}

template <typename Mesh>
Result refreshGravity(Mesh &grid, double time, TimeStepping stepping, double length,
    double constant, std::span<dark_matter::Particle> particles, Endpoint *endpoint) {
    return launchInterval(grid, time, time, 0, stepping, length, constant,
        particles, true, endpoint);
}

template Result refreshGravity(Hydro3D &, double, TimeStepping, double, double,
    std::span<dark_matter::Particle>, Endpoint *);
template Result refreshGravity(AderHydro3D &, double, TimeStepping, double, double,
    std::span<dark_matter::Particle>, Endpoint *);

template Result advance(Hydro &, double, double, int, TimeStepping, double, double, std::span<dark_matter::Particle>, Endpoint *);
template Result advance(AderHydro &, double, double, int, TimeStepping, double, double, std::span<dark_matter::Particle>, Endpoint *);
template Result advance(Hydro3D &, double, double, int, TimeStepping, double, double, std::span<dark_matter::Particle>, Endpoint *);
template Result advance(AderHydro3D &, double, double, int, TimeStepping, double, double, std::span<dark_matter::Particle>, Endpoint *);
template Result advance(HydroImpl<Hydro::RK, 2, SRHDStateHLL> &,
    double, double, int, TimeStepping, double, double, std::span<dark_matter::Particle>, Endpoint *);
template Result advance(HydroImpl<Hydro::RK, 3, SRHDStateHLL> &,
    double, double, int, TimeStepping, double, double, std::span<dark_matter::Particle>, Endpoint *);
template Result advance(HydroImpl<Hydro::RK, 2, SRHDStateHLLC> &,
    double, double, int, TimeStepping, double, double, std::span<dark_matter::Particle>, Endpoint *);
template Result advance(HydroImpl<Hydro::RK, 3, SRHDStateHLLC> &,
    double, double, int, TimeStepping, double, double, std::span<dark_matter::Particle>, Endpoint *);
#ifdef OCTOII_HELMHOLTZ
template Result advance(HydroImpl<Hydro::RK, 2, HelmholtzState> &,
    double, double, int, TimeStepping, double, double, std::span<dark_matter::Particle>, Endpoint *);
template Result advance(HydroImpl<Hydro::RK, 3, HelmholtzState> &,
    double, double, int, TimeStepping, double, double, std::span<dark_matter::Particle>, Endpoint *);
#endif

}    // namespace amr::distributed
