// Owner-resident AMR. Only geometry, diagnostics and refinement
// marks return to the driver. I/O pulls or pushes a single patch at a time.
#include <algorithm>
#include <array>
#include <bit>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <exception>
#include <iterator>
#include <limits>
#include <memory>
#include <numeric>
#include <span>
#include <stdexcept>
#include <unordered_set>
#include <utility>
#include <vector>

#include <hpx/hpx.hpp>
#include <hpx/serialization/vector.hpp>

#include "amr_gas.hpp"
#include "amr_gravity.hpp"
#include "amr_interval.hpp"
#include "amr_lpt.hpp"
#include "amr_wave.hpp"
#include "amr_workers.hpp"
#include "hydro_initial.hpp"
#include "options.hpp"

namespace problems::gas {

namespace d = amr::distributed;
using Packet = std::vector<double>;
using Buffers = d::GravityBuffers;

void checked(auto const &work) {
    std::exception_ptr error;
    try {
        work();
    } catch (...) {
        error = std::current_exception();
    }
    if (d::maximum({double(bool(error)), 0, 0, 0})[0]) {
        if (error) std::rethrow_exception(error);
        throw std::runtime_error("A peer rejected the owner-local AMR gas state");
    }
}

}    // namespace problems::gas

#include "amr_gas_remap.ipp"

namespace problems::gas {

// One console driver joins all owners between phases. Only one of
// these grids is live, and it is released before HPX shuts down.
template <class Mesh>
std::unique_ptr<Mesh> grid;
d::Endpoint endpoint;

d::Model activeModel;
bool volume;

template <int D>
decltype(auto) visit(auto const &f) {
    using RK = amr::Hydro::RK;
    switch (activeModel) {
    case d::Model::euler: return f(grid<amr::HydroImpl<RK, D>>);
    case d::Model::ader: return f(grid<amr::HydroImpl<Ader, D>>);
    case d::Model::srhdHll: return f(grid<amr::HydroImpl<RK, D, SRHDStateHLL>>);
    case d::Model::srhdHllc: return f(grid<amr::HydroImpl<RK, D, SRHDStateHLLC>>);
    case d::Model::helmholtz:
#ifdef OCTOII_HELMHOLTZ
        return f(grid<amr::HydroImpl<RK, D, HelmholtzState>>);
#else
        break;
#endif
    }
    throw std::invalid_argument("Unknown resident gas model");
}

decltype(auto) local(auto const &f) {
    return volume ? visit<3>(f) : visit<2>(f);
}

decltype(auto) cosmologyGrid(auto const &f) {
    if (activeModel == d::Model::ader) return f(grid<amr::AderHydro3D>);
    return f(grid<amr::Hydro3D>);
}

enum class Phase : std::uint8_t { create, initialize, check, totals, error, tag, change, step, close };

struct Command {
    Phase phase;
    int width = 0, count = 0;
    double time = 0, end = 0, length = 0, constant = 0;
    bool binding = false;
    std::vector<std::uint16_t> topology{};

    d::Model model = d::Model::euler;
    bool volume = false;

    void serialize(auto &ar, unsigned) {
        ar & phase & width & count & time & end & length & constant & binding & topology;
        if (phase == Phase::create) ar & model & volume;
    }

    template <int D>
    void pack(std::vector<amr::PatchBox<D>> const &layout) {
        topology.reserve((1 + 2 * D) * layout.size());
        for (auto const &[level, box] : layout) {
            topology.push_back(level);
            for (int d = 0; d < D; ++d) {
                topology.push_back(box.lowerBound(d));
                topology.push_back(box.upperBound(d));
            }
        }
    }
};

template <class Mesh>
auto makeGrid(Command &job) {
    auto const &o = getOptions();
    auto const &a = o.amr;
    auto layout = d::unpackLayout<Mesh::dimensions>(std::move(job.topology), a.levels);
    auto owners = d::partition<Mesh::dimensions>(layout, a.levels, d::sites(), a.subcycle);
    auto result = std::make_unique<Mesh>(job.width, a.levels, layout,
        std::move(owners), o.grid.omega, o.grid.scale, true);
    if (job.count) result->allocateSpecies(job.count);
    return result;
}

// Return patch totals in layout order. The console folds the same terms
// as the serial hierarchy, without a second reduction or remote gas modes.
template <class Mesh>
Packet diagnostics(Mesh const &mesh, Command const &job) {
    constexpr int D = Mesh::dimensions;
    Packet result;
    for (std::size_t p = 0; p < mesh.size(); ++p) {
        if (!mesh.owns(p)) continue;
        if constexpr (D == 3 && Mesh::hasTracer) {
            if (job.phase == Phase::error) {
                auto const &name = getOptions().run.problem;
                result.push_back(waveError(mesh, p, job.time,
                    name == "gravitating_slab", name == "jeans_unstable"));
                continue;
            }
        }
        double const h = 1. / (mesh.baseWidth() * amr::refinementPower(mesh.region(p).level));
        double const cellVolume = D == 2 ? h * h : h * h * h;
        for (int f = 0; f < D + 2; ++f)
            result.push_back(cellVolume * mesh.state(p)[f][0].sum());
    }
    return result;
}

template <class Mesh>
Packet initialize(Mesh &mesh, double length) {
    auto const &options = getOptions();
    auto const &name = options.run.problem;
    if constexpr (Mesh::dimensions == 3 && Mesh::hasTracer) {
        if (name == "cosmology_3d") {
            auto const [lo, hi] = initialEntropy(mesh);
            initializeSpecies(mesh);
            return {lo, hi};
        }
        if (length > 0 && (name == "gravitating_slab" || name == "jeans_unstable" ||
                name == "jeans_stable")) {
            mesh.initialize([&](auto x) {
                return waveGas(x, length, name == "gravitating_slab", name == "jeans_unstable");
            });
            initializeSpecies(mesh);
            return {};
        }
    }
    initializePatchGas(mesh, name);
    return {};
}

// On initial dispatch or a changed hierarchy, send only particles whose
// leaf ownership changed. Ordinary intervals already end on the right owner.
void distributeBodies(auto const &mesh, double length, bool refresh, d::Result &traffic) {
    if (!d::resident->repartition && !refresh) return;
    auto &bodies = d::resident->bodies;
    auto const me = d::rank();
    Buffers out(d::sites());
    checked([&] {
        size_t n = 0;
        for (auto const &body : bodies) {
            auto const owner = mesh.owner(d::particlePatch(mesh, length, body.particle.position));
            if (owner == me) bodies[n++] = body;
            else d::packBody(out[owner], body);
        }
        bodies.resize(n);
    });
    auto const packets = d::exchangeGravity(std::move(out), traffic);
    checked([&] {
        auto const kept = bodies.size();
        for (auto const &packet : packets) {
            std::span<double const> input(packet);
            while (!input.empty()) bodies.push_back(d::unpackBody(input));
        }
        if (kept != bodies.size())
            std::sort(bodies.begin(), bodies.end(), [](auto const &a, auto const &b) {
                return a.id < b.id;
            });
        d::resident->repartition = false;
    });
}

template <class Mesh>
d::WorkerReply run(std::unique_ptr<Mesh> &current, Command job) {
    if (job.phase == Phase::close) {
        current.reset();
        endpoint = {};
        return {};
    }
    if (job.phase == Phase::create) {
        if (current) throw std::logic_error("Nested resident gas session");
        current = makeGrid<Mesh>(job);
        return {};
    }
    if (!current) throw std::logic_error("Missing AMR gas owner");
    if (job.phase == Phase::check) {
        current->checkOwnedRestart(job.count != 0);
        return {};
    }
    if (job.phase == Phase::initialize) return {{}, initialize(*current, job.length)};
    if (job.phase == Phase::totals || job.phase == Phase::error)
        return {{}, diagnostics(*current, job)};
    if (job.phase == Phase::tag) return {{}, tags(*current, job.end, job.count)};

    d::Result routing;
    Field work;
    double mean = 0;
    bool const change = job.phase == Phase::change;
    if (change) {
        std::unique_ptr<Mesh> next;
        checked([&] { next = makeGrid<Mesh>(job); });
        if constexpr (Mesh::dimensions == 3 && Mesh::hasTracer)
            if (job.binding) mean = background(*current);
        auto phi = std::exchange(endpoint.phi, {});
        if (!project(*current, *next, phi, mean, work, routing))
            return {{}, {0.}};
        current = std::move(next);
        if (!job.binding) return {{}, {1.}};
    }

    auto &mesh = *current;
    auto const bytes = mesh.payloadBytes(), packets = mesh.packets();
    auto const stepping = getOptions().amr.subcycle ? amr::TimeStepping::subcycle :
                                                      amr::TimeStepping::synchronized;
    d::profile::Worker timing{d::rank()};
    timing.initialized = d::profile::now();
    auto const evolve = [&] {
        if constexpr (Mesh::dimensions == 3 && Mesh::hasTracer) {
            if (job.length > 0) {
                if (d::resident) {
                    d::resident->comparing = change;
                    distributeBodies(mesh, job.length, change, routing);
                }
                auto result = d::evolveGravity(mesh, job.time, change ? job.time : job.end,
                    change ? 0 : job.count, stepping, job.length, job.constant,
                    bool(d::resident), {}, d::resident ? &d::resident->bodies : nullptr,
                    job.binding ? &endpoint : nullptr, getOptions().gravity.solver, true);
                if (change) {
                    settle(mesh, job.length, mean, work, endpoint.phi, routing);
                    endpoint = {};
                    if (d::resident) d::resident->comparing = false;
                }
                return result;
            }
        }
        return d::advanceHydro(mesh, job.time, job.end, job.count, stepping);
    };
    auto result = evolve();
    timing.finished = d::profile::now();
    result.bytes = mesh.payloadBytes() - bytes;
    result.packets = mesh.packets() - packets;
    result.gravityBytes += routing.gravityBytes;
    result.gravityPackets += routing.gravityPackets;
    if (!d::resident) return {result, {}};
    return {result, {double(d::resident->bodies.size()),
        std::bit_cast<double>(std::uint64_t(result.particleMigrations)),
        std::bit_cast<double>(std::uint64_t(result.remoteParticleSteps))}};
}

d::WorkerReply worker(Command job) {
    if (job.phase == Phase::create) {
        activeModel = job.model;
        volume = job.volume;
    }
    return local([&](auto &ptr) { return run(ptr, std::move(job)); });
}

void transfer(auto &fields, auto &parts, auto const &visit) {
    for (auto &field : fields)
        for (auto &mode : field) visit(mode);
    visit(parts.density);
    visit(parts.higher);
}

Packet pack(auto const &fields, species::Field const &parts) {
    Packet out;
    out.reserve(fields[0][0].size() * fields[0].size() * std::size(fields) +
        parts.density.size() + parts.higher.size());
    transfer(fields, parts, [&](auto const &v) {
        out.insert(out.end(), std::begin(v), std::end(v));
    });
    return out;
}

void unpack(auto &fields, species::Field &parts, std::span<double const> values) {
    transfer(fields, parts, [&](auto &v) {
        if (v.size() > values.size()) throw std::runtime_error("Short gas patch");
        std::copy_n(values.begin(), v.size(), std::begin(v));
        values = values.subspan(v.size());
    });
    if (!values.empty()) throw std::runtime_error("Long gas patch");
}

Packet fetch(std::size_t p) {
    return local([&](auto &ptr) {
        if (!ptr->owns(p)) throw std::runtime_error("Wrong AMR output owner");
        return pack(ptr->state(p), ptr->speciesField(p));
    });
}

void load(std::size_t p, Packet rows) {
    local([&](auto &ptr) {
        if (!ptr->owns(p)) throw std::runtime_error("Wrong AMR restart owner");
        unpack(ptr->state(p), ptr->speciesField(p), rows);
    });
}

}    // namespace problems::gas

HPX_PLAIN_ACTION(problems::gas::worker, residentGas_action);
HPX_PLAIN_ACTION(problems::gas::fetch, fetchGas_action);
HPX_PLAIN_ACTION(problems::gas::load, loadGas_action);

namespace problems {
namespace gas {

auto dispatch(Command job) {
    return d::execute<residentGas_action>(std::vector<Command>(d::sites(), job), worker);
}

auto combine(Command job, std::vector<d::WorkerReply> const &replies) {
    auto result = replies[0].result;
    std::size_t particles = 0;
    for (std::size_t i = 0; i < replies.size(); ++i) {
        auto const &[r, counters] = replies[i];
        if (r.time != result.time || r.cycles != result.cycles ||
            r.fineSteps != result.fineSteps || r.updates != result.updates ||
            counters.size() != (d::resident ? 3u : 0u))
            throw std::runtime_error("Inconsistent AMR gas owner result");
        if (d::resident) particles += d::particleId(counters[0]);
        if (!i) continue;
        result.bytes += r.bytes;
        result.packets += r.packets;
        result.gravityBytes += r.gravityBytes;
        result.gravityPackets += r.gravityPackets;
        result.poissonCells += r.poissonCells;
        result.remotePoissonCells += r.poissonCells;
        result.poissonBytes += r.poissonBytes;
        result.poissonPackets += r.poissonPackets;
        result.gpuPoissonCells += r.gpuPoissonCells;
        if (d::resident) {
            result.particleMigrations += std::bit_cast<std::uint64_t>(counters[1]);
            result.remoteParticleSteps += std::bit_cast<std::uint64_t>(counters[2]);
        }
        if (getOptions().reacting()) {
            result.sourceHeat += r.sourceHeat;
            result.transferBytes += sizeof(double);
        }
        result.transferBytes += sizeof(Phase) + 2 * sizeof(int) + 4 * sizeof(double) +
            sizeof(bool) + sizeof(std::uint16_t) * job.topology.size() +
            d::WorkerReply::headerBytes + counters.size() * sizeof(double) +
            (r.gravityPackets ? 4 * sizeof(std::size_t) : 0);
        result.transferPackets += 2;
    }
    if (d::resident && particles != d::resident->count) throw std::runtime_error("Lost AMR particles");
    return result;
}

template <std::size_t N, class Mesh>
auto reduce(Mesh const &mesh, Command job) {
    auto const replies = dispatch(job);
    std::vector<std::size_t> cursor(replies.size());
    std::array<double, N> result{};
    for (std::size_t p = 0; p < mesh.size(); ++p) {
        auto const site = mesh.owner(p);
        for (auto &sum : result) sum += replies[site].values.at(cursor[site]++);
    }
    return result;
}

}    // namespace gas

// Plane and patch layouts both use k-fastest storage. Each sender and
// receiver visits their intersection in patch order, without index records.
void mixed::installPlanes(int width, std::size_t first, std::size_t end, std::vector<double> &gas) {
    namespace d = amr::distributed;
    auto const sites = d::sites(), me = d::rank();
    auto const begin = [&](std::size_t site) {
        return width / sites * site + std::min(width % sites, site);
    };
    gas::cosmologyGrid([&](auto &ptr) {
        auto &mesh = *ptr;
        d::GravityBuffers out(sites);
        auto const visit = [&](std::size_t p, std::size_t lo, std::size_t hi, auto const &put) {
            auto const &b = mesh.region(p).box;
            int const stop = std::min(int(hi), int(b.upperBound(0)));
            for (int i = std::max(int(lo), int(b.lowerBound(0))); i < stop; ++i)
                for (int j = b.lowerBound(1); j < b.upperBound(1); ++j)
                    for (int k = b.lowerBound(2); k < b.upperBound(2); ++k)
                        put(b.flatten({i, j, k}), i, j, k);
        };
        gas::checked([&] {
            for (std::size_t p = 0; p < mesh.size(); ++p) {
                auto const peer = mesh.owner(p);
                visit(p, first, end, [&](int cell, int i, int j, int k) {
                    auto const *row = gas.data() + 4 + 5 * (((i - first) * width + j) * width + k);
                    if (peer == me) {
                        for (int f = 0; f < 5; ++f) mesh.state(p)[f][0][cell] = row[f];
                    } else {
                        out[peer].insert(out[peer].end(), row, row + 5);
                    }
                });
            }
        });
        d::Result traffic;
        auto const in = d::exchangeGravity(std::move(out), traffic);
        gas[2] += traffic.gravityBytes;
        gas[3] += traffic.gravityPackets;
        for (std::size_t peer = 0; peer < sites; ++peer) {
            if (peer == me) continue;
            std::size_t offset = 0;
            for (std::size_t p = 0; p < mesh.size(); ++p) {
                if (!mesh.owns(p)) continue;
                visit(p, begin(peer), begin(peer + 1), [&](int cell, int, int, int) {
                    for (int f = 0; f < 5; ++f)
                        mesh.state(p)[f][0][cell] = in[peer].at(offset++);
                });
            }
            if (offset != in[peer].size()) throw std::runtime_error("Long initial gas packet");
        }
    });
}

template <class Base>
ResidentMesh<Base>::~ResidentMesh() {
    if (!open_) return;
    try {
        gas::dispatch({gas::Phase::close});
    } catch (...) {
        std::fprintf(stderr, "Failed to release resident AMR gas\n");
    }
}

template <class Base>
std::size_t ResidentMesh<Base>::size() const {
    return open_ ? gas::grid<Base>->size() : 0;
}

template <class Base>
std::size_t ResidentMesh<Base>::cells() const {
    return gas::grid<Base>->cells();
}

template <class Base>
auto ResidentMesh<Base>::region(std::size_t p) const -> amr::PatchBox<dimensions> const & {
    return gas::grid<Base>->region(p);
}

template <class Base>
int ResidentMesh<Base>::speciesCount() const {
    return open_ ? gas::grid<Base>->speciesCount() : 0;
}

template <class Base>
void ResidentMesh<Base>::beginGasRead(Layout const &layout, int count) {
    gas::Command job{gas::Phase::create, width_, count};
    job.model = amr::distributed::hydroModel<Base>();
    job.volume = dimensions == 3;
    job.pack(layout);
    open_ = true;
    gas::dispatch(std::move(job));
}

template <class Base>
void ResidentMesh<Base>::acceptGas(std::size_t p, Fields const &fields, species::Block const *parts) {
    auto const peer = gas::grid<Base>->owner(p);
    peak_ = std::max(peak_, std::size_t(region(p).box.volume()));
    if (!peer) {
        auto &grid = *gas::grid<Base>;
        grid.state(p) = fields;
        if (parts) grid.speciesField(p) = *parts;
        return;
    }
    species::Field empty;
    auto packet = gas::pack(fields, parts ? static_cast<species::Field const &>(*parts) : empty);
    hpx::async<loadGas_action>(amr::distributed::workerTargets()[peer], p, std::move(packet)).get();
}

template <class Base>
void ResidentMesh<Base>::finishGasRead(bool advancing) {
    if (advancing || Base::isHelmholtz)
        gas::dispatch({gas::Phase::check, 0, int(advancing)});
}

template <class Base>
void ResidentMesh<Base>::create() {
    beginGasRead(amr::makeLayout<dimensions>(width_, {}, mode_, block_), 0);
}

template <class Base>
void ResidentMesh<Base>::initialize(double length) {
    gas::Command job{gas::Phase::initialize};
    job.length = length;
    auto const replies = gas::dispatch(job);
    if (getOptions().run.problem != "cosmology_3d") return;
    double low = std::numeric_limits<double>::infinity(), high = 0;
    for (auto const &r : replies) {
        low = std::min(low, r.values.at(0));
        high = std::max(high, r.values.at(1));
    }
    if constexpr (dimensions == 3) reportGas(gasProjection(width_, length), totals(), low, high);
}

template <class Base>
auto ResidentMesh<Base>::totals() const -> Totals {
    return gas::reduce<dimensions + 2>(*gas::grid<Base>, {gas::Phase::totals});
}

template <class Base>
double ResidentMesh<Base>::densityError(double time) const {
    return gas::reduce<1>(*gas::grid<Base>, {gas::Phase::error, 0, 0, time})[0];
}

template <class Base>
auto ResidentMesh<Base>::advance(double time, double end, int cycles, double length, double constant,
    bool binding) -> Result {
    namespace profile = amr::distributed::profile;
    auto const start = profile::now();
    cache_.reset();
    gas::Command job{gas::Phase::step, width_, cycles, time, end, length, constant,
        binding && levels_ > 0};
    auto const packed = profile::now();
    auto replies = gas::dispatch(job);
    auto const joined = profile::now();
    auto result = gas::combine(job, replies);
    if (profile::enabled) {
        std::fprintf(stderr, "amr_dispatch total=%.9f pack=%.9f execute=%.9f unpack=%.9f\n",
            profile::seconds(start), std::chrono::duration<double>(packed - start).count(),
            std::chrono::duration<double>(joined - packed).count(), profile::seconds(joined));
    }
    return result;
}

template <class Base>
bool ResidentMesh<Base>::adapt(double threshold, Result *refresh, double time,
    double length, double constant) {
    if (!levels_) return false;
    cache_.reset();
    std::vector<std::vector<amr::PointD<dimensions>>> marks(levels_);
    gas::Command ask{gas::Phase::tag, 0, block_};
    ask.end = threshold;
    for (auto const &reply : gas::dispatch(ask)) {
        for (auto value : reply.values) {
            auto key = std::uint64_t(value);
            amr::PointD<dimensions> x;
            for (int d = dimensions - 1; d >= 0; --d) {
                x[d] = block_ * int(key & 32767);
                key >>= 15;
            }
            marks.at(key).push_back(x);
        }
    }
    auto const next = amr::makeLayout<dimensions>(width_, std::move(marks), mode_, block_);
    if (next.size() == size() && std::equal(next.begin(), next.end(),
        gas::grid<Base>->layout().begin(),
        [](auto const &a, auto const &b) { return a.level == b.level && a.box == b.box; }))
        return false;
    gas::Command job{gas::Phase::change, width_, speciesCount(), time, time, length, constant,
        refresh != nullptr};
    job.pack(next);
    auto const replies = gas::dispatch(job);
    if (replies.front().values.size() == 1) return bool(replies.front().values[0]);
    *refresh = gas::combine(std::move(job), replies);
    return true;
}

template <class Base>
void ResidentMesh<Base>::fetch(std::size_t p) const {
    if (cache_ && cache_->index == p) return;
    cache_.reset();
    auto const &target = amr::distributed::workerTargets().at(gas::grid<Base>->owner(p));
    auto const rows = hpx::async<fetchGas_action>(target, p).get();
    auto &patch = cache_.emplace();
    patch.index = p;
    std::size_t const n = region(p).box.volume();
    peak_ = std::max(peak_, n);
    for (auto &field : patch.fields)
        for (auto &mode : field) mode.resize(n);
    patch.composition.resize(speciesCount(), n, patch.fields[0].size());
    gas::unpack(patch.fields, patch.composition, rows);
}

template <class Base>
auto ResidentMesh<Base>::state(std::size_t p) const -> Fields const & {
    if (!gas::grid<Base>->owner(p))
        return gas::grid<Base>->state(p);
    fetch(p);
    return cache_->fields;
}

template <class Base>
std::span<double const> ResidentMesh<Base>::species(std::size_t p) const {
    if (!gas::grid<Base>->owner(p)) return gas::grid<Base>->species(p);
    fetch(p);
    return cache_->composition.density;
}

template <class Base>
std::span<double const> ResidentMesh<Base>::speciesModes(std::size_t p) const {
    if (!gas::grid<Base>->owner(p)) return gas::grid<Base>->speciesModes(p);
    fetch(p);
    return cache_->composition.higher;
}

template <class Base>
void ResidentMesh<Base>::report() const {
    std::size_t local = 0;
    for (std::size_t p = 0; p < size(); ++p)
        if (!gas::grid<Base>->owner(p)) local += region(p).box.volume();
    std::printf("resident_gas_cells=%zu console_owned_gas_cells=%zu console_gas_io_peak=%zu\n",
        cells(), local, peak_);
}

template class ResidentMesh<amr::Hydro>;
template class ResidentMesh<amr::AderHydro>;
template class ResidentMesh<amr::Hydro3D>;
template class ResidentMesh<amr::AderHydro3D>;
template class ResidentMesh<amr::HydroImpl<amr::Hydro::RK, 2, SRHDStateHLL>>;
template class ResidentMesh<amr::HydroImpl<amr::Hydro::RK, 3, SRHDStateHLL>>;
template class ResidentMesh<amr::HydroImpl<amr::Hydro::RK, 2, SRHDStateHLLC>>;
template class ResidentMesh<amr::HydroImpl<amr::Hydro::RK, 3, SRHDStateHLLC>>;
#ifdef OCTOII_HELMHOLTZ
template class ResidentMesh<amr::HydroImpl<amr::Hydro::RK, 2, HelmholtzState>>;
template class ResidentMesh<amr::HydroImpl<amr::Hydro::RK, 3, HelmholtzState>>;
#endif

}    // namespace problems
