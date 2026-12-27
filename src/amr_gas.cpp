// Owner-resident mixed AMR. Only geometry, diagnostics and refinement
// marks return to the driver. I/O pulls or pushes a single patch at a time.
#include <algorithm>
#include <array>
#include <bit>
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
#include "amr_lpt.hpp"
#include "amr_wave.hpp"
#include "amr_workers.hpp"
#include "hydro_problems.hpp"
#include "options.hpp"

namespace problems::gas {

namespace d = amr::distributed;
using Packet = std::vector<double>;
using Buffers = d::GravityBuffers;
using Layout = ResidentMesh::Layout;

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

decltype(auto) local(auto const &f) {
    if (getOptions().hydro.integrator == "ader") return f(grid<amr::AderHydro3D>);
    return f(grid<amr::Hydro3D>);
}

enum class Phase : std::uint8_t { create, initialize, check, totals, tag, change, step, close };

struct Command {
    Phase phase;
    int width = 0, count = 0;
    double time = 0, end = 0, length = 0, constant = 0;
    bool binding = false;
    std::vector<std::uint16_t> topology{};

    void serialize(auto &ar, unsigned) {
        ar & phase & width & count & time & end & length & constant & binding & topology;
    }

    void pack(Layout const &layout) {
        topology.reserve(7 * layout.size());
        for (auto const &[level, box] : layout) {
            topology.push_back(level);
            for (int d = 0; d < 3; ++d) {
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
    auto layout = d::unpackLayout<3>(std::move(job.topology), a.levels);
    auto owners = d::partition<3>(layout, a.levels, d::sites(), a.subcycle);
    auto result = std::make_unique<Mesh>(job.width, a.levels, layout,
        std::move(owners), o.grid.omega, o.grid.scale, true);
    if (job.count) result->allocateSpecies(job.count);
    return result;
}

auto totals(auto const &mesh) {
    return d::sumPatches<double, 5>(mesh, d::sites(), [&](std::size_t p) {
        double const h = 1. / (mesh.baseWidth() * amr::refinementPower(mesh.region(p).level));
        double const volume = h * h * h;
        std::array<double, 5> row;
        for (int f = 0; f < 5; ++f) row[f] = volume * mesh.state(p)[f][0].sum();
        return row;
    }, [](std::size_t) {});
}

Packet initialize(auto &mesh, double length) {
    auto const &options = getOptions();
    auto const &name = options.run.problem;
    Packet bounds;
    if (name == "cosmology_3d") {
        checked([&] {
            auto const [lo, hi] = initialEntropy(mesh);
            bounds = {lo, hi};
        });
    } else if (name == "sedov_3d") {
        mesh.initialize([&](auto const &x) { return sedov3D(x, mesh.baseWidth()); });
    } else if (name == "sod_3d") {
        mesh.initialize(initSodShockTube<double, 3>);
    } else {
        mesh.initialize([&](auto x) {
            return waveGas(x, length, name == "gravitating_slab", name == "jeans_unstable");
        });
    }
    if (options.hydro.species) mesh.initializeSpecies(options.hydro.species);
    return bounds;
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
        current->checkOwnedRestart();
        return {};
    }
    if (job.phase == Phase::initialize) return {{}, initialize(*current, job.length)};
    if (job.phase == Phase::totals) {
        auto const row = totals(*current);
        return {{}, d::rank() ? Packet{} : Packet(row.begin(), row.end())};
    }
    if (job.phase == Phase::tag) return {{}, tags(*current, job.end)};

    d::Result routing;
    Field work;
    double mean = 0;
    bool const change = job.phase == Phase::change;
    if (change) {
        std::unique_ptr<Mesh> next;
        checked([&] { next = makeGrid<Mesh>(job); });
        if (job.binding) mean = background(*current);
        auto phi = std::exchange(endpoint.phi, {});
        if (!project(*current, *next, phi, mean, work, routing))
            return {{}, {0.}};
        current = std::move(next);
        if (!job.binding) return {{}, {1.}};
    }

    auto &mesh = *current;
    d::resident->comparing = change;
    distributeBodies(mesh, job.length, change, routing);
    auto const bytes = mesh.payloadBytes(), packets = mesh.packets();
    auto const stepping = getOptions().amr.subcycle ? amr::TimeStepping::subcycle :
                                                      amr::TimeStepping::synchronized;
    auto result = d::evolveGravity(mesh, job.time, change ? job.time : job.end,
        change ? 0 : job.count, stepping, job.length, job.constant, true, {},
        &d::resident->bodies, job.binding ? &endpoint : nullptr, getOptions().gravity.solver);
    if (change) {
        settle(mesh, job.length, mean, work, endpoint.phi, routing);
        endpoint = {};
        d::resident->comparing = false;
    }
    result.bytes = mesh.payloadBytes() - bytes;
    result.packets = mesh.packets() - packets;
    result.gravityBytes += routing.gravityBytes;
    result.gravityPackets += routing.gravityPackets;
    return {result, {double(d::resident->bodies.size()),
        std::bit_cast<double>(std::uint64_t(result.particleMigrations)),
        std::bit_cast<double>(std::uint64_t(result.remoteParticleSteps))}};
}

d::WorkerReply worker(Command job) {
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
    out.reserve(fields[0][0].size() * fields[0].size() * ResidentMesh::State::fieldCount() +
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
            r.fineSteps != result.fineSteps || r.updates != result.updates || counters.size() != 3)
            throw std::runtime_error("Inconsistent AMR gas owner result");
        particles += d::particleId(counters[0]);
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
        result.particleMigrations += std::bit_cast<std::uint64_t>(counters[1]);
        result.remoteParticleSteps += std::bit_cast<std::uint64_t>(counters[2]);
        result.transferBytes += sizeof(Phase) + 2 * sizeof(int) + 4 * sizeof(double) +
            sizeof(bool) + sizeof(std::uint16_t) * job.topology.size() +
            d::WorkerReply::headerBytes + 3 * sizeof(double) +
            (r.gravityPackets ? 4 * sizeof(std::size_t) : 0);
        result.transferPackets += 2;
    }
    if (particles != d::resident->count) throw std::runtime_error("Lost AMR particles");
    return result;
}

auto owner(std::size_t p) {
    return local([&](auto &ptr) { return ptr->owner(p); });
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
    gas::local([&](auto &ptr) {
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

ResidentMesh::~ResidentMesh() {
    if (!open_) return;
    try {
        gas::dispatch({gas::Phase::close});
    } catch (...) {
        std::fprintf(stderr, "Failed to release resident AMR gas\n");
    }
}

std::size_t ResidentMesh::size() const {
    return open_ ? gas::local([](auto &ptr) { return ptr->size(); }) : 0;
}

std::size_t ResidentMesh::cells() const {
    return gas::local([](auto &ptr) { return ptr->cells(); });
}

amr::PatchBox<3> const &ResidentMesh::region(std::size_t p) const {
    return gas::local([&](auto &ptr) -> auto const & { return ptr->region(p); });
}

int ResidentMesh::speciesCount() const {
    return open_ ? gas::local([](auto &ptr) { return ptr->speciesCount(); }) : 0;
}

void ResidentMesh::beginGasRead(Layout const &layout, int count) {
    gas::Command job{gas::Phase::create, width_, count};
    job.pack(layout);
    open_ = true;
    gas::dispatch(std::move(job));
}

void ResidentMesh::acceptGas(std::size_t p, Fields const &fields, species::Block const *parts) {
    auto const peer = gas::owner(p);
    peak_ = std::max(peak_, std::size_t(region(p).box.volume()));
    if (!peer) {
        gas::local([&](auto &ptr) {
            ptr->state(p) = fields;
            if (parts) ptr->speciesField(p) = *parts;
        });
        return;
    }
    species::Field empty;
    auto packet = gas::pack(fields, parts ? static_cast<species::Field const &>(*parts) : empty);
    hpx::async<loadGas_action>(amr::distributed::workerTargets()[peer], p, std::move(packet)).get();
}

void ResidentMesh::finishGasRead(bool advancing) {
    if (advancing) gas::dispatch({gas::Phase::check});
}

void ResidentMesh::create() {
    beginGasRead(amr::makeLayout<3>(width_, {}, mode_, block_), 0);
}

void ResidentMesh::initialize(double length) {
    gas::Command job{gas::Phase::initialize};
    job.length = length;
    auto const replies = gas::dispatch(job);
    if (getOptions().run.problem != "cosmology_3d") return;
    double low = std::numeric_limits<double>::infinity(), high = 0;
    for (auto const &r : replies) {
        low = std::min(low, r.values.at(0));
        high = std::max(high, r.values.at(1));
    }
    reportGas(gasProjection(width_, length), totals(), low, high);
}

auto ResidentMesh::totals() const -> std::array<double, 5> {
    auto const replies = gas::dispatch({gas::Phase::totals});
    std::array<double, 5> row;
    std::copy_n(replies.front().values.begin(), row.size(), row.begin());
    return row;
}

auto ResidentMesh::advance(double time, double end, int cycles, double length, double constant,
    bool binding) -> Result {
    cache_.reset();
    gas::Command job{gas::Phase::step, width_, cycles, time, end, length, constant,
        binding && levels_ > 0};
    return gas::combine(job, gas::dispatch(job));
}

bool ResidentMesh::adapt(double threshold, Result *refresh, double time,
    double length, double constant) {
    if (!levels_) return false;
    cache_.reset();
    std::vector<std::vector<amr::PointD<3>>> marks(levels_);
    gas::Command ask{gas::Phase::tag};
    ask.end = threshold;
    for (auto const &reply : gas::dispatch(ask)) {
        for (auto value : reply.values) {
            auto key = std::uint64_t(value);
            amr::PointD<3> x;
            for (int d = 2; d >= 0; --d) {
                x[d] = block_ * int(key & 32767);
                key >>= 15;
            }
            marks.at(key).push_back(x);
        }
    }
    auto const next = amr::makeLayout<3>(width_, std::move(marks), mode_, block_);
    if (next.size() == size() && std::equal(next.begin(), next.end(),
        gas::local([](auto &ptr) { return ptr->layout().begin(); }),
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

void ResidentMesh::fetch(std::size_t p) const {
    if (cache_ && cache_->index == p) return;
    cache_.reset();
    auto const &target = amr::distributed::workerTargets().at(gas::owner(p));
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

auto ResidentMesh::state(std::size_t p) const -> Fields const & {
    if (!gas::owner(p))
        return gas::local([&](auto &ptr) -> auto const & { return ptr->state(p); });
    fetch(p);
    return cache_->fields;
}

std::span<double const> ResidentMesh::species(std::size_t p) const {
    if (!gas::owner(p)) return gas::local([&](auto &ptr) { return ptr->species(p); });
    fetch(p);
    return cache_->composition.density;
}

std::span<double const> ResidentMesh::speciesModes(std::size_t p) const {
    if (!gas::owner(p)) return gas::local([&](auto &ptr) { return ptr->speciesModes(p); });
    fetch(p);
    return cache_->composition.higher;
}

void ResidentMesh::report() const {
    std::size_t local = 0;
    for (std::size_t p = 0; p < size(); ++p)
        if (!gas::owner(p)) local += region(p).box.volume();
    std::printf("resident_gas_cells=%zu console_owned_gas_cells=%zu console_gas_io_peak=%zu\n",
        cells(), local, peak_);
}

}    // namespace problems
