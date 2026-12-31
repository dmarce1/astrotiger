#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <exception>
#include <memory>
#include <span>
#include <stdexcept>
#include <tuple>
#include <unordered_set>
#include <utility>
#include <vector>

#include <hpx/hpx.hpp>
#include <hpx/serialization/array.hpp>
#include <hpx/serialization/shared_ptr.hpp>
#include <hpx/serialization/vector.hpp>

#include "amr_light.hpp"
#include "amr_light_initial.hpp"
#include "amr_workers.hpp"

namespace amr::distributed::light {

using Packet = std::vector<double>;
using Layout = ResidentLight::Layout;
constexpr auto fields = ResidentLight::fields;

// The console drives one ordered stream. Each worker independently
// checks its subsequence, including the case of no assigned leaves.
struct Owner {
    LightMesh mesh;
    std::size_t patch = 0, first = 0;
    bool sealed = false;
    int block;
    LightStats stats;
    std::size_t subcycled = 0;

    Owner(int width, int levels, LayoutMode mode, int block, Layout layout, bool subcycle)
      : mesh(width, levels, mode, block, std::move(layout), subcycle), block(block) {
        skipRemote();
        int lo = levels;
        for (auto const &region : mesh.layout()) lo = std::min(lo, region.level);
        for (std::size_t p = 0; p < mesh.size(); ++p) {
            if (!mesh.owns(p)) continue;
            auto const &r = mesh.region(p);
            auto const count = std::size_t(r.box.volume());
            stats.cells += count;
            subcycled += count * refinementPower(r.level - lo);
        }
    }

    void skipRemote() {
        while (patch < mesh.size() && !mesh.owns(patch)) ++patch;
    }
};

OwnerSlot<Owner> slot;

struct Setup {
    int width, levels, block;
    LayoutMode mode;
    bool subcycle;
    std::vector<std::uint16_t> topology;

    Setup() = default;
    Setup(int width, int levels, int block, LayoutMode mode, bool subcycle, Layout const &layout)
      : width(width), levels(levels), block(block), mode(mode), subcycle(subcycle) {
        topology.reserve(7 * layout.size());
        for (auto const &[level, box] : layout) {
            topology.push_back(level);
            for (int d = 0; d < 3; ++d) {
                topology.push_back(box.lowerBound(d));
                topology.push_back(box.upperBound(d));
            }
        }
    }

    void serialize(auto &ar, unsigned) {
        ar & width & levels & block & mode & subcycle & topology;
    }
};

void open(MeshToken key, Setup job) {
    auto layout = unpackLayout<3>(std::move(job.topology), job.levels);
    slot.open(key, std::make_unique<Owner>(
        job.width, job.levels, job.mode, job.block, std::move(layout), job.subcycle));
}

void seal(MeshToken key) {
    auto &state = slot.get(key);
    if (state.sealed || state.patch != state.mesh.size())
        throw std::logic_error("Incomplete or repeated owner M1 restore");
    state.sealed = true;
}

void close(MeshToken key) {
    // A failed open can have installed the stream on only some owners.
    if (slot.key() == key) slot.close(key);
}

std::size_t checkedCells(LightMesh const &mesh, std::size_t p, std::size_t first,
    std::size_t coefficients) {
    auto const n = coefficients / fields;
    if (p >= mesh.size() || coefficients % fields || !n || n > ResidentLight::maxCells)
        throw std::invalid_argument("Invalid M1 patch or slab size");
    auto const count = std::size_t(mesh.region(p).box.volume());
    if (first > count || n > count - first)
        throw std::out_of_range("M1 slab crosses patch boundary");
    return n;
}

void load(MeshToken key, std::size_t p, std::size_t first, std::span<double const> input) {
    auto &state = slot.get(key);
    auto const n = checkedCells(state.mesh, p, first, input.size());
    if (state.sealed || p != state.patch || first != state.first)
        throw std::logic_error("Out-of-order owner M1 restore");
    auto &cells = state.mesh.state(p);
    for (std::size_t i = 0; i < n; ++i) {
        auto &cell = cells[first + i];
        std::copy_n(input.begin() + fields * i, fields, cell.begin());
        if (!std::isfinite(cell[3]) || !cell.sanityCheck())
            throw std::runtime_error("Invalid M1 checkpoint moments");
    }
    state.first += n;
    if (state.first == cells.size()) {
        state.first = 0;
        ++state.patch;
        state.skipRemote();
    }
}

void receive(MeshToken key, std::size_t p, std::size_t first, Packet input) {
    load(key, p, first, input);
}

void copy(MeshToken key, std::size_t p, std::size_t first, std::span<double> output) {
    auto const &mesh = lightMesh(key);
    auto const n = checkedCells(mesh, p, first, output.size());
    if (!mesh.owns(p)) throw std::logic_error("Wrong M1 checkpoint owner");
    auto const &cells = mesh.state(p);
    for (std::size_t i = 0; i < n; ++i)
        std::copy_n(cells[first + i].begin(), fields, output.begin() + fields * i);
}

Packet fetch(MeshToken key, std::size_t p, std::size_t first, std::size_t size) {
    if (size > fields * ResidentLight::maxCells)
        throw std::invalid_argument("Oversized M1 checkpoint request");
    Packet output(size);
    copy(key, p, first, output);
    return output;
}

}    // namespace amr::distributed::light

HPX_PLAIN_ACTION(amr::distributed::light::open, openAmrLight_action);
HPX_PLAIN_ACTION(amr::distributed::light::seal, sealAmrLight_action);
HPX_PLAIN_ACTION(amr::distributed::light::close, closeAmrLight_action);
HPX_PLAIN_ACTION(amr::distributed::light::receive, receiveAmrLight_action);
HPX_PLAIN_ACTION(amr::distributed::light::fetch, fetchAmrLight_action);

namespace amr::distributed {

LightMesh &lightMesh(MeshToken key) {
    auto &state = light::slot.get(key);
    if (!state.sealed) throw std::logic_error("Unfinished M1 checkpoint restore");
    return state.mesh;
}

MeshToken stellarLightKey() {
    return light::slot.key();
}

ResidentLight::ResidentLight(int width, int levels, LayoutMode mode, int block, bool subcycle)
  : width_(width), levels_(levels), block_(block), mode_(mode), subcycle_(subcycle) {
    if (rank() || (mode != LayoutMode::patch && mode != LayoutMode::octree))
        throw std::invalid_argument("Invalid resident M1 driver or layout mode");
    // Check input before narrowing the topology to the wire format.
    LightMesh check(width, levels, mode, block);
}

ResidentLight::~ResidentLight() {
    cancelLightRead();
}

MeshStamp ResidentLight::stamp() const {
    if (!key()) return {};
    lightMesh(key());
    return light::slot.stamp();
}

std::size_t ResidentLight::size() const {
    return token_ ? light::slot.get(token_).mesh.size() : 0;
}

PatchBox<3> const &ResidentLight::region(std::size_t p) const {
    return light::slot.get(token_).mesh.layout().at(p);
}

std::size_t ResidentLight::owner(std::size_t p) const {
    if (p >= size()) throw std::out_of_range("Invalid M1 patch");
    return light::slot.get(token_).mesh.owner(p);
}

void ResidentLight::beginLightRead(Layout const &layout) {
    if (token_ || light::slot.key()) throw std::logic_error("Active M1 restart destination");
    // Build the local index first. Validation catches gaps, overlaps,
    // out-of-range coordinates and unbalanced neighbors before dispatch.
    if (mode_ == LayoutMode::octree) {
        for (auto const &patch : layout) {
            for (int d = 0; d < 3; ++d) {
                auto const lo = patch.box.lowerBound(d);
                if (lo % block_ || std::ptrdiff_t(patch.box.upperBound(d)) - lo != block_)
                    throw std::invalid_argument("Invalid M1 checkpoint block");
            }
        }
    }
    auto local = std::make_unique<light::Owner>(width_, levels_, mode_, block_, layout, subcycle_);
    token_ = nextMeshToken();
    light::slot.open(token_, std::move(local));
    patch_ = first_ = 0;
    if (sites() == 1) return;
    std::exception_ptr failure;
    try {
        light::Setup job(width_, levels_, block_, mode_, subcycle_, layout);
        // Send one compact geometry at a time. No field travels here.
        auto const &targets = workerTargets();
        for (std::size_t i = 1; i < targets.size(); ++i)
            hpx::async<openAmrLight_action>(targets[i], token_, job).get();
    } catch (...) {
        failure = std::current_exception();
    }
    if (failure) {
        cancelLightRead();
        std::rethrow_exception(failure);
    }
}

void ResidentLight::acceptLight(
    std::size_t p, std::size_t firstCell, std::span<double const> values) {
    if (!token_ || ready_ || patch_ != p || first_ != firstCell)
        throw std::logic_error("Out-of-order M1 checkpoint input");
    auto const &mesh = light::slot.get(token_).mesh;
    auto const n = light::checkedCells(mesh, p, firstCell, values.size());
    if (auto const peer = mesh.owner(p)) {
        hpx::async<receiveAmrLight_action>(workerTargets()[peer], token_, p, firstCell,
            light::Packet(values.begin(), values.end())).get();
    } else {
        light::load(token_, p, firstCell, values);
    }
    first_ += n;
    if (first_ == std::size_t(mesh.region(p).box.volume())) {
        first_ = 0;
        ++patch_;
    }
}

void ResidentLight::finishLightRead() {
    if (!token_ || ready_ || patch_ != size())
        throw std::logic_error("Incomplete or repeated M1 checkpoint input");
    for (std::size_t i = 1; i < sites(); ++i)
        hpx::async<sealAmrLight_action>(workerTargets()[i], token_).get();
    // Only give the coupled driver a key after all owners acknowledged.
    light::seal(token_);
    ready_ = true;
}

void ResidentLight::cancelLightRead() noexcept {
    if (!token_) return;
    ready_ = false;
    bool failed = false;
    for (std::size_t i = 1; i < sites(); ++i) {
        try {
            hpx::async<closeAmrLight_action>(workerTargets()[i], token_).get();
        } catch (...) {
            failed = true;
        }
    }
    if (failed) {
        std::fprintf(stderr, "Failed to release remote AMR light state\n");
        return;
    }
    light::close(token_);
    token_ = 0;
}

void ResidentLight::fetchLight(
    std::size_t p, std::size_t firstCell, std::span<double> values) const {
    auto const &mesh = lightMesh(key());
    light::checkedCells(mesh, p, firstCell, values.size());
    if (auto const peer = mesh.owner(p)) {
        auto const packet = hpx::async<fetchAmrLight_action>(
            workerTargets()[peer], token_, p, firstCell, values.size()).get();
        if (packet.size() != values.size()) throw std::runtime_error("Truncated M1 owner reply");
        std::copy(packet.begin(), packet.end(), values.begin());
    } else {
        light::copy(token_, p, firstCell, values);
    }
}

}    // namespace amr::distributed

#include "amr_light_remap.ipp"

namespace amr::distributed::light {

enum class Phase { pulse, tag, change, dark };

struct Job {
    Phase phase;
    MeshToken key;
    double threshold = 0;
    MeshToken next = 0;
    std::shared_ptr<Setup> setup{};

    void serialize(auto &ar, unsigned) {
        ar & phase & key;
        if (phase == Phase::tag) ar & threshold;
        if (phase == Phase::change) ar & next & setup;
    }
};

// Only distinct tile keys travel. As in makeLayout, a keep tag on a
// refined cell applies to the tile containing its parent.
Packet tags(LightMesh &mesh, int block, double threshold) {
    std::unordered_set<std::uint64_t> keys;
    auto const mark = [&](Cell c, bool split) {
        if (!mesh.owns(c.patch)) return;
        auto const &[level, box] = mesh.region(c.patch);
        auto const tile = [&](int l, int scale) {
            std::uint64_t key = l;
            for (int d = 0; d < 3; ++d) {
                int const x = box.lowerBound(d) + c.index / box.strides()[d] % box.span(d);
                key = (key << 15) | (x / scale);
            }
            keys.insert(key);
        };
        if (level) tile(level - 1, block * refinementRatio());
        if (split && level < mesh.maxLevel()) tile(level, block);
    };
    mesh.visitEnergyFaces([&](Cell a, Cell b) {
        double const left = mesh.state(a.patch)[a.index][3];
        double const right = mesh.state(b.patch)[b.index][3];
        if (left == right) return;
        double const jump = std::abs(right - left) / std::max(left, right);
        if (jump >= .5 * threshold) {
            mark(a, jump >= threshold);
            mark(b, jump >= threshold);
        }
    });
    return Packet(keys.begin(), keys.end());
}

using Sums = std::array<long double, fields>;

Sums sumPatch(LightMesh const &mesh, std::size_t p) {
    Sums sum{};
    for (auto const &u : mesh.state(p))
        for (std::size_t f = 0; f < fields; ++f) sum[f] += u[f];
    return sum;
}

// A patch sum can exceed DBL_MAX before the cell volume is applied.
// Use HPX's native long-double serialization and retain global patch
// order, including the rounding of each addition to the gas totals.
std::vector<Sums> patchSums(MeshToken key) {
    auto const &mesh = lightMesh(key);
    std::vector<Sums> sums;
    for (std::size_t p = 0; p < mesh.size(); ++p)
        if (mesh.owns(p)) sums.push_back(sumPatch(mesh, p));
    return sums;
}

WorkerReply worker(Job job) {
    auto &owner = slot.get(job.key);
    auto &mesh = owner.mesh;
    if (job.phase == Phase::pulse || job.phase == Phase::dark) {
        if (owner.sealed || owner.first) throw std::logic_error("Unexpected pulse initialization");
        for (std::size_t p = 0; p < mesh.size(); ++p) {
            if (!mesh.owns(p)) continue;
            auto const &box = mesh.region(p).box;
            auto &cells = mesh.state(p);
            if (job.phase == Phase::dark)
                std::ranges::fill(cells, Moment({0., 0., 0., darkEnergyFloor}));
            else
                forEach(box, [&](Point x) { cells[box.flatten(x)] = coupling::pulse(x, mesh.baseWidth()); });
        }
        owner.patch = mesh.size();
        seal(job.key);
        return {};
    }
    if (!owner.sealed) throw std::logic_error("Incomplete M1 owner");
    if (job.phase == Phase::tag)
        return {{}, tags(mesh, owner.block, job.threshold)};

    auto change = slot.prepare(job.key, job.next);
    std::exception_ptr failure;
    try {
        auto &config = *job.setup;
        auto layout = unpackLayout<3>(config.topology, config.levels);
        change.candidate = std::make_unique<Owner>(config.width, config.levels, config.mode,
            config.block, std::move(layout), config.subcycle);
        auto &next = *change.candidate;
        auto const count = next.stats.cells;
        next.stats = owner.stats;
        next.stats.cells = count;
        next.stats.haloBytes += mesh.payloadBytes();
        next.stats.packets += mesh.packets();
        Remap(job.key, mesh, next.stats).fill(next.mesh);
        next.patch = next.mesh.size();
        next.sealed = true;
    } catch (...) {
        failure = std::current_exception();
    }
    // The old slot also serves pull requests from slower peers. The
    // collective is after the last reply, including on a local veto.
    if (!commitOwners(!failure, change)) {
        if (failure) std::rethrow_exception(failure);
        throw std::runtime_error("M1 remap rejected on another owner");
    }
    return {};
}

}    // namespace amr::distributed::light

HPX_PLAIN_ACTION(amr::distributed::light::patchSums, sumAmrLight_action);
HPX_PLAIN_ACTION(amr::distributed::light::worker, evolveAmrLight_action);

namespace amr::distributed {

namespace light {

auto dispatch(Job job) {
    return execute<evolveAmrLight_action>(std::vector<Job>(sites(), job), worker);
}

}    // namespace light

LightStats lightStats(MeshToken key) {
    auto const &mesh = lightMesh(key);
    auto stats = light::slot.get(key).stats;
    stats.haloBytes += mesh.payloadBytes();
    stats.packets += mesh.packets();
    return stats;
}

double advanceLight(MeshToken key, double remaining, TimeStepping method, double ratio,
    double elapsed) {
    auto &mesh = lightMesh(key);
    auto const step = mesh.advance(remaining, method, 0., ratio, false, light::checkMoment, elapsed, 1.);
    auto &owner = light::slot.get(key);
    owner.stats.updates += method == TimeStepping::subcycle ? owner.subcycled : owner.stats.cells;
    return step;
}

std::size_t ResidentLight::cells() const {
    std::size_t count = 0;
    for (std::size_t p = 0; p < size(); ++p) count += region(p).box.volume();
    return count;
}

void ResidentLight::initialize(Layout const *darkLayout) {
    if (darkLayout) beginLightRead(*darkLayout);
    else beginLightRead(makeLayout<3>(width_, {}, mode_, block_));
    std::exception_ptr error;
    try {
        light::dispatch({darkLayout ? light::Phase::dark : light::Phase::pulse, token_});
        patch_ = size();
        ready_ = true;
    } catch (...) {
        error = std::current_exception();
    }
    if (error) {
        cancelLightRead();
        std::rethrow_exception(error);
    }
}

bool ResidentLight::adapt(double threshold) {
    auto const &old = lightMesh(key());
    if (!levels_) return false;
    if (!(threshold > 0 && std::isfinite(threshold)))
        throw std::invalid_argument("Invalid radiation refinement criterion");
    std::vector<std::vector<PointD<3>>> tags(levels_);
    for (auto const &reply : light::dispatch({light::Phase::tag, token_, threshold})) {
        for (auto const code : reply.values) {
            auto tile = std::uint64_t(code);
            PointD<3> x;
            for (int d = 2; d >= 0; --d) {
                x[d] = block_ * int(tile & 32767);
                tile >>= 15;
            }
            tags.at(tile).push_back(x);
        }
    }
    auto const layout = makeLayout<3>(width_, std::move(tags), mode_, block_);
    if (std::ranges::equal(layout, old.layout(), [](auto const &a, auto const &b) {
            return a.level == b.level && a.box == b.box;
        })) return false;
    regrid(layout);
    return true;
}

void ResidentLight::regrid(Layout const &layout) {
    auto const next = nextMeshToken();
    auto setup = std::make_shared<light::Setup>(width_, levels_, block_, mode_, subcycle_, layout);
    light::dispatch({light::Phase::change, token_, 0., next, std::move(setup)});
    token_ = next;
}

void ResidentLight::addTotals(std::array<double, 5> &sum, double ratio, double c) const {
    auto const &mesh = lightMesh(key());
    std::vector<hpx::shared_future<std::vector<light::Sums>>> sums(sites());
    std::vector<std::size_t> cursor(sums.size());
    for (std::size_t p = 0; p < mesh.size(); ++p) {
        auto const peer = mesh.owner(p);
        if (peer && !sums[peer].valid())
            sums[peer] = hpx::async<sumAmrLight_action>(workerTargets()[peer], token_).share();
    }
    // Drain all reads before a failure can release the resident mesh.
    for (auto const &reply : sums)
        if (reply.valid()) reply.wait();
    for (std::size_t p = 0; p < mesh.size(); ++p) {
        auto const peer = mesh.owner(p);
        auto const patch = peer ? sums[peer].get().at(cursor[peer]++) : light::sumPatch(mesh, p);
        double const h = 1. / (width_ * refinementPower(mesh.region(p).level));
        double const weight = ratio * h * h * h;
        for (std::size_t f = 0; f < fields; ++f)
            sum[f == 3 ? 4 : f] += weight * patch[f] / (f == 3 ? 1 : c);
    }
    for (std::size_t i = 1; i < sums.size(); ++i)
        if (sums[i].valid() && cursor[i] != sums[i].get().size())
            throw std::runtime_error("M1 totals length");
}

}    // namespace amr::distributed
