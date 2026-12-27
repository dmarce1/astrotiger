#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <exception>
#include <memory>
#include <span>
#include <stdexcept>
#include <utility>
#include <vector>

#include <hpx/hpx.hpp>
#include <hpx/serialization/vector.hpp>

#include "amr_light.hpp"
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

    Owner(int width, int levels, LayoutMode mode, int block, Layout layout, bool subcycle)
      : mesh(width, levels, mode, block, std::move(layout), subcycle) {
        skipRemote();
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
        light::Setup job{width_, levels_, block_, mode_, subcycle_, {}};
        job.topology.reserve(7 * layout.size());
        for (auto const &[level, box] : layout) {
            job.topology.push_back(level);
            for (int d = 0; d < 3; ++d) {
                job.topology.push_back(box.lowerBound(d));
                job.topology.push_back(box.upperBound(d));
            }
        }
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
