#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <fstream>
#include <limits>
#include <memory>
#include <stdexcept>
#include <string>
#include <string_view>
#include <type_traits>
#include <utility>
#include <vector>

#include <boost/crc.hpp>

#include "mcfld/checkpoint.hpp"
#ifdef OCTOII_MCFLD_CUDA
#include "mcfld/cuda_transport.hpp"
#endif
#include "mcfld/radiation_frame.hpp"
#include "pending_output.hpp"

namespace mcfld {
namespace {

using Word = std::uint64_t;
constexpr Word magic = 0x01444c46434d4949ULL; // IIMCFLD, version 1
static_assert(std::endian::native == std::endian::little &&
    sizeof(double) == sizeof(Word) && std::numeric_limits<double>::is_iec559);

void require(bool valid, char const *message) {
    if (!valid) throw std::runtime_error(std::string("MCFLD checkpoint: ") + message);
}

template<class T>
Word encode(T const &x) {
    if constexpr (std::is_integral_v<T>) return Word(x);
    else if constexpr (std::is_same_v<T, double>) return std::bit_cast<Word>(x);
    else return encode(x.value());
}

template<class T>
void decode(T &x, Word word) {
    if constexpr (std::is_integral_v<T>) {
        require(word <= Word(std::numeric_limits<T>::max()), "integer out of range");
        x = static_cast<T>(word);
    } else {
        // Reject signalling NaNs as integer bits before any FP operation.
        require(((word >> 52) & 0x7ff) != 0x7ff, "nonfinite scalar");
        if constexpr (std::is_same_v<T, double>) x = std::bit_cast<double>(word);
        else x = make<T>(std::bit_cast<double>(word));
    }
}

// Fixed widths and no object padding. Stream one row at a time, including
// the census in native order. A stored leaf index is independent of rank.
template<bool reading>
struct Archive {
    std::conditional_t<reading, std::ifstream, std::ofstream> file;
    boost::crc_32_type crc;

    Archive() { file.exceptions(std::ios::badbit | std::ios::failbit); }

    void row(auto &...values) {
        std::array<Word, sizeof...(values)> data;
        if constexpr (reading) {
            file.read(reinterpret_cast<char *>(data.data()), sizeof(data));
            size_t i = 0;
            (decode(values, data[i++]), ...);
        } else {
            data = {encode(values)...};
            file.write(reinterpret_cast<char const *>(data.data()), sizeof(data));
        }
        crc.process_bytes(data.data(), sizeof(data));
    }

    void finish() {
        std::uint32_t checksum = crc.checksum();
        if constexpr (reading) {
            std::uint32_t stored;
            file.read(reinterpret_cast<char *>(&stored), sizeof(stored));
            require(checksum == stored, "checksum mismatch");
            require(file.peek() == std::char_traits<char>::eof(), "trailing data");
        } else {
            file.write(reinterpret_cast<char const *>(&checksum), sizeof(checksum));
        }
        file.close();
    }
};

// The solver configuration is an admission check, not a request to change
// physics at restart. Backend, partition and memory ceilings are local.
// As in AMReX's restart tutorial, restore the mesh before assigning owners.
// https://amrex-codes.github.io/amrex/tutorials_html/GuidedTutorials.html
template<bool reading>
void controls(Archive<reading> &io, Config const &c, CheckpointClock const &clock) {
    constexpr std::array<std::string_view, 6> problems{
        "interface", "sphere", "equilibrium", "diffusion", "streaming", "sod"};
    auto const problem = std::ranges::find(problems, c.problem);
    require(problem != problems.end() && clock.regridInterval >= 0, "invalid controls");
    std::array expected{magic, Word(problem - problems.begin()), Word(c.nx), Word(c.ny), Word(c.nz),
        encode(c.length), encode(c.gamma), encode(c.cv), encode(c.lightSpeed),
        encode(c.radiationConstant), Word(c.materialOpacity.model),
        encode(c.materialOpacity.kramersCoefficient), encode(c.materialOpacity.scattering),
        encode(c.sphereDensity), encode(c.sphereExteriorDensity), encode(c.sphereTemperature),
        encode(c.sphereLuminosity), encode(c.initialVelocity[0]), encode(c.initialVelocity[1]),
        encode(c.initialVelocity[2]), encode(c.cfl), encode(c.diffusionThreshold),
        encode(c.linearTolerance), Word(c.linearIterations), encode(c.couplingTolerance),
        Word(c.couplingIterations), Word(c.packetsPerCell), Word(c.seed), Word(c.boundary),
        Word(c.mode), Word(c.amrLevels), Word(c.subcycle), encode(c.amrThreshold),
        // Bit zero preserves the original whole/cut flag in existing checkpoints.
        Word(c.subcellInterface) | (Word(c.p1Interface) << 1), encode(c.subcellMinStreamingFraction),
        encode(c.interfaceTailFraction), Word(c.hydro), Word(clock.regridInterval),
        Word(clock.regridByFineStep)};
    for (auto const key : expected) {
        auto word = key;
        io.row(word);
        require(word == key, "wrong version, configuration or regrid schedule");
    }
}

void history(auto &io, auto &clock, auto &d) {
    io.row(clock.time, clock.initial, clock.steps, clock.regrids, clock.ticks, clock.replays,
        clock.retries, clock.origin, clock.residual);
    io.row(d.escapedRadiation, d.escapedGas, d.injectedRadiation, d.externalWork,
        d.interfaceFallbackCells, d.cutCellRegularizations, d.interfaceUnderflowTerminations,
        d.interfaceAnalogTailEncounters, d.interfaceAnalogTailConversions,
        d.censusRecoilCorrections, d.mcToDiffusion, d.diffusionToMc, d.crossings,
        d.linearIterations, d.linearResidual, d.couplingIterations, d.radiationSubsteps,
        d.hydroLeafSteps, d.diffusionLeafSteps, d.migrations, d.diffusionGhostValues,
        d.diffusionGhostReads, d.radiationRetries, d.stiffRadiationSteps);
}

void checkHistory(CheckpointClock const &clock, Diagnostics const &d) {
    require(clock.steps <= clock.ticks && clock.ticks < std::numeric_limits<Word>::max() / 7 &&
        clock.regrids <= clock.steps && clock.origin <= clock.steps &&
        clock.replays >= clock.ticks && clock.regridInterval >= 0 &&
        clock.time >= Time{} && isfinite(clock.time) && (clock.time == Time{}) == !clock.steps &&
        clock.initial > Energy{} && isfinite(clock.initial) &&
        std::isfinite(clock.residual) && clock.residual >= d.linearResidual &&
        d.linearResidual >= 0. && d.linearIterations >= 0 && d.radiationRetries >= 0 &&
        d.radiationSubsteps >= 0 && (d.radiationSubsteps == 0) == !clock.steps &&
        d.couplingIterations >= d.radiationSubsteps &&
        size_t(d.radiationSubsteps) <= clock.ticks &&
        size_t(d.couplingIterations) <= clock.replays &&
        size_t(d.radiationRetries) <= clock.retries, "invalid clock or solver history");
    require(isfinite(d.escapedRadiation) && isfinite(d.escapedGas) &&
        isfinite(d.injectedRadiation) && d.injectedRadiation >= Energy{} &&
        isfinite(d.externalWork) && isfinite(d.mcToDiffusion) && isfinite(d.diffusionToMc) &&
        d.interfaceAnalogTailConversions <= d.interfaceAnalogTailEncounters,
        "invalid cumulative diagnostics");
    for (auto value : {clock.replays, clock.retries, d.interfaceFallbackCells,
             d.cutCellRegularizations, d.interfaceUnderflowTerminations,
             d.interfaceAnalogTailEncounters, d.interfaceAnalogTailConversions,
             d.censusRecoilCorrections, d.crossings, d.hydroLeafSteps, d.diffusionLeafSteps,
             d.migrations, d.diffusionGhostValues, d.diffusionGhostReads, d.stiffRadiationSteps})
        require(value != std::numeric_limits<size_t>::max(), "exhausted counter");
}

void checkCounts(Config const &c, size_t cells, size_t packets) {
    auto const roots = size_t(c.nx) * c.ny * c.nz;
    require(c.amrLevels ? cells >= roots && cells <= c.maxCells : cells == roots,
        "wrong grid size or leaf limit exceeded");
    require(packets <= c.maxPackets, "packet limit exceeded");
}

void checkSize(std::ifstream &file, Config const &c, size_t cells, size_t packets) {
    auto const start = file.tellg();
    file.seekg(0, std::ios::end);
    auto const length = file.tellg() - start;
    file.seekg(start);
    // Header counts cannot request allocations unsupported by the file.
    Word const words = 11 + (c.amrLevels ? 1 : 0) + (c.subcellInterface ? 11 : 0) +
        (usesMaterialOpacity(c) ? 8 : 0);
    Word const base = sizeof(std::uint32_t) + cells * words * sizeof(Word);
    constexpr Word ray = 10 * sizeof(Word);
    require(length >= 0 && Word(length) >= base && (Word(length) - base) / ray == packets &&
        (Word(length) - base) % ray == 0, "wrong payload size");
}

Word key(Leaf const &leaf) {
    return Word(leaf.level) << 48 | Word(leaf.index[2]) << 32 |
        Word(leaf.index[1]) << 16 | Word(leaf.index[0]);
}

std::shared_ptr<LeafMesh const> readMesh(Archive<true> &io, Config const &c, size_t count) {
    if (!c.amrLevels) return {};
    std::vector<Leaf> leaves(count);
    for (auto &leaf : leaves) {
        Word value;
        io.row(value);
        for (int axis = 0; axis < 3; ++axis) {
            leaf.index[axis] = int(value & 0xffff);
            value >>= 16;
        }
        require(value <= Word(c.amrLevels), "invalid leaf level");
        leaf.level = int(value);
    }
    // Disallow balancing that would change stored leaf and packet indices.
    return LeafMesh::build(c.nx, c.boundary == Boundary::periodic, std::move(leaves), count);
}

void fields(auto &io, auto &g, Config const &c) {
    bool const material = usesMaterialOpacity(c);
    for (size_t i = 0; i < g.size(); ++i) {
        auto &u = g.gas[i];
        io.row(u.density, u.momentum[0], u.momentum[1], u.momentum[2], u.energy, u.thermalEnergy,
            g.radiation[i], g.radiationLab[i], g.kappaAbsorption[i], g.kappaScattering[i],
            g.diffusion[i]);
        if (c.subcellInterface) {
            auto &r = g.diffusionRegion[i];
            auto &n = r.plane.normal;
            io.row(g.radiationStreaming[i], r.fraction, r.cut, r.regularizedStreamingFraction,
                n[0], n[1], n[2], r.plane.offset, r.centroid[0], r.centroid[1], r.centroid[2]);
        }
        // A remap can change material by recoil after the P1 fields were
        // frozen. Reconstructing them here would not be an exact restart.
        if (material) {
            auto &a = g.absorptionExtinction[i];
            auto &s = g.scatteringExtinction[i];
            io.row(a.mean, a.slope[0], a.slope[1], a.slope[2],
                s.mean, s.slope[0], s.slope[1], s.slope[2]);
        }
    }
}

void census(auto &io, auto &packets) {
    for (auto &p : packets)
        io.row(p.position[0], p.position[1], p.position[2], p.direction[0], p.direction[1],
            p.direction[2], p.energy, p.cell, p.remaining, p.randomState);
}

void checkStorage(Grid const &g, Config const &c) {
    size_t const n = g.size(), cuts = c.subcellInterface ? n : 0;
    size_t const opacity = usesMaterialOpacity(c) ? n : 0;
    require(g.radiation.size() == n && g.radiationLab.size() == n &&
        g.kappaAbsorption.size() == n && g.kappaScattering.size() == n &&
        g.diffusion.size() == n && g.diffusionRegion.size() == cuts &&
        g.radiationStreaming.size() == cuts && g.absorptionExtinction.size() == opacity &&
        g.scatteringExtinction.size() == opacity &&
        (!g.mesh || g.mesh->compatible(c.nx, c.boundary == Boundary::periodic, c.amrLevels)),
        "inconsistent grid storage");
}

void checkRegion(Grid const &g, size_t cell) {
    auto const &r = g.diffusionRegion[cell];
    require(r.cut == (r.fraction > 0. && r.fraction < 1.) &&
        r.regularizedStreamingFraction >= 0. && r.regularizedStreamingFraction <= 1.e-3 &&
        (!r.regularizedStreamingFraction || r.fraction == 1.) &&
        isfinite(r.plane.offset) &&
        std::abs(radiation_frame::dot(r.plane.normal, r.plane.normal) - 1.) <= 1.e-12 &&
        std::ranges::all_of(r.centroid, [](auto x) { return isfinite(x); }),
        "invalid cut geometry");
    if (!r.cut) return;
    // Classification precedes the step. The saved plane need not match a
    // reconstruction from the material at the *end* of that step.
    auto const fragment = diffusionPolyhedron(g, cell);
    double const fraction = cut_cell::volume(fragment) / g.cellVolume(cell);
    require(fraction > 0. && std::abs(fraction - r.fraction) <= 1.e-11 &&
        cut_cell::centroid(fragment) == r.centroid, "inconsistent cut geometry");
}

void checkFields(Grid const &g, Config const &c, Diagnostics const &d, CheckpointClock const &clock) {
    validateState(g, c);
    for (size_t i = 0; i < g.size(); ++i) {
        require(g.diffusion[i] <= 1 && g.radiationLab[i] >= EnergyDensity{} &&
            isfinite(g.radiationLab[i]), "invalid representation or lab density");
        if (c.subcellInterface) checkRegion(g, i);
    }
    auto const valid = [](ExtinctionPolynomial const &p) {
        return p.mean >= Extinction{} && isfinite(p.mean) &&
            std::ranges::all_of(p.slope, [](auto x) { return isfinite(x); });
    };
    require(std::ranges::all_of(g.absorptionExtinction, valid) &&
        std::ranges::all_of(g.scatteringExtinction, valid), "invalid extinction field");
    Energy const supplied = clock.initial + d.injectedRadiation;
    Energy const accounted = totalEnergy(g) + d.escapedGas + d.escapedRadiation + d.externalWork;
    require(isfinite(supplied) && isfinite(accounted) &&
        abs(accounted - supplied) <= 1.e-8 * supplied, "energy budget mismatch");
}

void checkPackets(Grid const &g, std::vector<Packet> const &packets) {
    for (auto const &p : packets) {
        require(p.cell < g.size() && p.remaining == Time{} && p.energy > Energy{} &&
            isfinite(p.energy) &&
            std::abs(radiation_frame::dot(p.direction, p.direction) - 1.) <= 1.e-10 &&
            diffusionFraction(g, p.cell) < 1., "invalid packet state");
        auto const width = g.spacing(p.cell);
        auto const center = g.center(p.cell);
        if (!g.diffusionRegion.empty() && g.diffusionRegion[p.cell].cut) {
            auto const &plane = g.diffusionRegion[p.cell].plane;
            auto scale = abs(plane.offset) + std::ranges::max(width);
            for (int axis = 0; axis < 3; ++axis)
                scale += abs(plane.normal[axis] * p.position[axis]);
            require(plane.signedDistance(p.position) <=
                64. * std::numeric_limits<double>::epsilon() * scale,
                "packet inside diffusion fragment");
        }
        for (int axis = 0; axis < 3; ++axis) {
            auto const tolerance = 64. * std::numeric_limits<double>::epsilon() *
                (abs(center[axis]) + width[axis]);
            require(abs(p.position[axis] - center[axis]) <= .5 * width[axis] + tolerance,
                "packet outside its leaf");
        }
    }
}

// A digest allows an independent census reconstruction without a second
// pair of field arrays. The transport update is ordered by packet index.
std::uint32_t moments(Grid const &g) {
    boost::crc_32_type crc;
    auto const &streaming = g.diffusionRegion.empty() ? g.radiation : g.radiationStreaming;
    for (size_t i = 0; i < g.size(); ++i) {
        std::array const row{streaming[i].value(), g.radiationLab[i].value()};
        crc.process_bytes(row.data(), sizeof(row));
    }
    return crc.checksum();
}

} // namespace

void Checkpoint::save(std::string const &path, Grid const &grid, Radiation const &radiation,
    Diagnostics const &diagnostics, CheckpointClock const &clock) {
    auto const &c = radiation.config_;
    auto const cells = grid.size(), count = radiation.packets_.size();
    radiation.checkGrid(grid);
    require(radiation.frameVelocity_.size() == cells && radiation.step_ == clock.ticks,
        "uninitialized solver or mismatched tick count");
    checkHistory(clock, diagnostics);
    checkCounts(c, cells, count);
    checkStorage(grid, c);
    checkFields(grid, c, diagnostics, clock);
    checkPackets(grid, radiation.packets_);

    output_detail::PendingOutput pending(path + ".tmp");
    Archive<false> io;
    io.file.open(pending.path, std::ios::binary | std::ios::noreplace);
    pending.owned = true;
    controls(io, c, clock);
    history(io, clock, diagnostics);
    io.row(cells, count);
    if (grid.mesh) {
        for (auto const &leaf : grid.mesh->leaves) {
            auto const value = key(leaf);
            io.row(value);
        }
    }
    fields(io, grid, c);
    census(io, radiation.packets_);
    io.finish();
    pending.publish(path);
}

void Checkpoint::load(std::string const &path, Grid &grid, Radiation &radiation,
    Diagnostics &diagnostics, CheckpointClock &clock) {
    auto const &c = radiation.config_;
#ifdef OCTOII_MCFLD_CUDA
    if (c.cuda && !cudaTransportAvailable())
        throw std::runtime_error("MCFLD CUDA backend requested but no usable device is available");
#endif
    Archive<true> io;
    try {
        io.file.open(path, std::ios::binary);
    } catch (std::ios_base::failure const&) {
        throw std::runtime_error("Cannot open MCFLD checkpoint " + path);
    }
    controls(io, c, clock);
    auto restored = clock;
    Diagnostics tally;
    history(io, restored, tally);
    size_t cells, count;
    io.row(cells, count);
    checkCounts(c, cells, count);
    checkSize(io.file, c, cells, count);

    Grid next(c, readMesh(io, c, cells));
    require(next.size() == cells, "unbalanced grid");
    if (usesMaterialOpacity(c)) {
        next.absorptionExtinction.resize(cells);
        next.scatteringExtinction.resize(cells);
    }
    fields(io, next, c);
    Radiation solver(c);
    solver.packets_.resize(count);
    census(io, solver.packets_);
    io.finish();

    checkHistory(restored, tally);
    checkFields(next, c, tally, restored);
    checkPackets(next, solver.packets_);
    solver.step_ = restored.ticks;
    solver.frameVelocity_.reserve(cells);
    for (auto const &gas : next.gas) {
        auto const velocity = radiation_frame::velocity(gas);
        radiation_frame::lorentzFactor(velocity, c.lightSpeed);
        solver.frameVelocity_.push_back(velocity);
    }
    solver.updateSource(next);
    auto const saved = moments(next);
    solver.updateCensus(next);
    require(saved == moments(next), "packet census does not match radiation fields");

    grid = std::move(next);
    radiation = std::move(solver);
    diagnostics = tally;
    clock = restored;
}

} // namespace mcfld
