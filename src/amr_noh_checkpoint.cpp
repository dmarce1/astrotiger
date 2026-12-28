#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <limits>
#include <optional>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <utility>
#include <vector>

#include <H5Cpp.h>

#include "amr_noh_mesh.hpp"
#include "checkpoint_dataset.hpp"
#include "pending_output.hpp"

namespace amr::noh {
namespace {

using Buffer = std::vector<double>;
using Packets = std::vector<Buffer>;
constexpr hsize_t fields = State::fieldCount();
static_assert(Air::fieldCount() == fields);
constexpr hsize_t batchSize = 256;
using Row = std::array<int, 3>;

void require(bool valid, char const* message) {
    if (!valid) throw std::runtime_error(std::string("1D FV checkpoint ") + message);
}

// Never strand peers after a failed root-only HDF5 operation. In particular,
// do not suspend an HPX thread in a catch block.
void console(auto const& work) {
    std::string error;
    if (distributed::rank() == 0) {
        try {
            work();
        } catch (H5::Exception const& e) {
            error = "HDF5: " + e.getDetailMsg();
        } catch (std::exception const& e) {
            error = std::string("1D FV checkpoint: ") + e.what();
        } catch (...) {
            error = "Unknown 1D FV checkpoint error";
        }
    }
    if (distributed::maximum({double(!error.empty()), 0, 0, 0})[0])
        throw std::runtime_error(error.empty() ? "1D FV checkpoint failed on console" : error);
}

template <bool writing>
void metadata(H5::H5File& file, Problem problem, int width, int order, History& h,
    auto& layout, double finalTime) {
    auto const& a = getOptions().amr;
    auto const& dual = getOptions().hydro.dualEnergy;
    auto const scalar = [&](char const* key, auto& value, H5::PredType const& type) {
        if constexpr (writing) {
            file.createAttribute(key, type, H5::DataSpace(H5S_SCALAR)).write(type, &value);
        } else {
            auto attr = file.openAttribute(key);
            require(attr.getSpace().getSimpleExtentType() == H5S_SCALAR && attr.getDataType() == type, key);
            attr.read(type, &value);
        }
    };
    bool const wall = problem == Problem::wall;
    auto const match = [&](char const* key, auto expected) {
        auto value = expected;
        scalar(key, value, std::is_same_v<decltype(value), int> ?
            H5::PredType::NATIVE_INT : H5::PredType::NATIVE_DOUBLE);
        if (value != expected) {
            throw std::runtime_error(std::string(wall ? "Noh" : problem == Problem::leblanc ?
                "LeBlanc" : name(problem)) + " checkpoint " + key);
        }
    };
    std::string const tag = std::string("octoII_") + name(problem) + "_fv";
    char const* const format = tag.c_str();
    if constexpr (!writing) require(file.attrExists(format), "problem mismatch");
    match(format, 1);
    match("physical_axes_mask", acoustic(problem) ? 0 : 1);
    match("width", width);
    match("order", order);
    match("octree", int(a.layout == "octree"));
    match("levels", a.levels);
    match("ratio", a.ratio);
    match("block_size", a.blockSize);
    match("regrid_interval", a.regridInterval);
    match("threshold", a.threshold);
    match("gamma", air(problem) ? Air::kGamma : State::kGamma);
    if (wall) {
        match("inflow_pressure", problems::kNohPressure);
    } else if (acoustic(problem)) {
        match("length", 1.);
        match("wave_amplitude", waveAmplitude);
        match("wave_drift", problem == Problem::standing ? -1. : 0.);
        match("wave_family", problem == Problem::left ? -1 : 1);
    } else if (air(problem)) {
        match("length", length(problem));
        match("origin", problem == Problem::shu ? -5. : 0.);
    } else {
        match("length", 9.);
        match("discontinuity", 3.);
    }
    match("pressure_switch", dual.pressureSwitch);
    match("update_switch", dual.updateSwitch);
    scalar("cycle", h.cycle, H5::PredType::NATIVE_INT);
    scalar("time", h.time, H5::PredType::NATIVE_DOUBLE);
    require(h.cycle >= 0 && std::isfinite(h.time) && h.time >= 0 && h.time <= finalTime &&
        (h.cycle == 0) == (h.time == 0) &&
        (h.time == finalTime || h.cycle < std::numeric_limits<int>::max()), "step or final time");
    auto const counter = [&](char const* key, std::uint64_t& n) {
        scalar(key, n, H5::PredType::NATIVE_UINT64);
        // Exact in the HPX metadata packet, even for 2^31 steps at width 32768.
        require(n < (std::uint64_t{1} << 53), key);
    };
    counter("samples", h.samples);
    counter("tau_uses", h.tauUses);
    counter("updates", h.updates);
    counter("retries", h.retries);
    counter("regrids", h.regrids);
    counter("refined", h.refined);
    counter("coarsened", h.coarsened);
    counter("migrated", h.migrated);
    require(h.tauUses <= h.samples && h.regrids <= std::uint64_t(h.cycle), "history");
    auto const dataset = [&](char const* key, auto* data, H5::PredType const& type,
                             hsize_t rows, hsize_t columns) {
        hsize_t const shape[] = {rows, columns};
        H5::DataSpace const space(2, shape);
        if constexpr (writing) {
            file.createDataSet(key, type, space).write(data, type);
        } else {
            auto const ds = file.openDataSet(key);
            checkpoint::requireDataset(ds, space, type, key, file.getFileName());
            ds.read(data, type);
        }
    };
    dataset(wall ? "wall" : "left_flux", h.wall.data(), H5::PredType::NATIVE_DOUBLE, 1, 4);
    dataset(wall ? "inlet" : "right_flux", h.inlet.data(), H5::PredType::NATIVE_DOUBLE, 1, 4);
    for (int k = 0; k < 4; ++k)
        require(std::isfinite(h.wall[k]) && std::isfinite(h.inlet[k]), "boundary integral");
    require(h.wall[1] == 0 && h.inlet[1] == 0, "transverse momentum flux");
    if (wall) {
        require(h.wall[2] == 0 && h.wall[3] == 0, "wall leakage");
    } else {
        if (acoustic(problem))
            require(h.wall == Integral{} && h.inlet == Integral{}, "periodic boundary flux");
        if (problem == Problem::blasts) {
            require(h.wall[2] == 0 && h.wall[3] == 0 && h.inlet[2] == 0 && h.inlet[3] == 0,
                "blast wall leakage");
        }
        require(h.samples == order * h.updates && h.updates >= std::uint64_t(width) * h.cycle &&
            h.updates <= std::uint64_t(width) * refinementPower(a.levels) * h.cycle, "update history");
    }

    int count = int(layout.size());
    scalar("patch_count", count, H5::PredType::NATIVE_INT);
    require(count > 0 && count <= width * refinementPower(a.levels) / a.blockSize, "patch count");
    std::vector<Row> rows(count);
    if constexpr (writing) {
        for (int p = 0; p < count; ++p) {
            auto const& [l, b] = layout[p];
            rows[p] = {l, b.lowerBound(0), b.upperBound(0)};
        }
    }
    dataset("patches", rows.data(), H5::PredType::NATIVE_INT, count, 3);
    if constexpr (!writing) {
        layout.reserve(count);
        for (auto const& [l, lo, hi] : rows) {
            require(l >= 0 && l <= a.levels && lo >= 0 && hi > lo &&
                hi <= width * refinementPower(l) && lo % a.blockSize == 0 && hi % a.blockSize == 0 &&
                (a.layout != "octree" || hi - lo == a.blockSize), "patch bounds");
            layout.push_back({l, Region<1>(lo, hi)});
        }
    }
}

// Broadcast only the hierarchy and accepted-step history. Never deserialize
// locality indices or restart a checkpoint in the middle of an RK stage.
void share(Layout& layout, History& h) {
    if (distributed::sites() == 1) return;
    Packets packets(distributed::sites());
    if (distributed::rank() == 0) {
        Buffer data{double(h.cycle), h.time, double(h.samples), double(h.tauUses), double(h.updates),
            double(h.retries), double(h.regrids), double(h.refined), double(h.coarsened), double(h.migrated)};
        data.reserve(18 + 3 * layout.size());
        data.insert(data.end(), h.wall.begin(), h.wall.end());
        data.insert(data.end(), h.inlet.begin(), h.inlet.end());
        for (auto const& [l, box] : layout) {
            data.push_back(l);
            data.push_back(box.lowerBound(0));
            data.push_back(box.upperBound(0));
        }
        for (std::size_t site = 1; site < packets.size(); ++site) packets[site] = data;
    }
    auto const received = distributed::exchange(std::move(packets));
    if (distributed::rank() != 0) {
        auto const& data = received[0];
        h.cycle = data.at(0);
        h.time = data.at(1);
        h.samples = data.at(2);
        h.tauUses = data.at(3);
        h.updates = data.at(4);
        h.retries = data.at(5);
        h.regrids = data.at(6);
        h.refined = data.at(7);
        h.coarsened = data.at(8);
        h.migrated = data.at(9);
        for (int k = 0; k < 4; ++k) {
            h.wall[k] = data.at(10 + k);
            h.inlet[k] = data.at(14 + k);
        }
        layout.reserve((data.size() - 18) / 3);
        for (std::size_t i = 18; i < data.size(); i += 3)
            layout.push_back({int(data[i]), Region<1>(int(data.at(i + 1)), int(data.at(i + 2)))});
    }
}

bool physical(auto const& u) {
    if (!std::ranges::all_of(u, [](double x) { return std::isfinite(x); }) ||
        !u.sanityCheck() || u[1] != 0) return false;
    double const p = u.getPressure();
    return p > 0 && std::isfinite(p);
}

// Stream the same patch-major runs in either direction. A run may end in
// the middle of a patch. Only the console needs staging storage for a block.
template <bool writing>
void transfer(std::optional<H5::H5File>& file, auto& mesh) {
    hsize_t cells = 0;
    for (auto const& patch : mesh.layout) cells += patch.box.volume();
    std::optional<H5::DataSet> dataset;
    auto const& type = H5::PredType::NATIVE_DOUBLE;
    Buffer block;
    console([&] {
        hsize_t const dims[] = {cells, fields};
        H5::DataSpace const space(2, dims);
        if constexpr (writing) {
            dataset.emplace(file->createDataSet("cells", type, space));
        } else {
            dataset.emplace(file->openDataSet("cells"));
            checkpoint::requireDataset(*dataset, space, type, "cells", file->getFileName());
        }
        block.resize(std::min(batchSize, cells) * fields);
    });
    std::size_t patch = 0, within = 0;
    bool invalid = false;
    for (hsize_t offset = 0; offset < cells; offset += batchSize) {
        hsize_t const count = std::min(batchSize, cells - offset);
        auto const disk = [&] {
            hsize_t const first[] = {offset, 0}, size[] = {count, fields};
            auto space = dataset->getSpace();
            space.selectHyperslab(H5S_SELECT_SET, size, first);
            H5::DataSpace const mem(2, size);
            if constexpr (writing) dataset->write(block.data(), type, mem, space);
            else dataset->read(block.data(), type, mem, space);
        };
        if constexpr (!writing) console(disk);
        auto const start = patch, index = within;
        auto const visit = [&](auto const& process) {
            patch = start;
            within = index;
            for (hsize_t i = 0; i < count; ++i) {
                process(mesh.part.owner(patch), i * fields);
                if (++within == std::size_t(mesh.layout[patch].box.volume())) {
                    ++patch;
                    within = 0;
                }
            }
        };
        Packets packets(distributed::sites());
        visit([&](std::size_t owner, hsize_t k) {
            if constexpr (writing) {
                if (mesh.part.owns(patch)) {
                    auto const& u = mesh.cells[patch][within];
                    invalid |= !physical(u);
                    packets[0].insert(packets[0].end(), u.begin(), u.end());
                }
            } else if (file) {
                auto& dst = packets[owner];
                dst.insert(dst.end(), block.begin() + k, block.begin() + k + fields);
            }
        });
        auto const received = distributed::exchange(std::move(packets));
        std::vector<std::size_t> pos(received.size());
        visit([&](std::size_t owner, hsize_t k) {
            if constexpr (writing) {
                if (file)
                    for (hsize_t f = 0; f < fields; ++f)
                        block[k + f] = received[owner].at(pos[owner]++);
            } else if (mesh.part.owns(patch)) {
                auto& u = mesh.cells[patch][within];
                for (auto& v : u) v = received[0].at(pos[0]++);
                invalid |= !physical(u);
            }
        });
        if constexpr (writing) console(disk);
    }
    require(!distributed::maximum({double(invalid), 0, 0, 0})[0], "invalid FV state");
    console([&] {
        dataset->close();
        file->close();
    });
}

void checkSetup(int width, int order) {
    auto const& a = getOptions().amr;
    require(width >= 4 && a.levels >= 0 && fitsHierarchy<1>(width, a.levels) &&
        a.blockSize >= 2 && a.blockSize % 2 == 0 && width % a.blockSize == 0 &&
        (order == 1 || order == 2) && (a.layout == "patch" || a.layout == "octree") &&
        !a.subcycle && !a.regridByFineStep, "incompatible settings");
}

}    // namespace

template <class Gas>
void writeCheckpoint(LineMesh<Gas> const& mesh, History const& history, int order, std::string const& path) {
    checkSetup(mesh.width, order);
    output_detail::PendingOutput pending(path + ".tmp");
    std::optional<H5::H5File> file;
    console([&] {
        file.emplace(pending.path, H5F_ACC_EXCL);
        pending.owned = true;
        History copy = history;
        metadata<true>(*file, mesh.problem, mesh.width, order, copy, mesh.layout, history.time);
    });
    transfer<true>(file, mesh);
    console([&] { pending.publish(path); });
}

template <class Gas>
LineMesh<Gas> readCheckpoint(int width, int order, std::string const& path, double finalTime, History& history,
    Problem problem) {
    checkSetup(width, order);
    require(std::isfinite(finalTime), "invalid final time");
    History restored;
    Layout layout;
    std::optional<H5::H5File> file;
    console([&] {
        file.emplace(path, H5F_ACC_RDONLY);
        metadata<false>(*file, problem, width, order, restored, layout, finalTime);
    });
    share(layout, restored);
    // The constructor validates the problem topology, coverage, overlap
    // and one-level balance on every site before allocating any field.
    LineMesh<Gas> mesh(width, std::move(layout), problem);
    transfer<false>(file, mesh);
    history = restored;
    return mesh;
}

template void writeCheckpoint(Mesh const&, History const&, int, std::string const&);
template void writeCheckpoint(AirMesh const&, History const&, int, std::string const&);
template Mesh readCheckpoint<State>(int, int, std::string const&, double, History&, Problem);
template AirMesh readCheckpoint<Air>(int, int, std::string const&, double, History&, Problem);

}    // namespace amr::noh
