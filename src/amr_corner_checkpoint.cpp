#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <optional>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include <H5Cpp.h>

#include "amr_checkpoint_words.hpp"
#include "amr_console.hpp"
#include "amr_corner_mesh.hpp"
#include "checkpoint_dataset.hpp"
#include "pending_output.hpp"

namespace amr::corner {
namespace {

using Buffer = std::vector<double>;
using Packets = std::vector<Buffer>;
using Rect = std::array<int, 5>;
constexpr hsize_t fields = State::fieldCount();
constexpr hsize_t capacity = 1024;

void require(bool ok, char const* reason) {
    if (!ok) throw std::runtime_error(std::string("Corner Noh checkpoint: ") + reason);
}

// Root-only file operations end in a vote even on HDF5 failure. HPX
// suspension must take place outside a C++ exception handler.
void console(auto const& operation) {
    std::string error;
    if (!distributed::rank()) {
        try {
            operation();
        } catch (H5::Exception const& e) {
            error = "HDF5: " + e.getDetailMsg();
        } catch (std::exception const& e) {
            error = std::string("Checkpoint: ") + e.what();
        } catch (...) {
            error = "Unknown corner Noh I/O error";
        }
    }
    if (distributed::maximum({double(!error.empty()), 0, 0, 0})[0])
        throw std::runtime_error(error.empty() ? "Corner Noh checkpoint failed on console" : error);
}

template <bool writing>
H5::DataSet dataset(H5::H5File& file, char const* name, H5::PredType const& type,
    hsize_t rows, hsize_t columns) {
    hsize_t const dims[] = {rows, columns};
    H5::DataSpace const shape(2, dims);
    if constexpr (writing) return file.createDataSet(name, type, shape);
    auto result = file.openDataSet(name);
    checkpoint::requireDataset(result, shape, type, name, file.getFileName());
    return result;
}

// Keep counts as integers on disk and preserve all 64 bits on restart.
struct Header {
    std::array<std::uint64_t, 9> counts{};
    std::array<double, 13> state{};

    static Header capture(History const& h) {
        Header header;
        header.counts = {std::uint64_t(h.cycle), h.samples, h.tauUses, h.updates, h.retries,
            h.regrids, h.refined, h.coarsened, h.migrated};
        header.state[0] = h.time;
        std::ranges::copy(h.initial, header.state.begin() + 1);
        std::ranges::copy(h.wall, header.state.begin() + 5);
        std::ranges::copy(h.inlet, header.state.begin() + 9);
        return header;
    }

    History restore(double end) const {
        require(std::ranges::all_of(state, [](double x) { return std::isfinite(x); }) &&
            state[0] >= 0 && state[0] <= end && (counts[0] == 0) == (state[0] == 0) &&
            counts[0] <= std::numeric_limits<int>::max() &&
            (state[0] == end || counts[0] < std::numeric_limits<int>::max()) &&
            counts[2] <= counts[1] && counts[5] <= counts[0], "step or history");
        History h;
        h.cycle = int(counts[0]);
        h.samples = counts[1];
        h.tauUses = counts[2];
        h.updates = counts[3];
        h.retries = counts[4];
        h.regrids = counts[5];
        h.refined = counts[6];
        h.coarsened = counts[7];
        h.migrated = counts[8];
        h.time = state[0];
        std::copy_n(state.begin() + 1, 4, h.initial.begin());
        std::copy_n(state.begin() + 5, 4, h.wall.begin());
        std::copy_n(state.begin() + 9, 4, h.inlet.begin());
        require(h.initial[2] > 0 && h.initial[3] > 0 && h.wall[2] == 0 && h.wall[3] == 0,
            "initial totals or wall leakage");
        return h;
    }
};

void setup(int width, int order) {
    auto const& a = getOptions().amr;
    require(width >= 4 && fitsHierarchy<2>(width, a.levels) && a.blockSize >= 2 &&
        !(a.blockSize % 2) && !(width % a.blockSize) && a.regridInterval >= 0 &&
        (a.layout == "octree" || a.layout == "patch") && (order == 1 || order == 2) &&
        !a.subcycle && !a.regridByFineStep, "invalid hierarchy or time integration");
}

template <bool writing>
void metadata(H5::H5File& file, int width, int order, Header& h, auto& layout) {
    auto const& a = getOptions().amr;
    auto const& d = getOptions().hydro.dualEnergy;
    auto const& integers = H5::PredType::NATIVE_INT;
    auto const& reals = H5::PredType::NATIVE_DOUBLE;
    auto const row = [&](char const* name, H5::PredType const& type, auto& values) {
        auto ds = dataset<writing>(file, name, type, 1, values.size());
        if constexpr (writing) ds.write(values.data(), type);
        else ds.read(values.data(), type);
    };
    auto const match = [&](char const* name, auto const& type, auto expected) {
        auto values = expected;
        row(name, type, values);
        require(values == expected, name);
    };
    match("octoII_noh_corner_fv", integers, std::array{1, width, order, a.levels, a.ratio,
        a.blockSize, int(a.layout == "octree"), a.regridInterval});
    // Bits 0 and 2 are reflecting walls. Bits 1 and 3 prescribe radial inflow.
    match("wall_inlet_masks", integers, std::array{5, 10});
    match("physics", reals, std::array{State::kGamma, problems::kNohPressure, a.threshold,
        d.pressureSwitch, d.updateSwitch});
    row("counts", H5::PredType::NATIVE_UINT64, h.counts);
    row("time_initial_wall_inlet", reals, h.state);
    std::array count{int(layout.size())};
    row("patch_count", integers, count);
    int const tiles = width * refinementPower(a.levels) / a.blockSize;
    require(count[0] > 0 && count[0] <= tiles * tiles, "patch count");
    auto ds = dataset<writing>(file, "patches", integers, count[0], 5);
    std::vector<Rect> boxes(count[0]);
    if constexpr (writing) {
        for (std::size_t p = 0; p < layout.size(); ++p) {
            auto const& [l, b] = layout[p];
            boxes[p] = {l, b.lowerBound(0), b.lowerBound(1), b.upperBound(0), b.upperBound(1)};
        }
        ds.write(boxes.data(), integers);
    } else {
        ds.read(boxes.data(), integers);
        layout.reserve(boxes.size());
        for (auto const& [l, x, y, u, v] : boxes) {
            require(l >= 0 && l <= a.levels, "patch level");
            int const n = width * refinementPower(l);
            int const b = a.blockSize;
            require(x >= 0 && y >= 0 && u > x && v > y && u <= n && v <= n &&
                !(x % b || y % b || u % b || v % b) &&
                (a.layout != "octree" || (u - x == b && v - y == b)), "patch bounds");
            layout.push_back({l, Region<2>({x, y}, {u, v})});
        }
    }
}

void share(Header& h, Layout& layout) {
    if (distributed::sites() == 1) return;
    namespace words = checkpoint_words;
    std::vector<std::uint32_t> data;
    if (!distributed::rank()) {
        data.reserve(2 * (h.state.size() + h.counts.size() + layout.size()));
        for (auto x : h.state) words::append(data, x);
        for (auto n : h.counts) words::append(data, n);
        for (auto const& [l, b] : layout) {
            for (int d = 0; d < 2; ++d)
                data.push_back(words::interval(l, b.lowerBound(d), b.upperBound(d)));
        }
    }
    data = distributed::broadcastRows(std::move(data));
    if (distributed::rank()) {
        std::size_t i = 0;
        for (auto& x : h.state) x = words::take<double>(data, i);
        for (auto& n : h.counts) n = words::take<std::uint64_t>(data, i);
        layout.reserve((data.size() - i) / 2);
        while (i < data.size()) {
            auto const x = data.at(i++), y = data.at(i++);
            layout.push_back({words::level(x), Region<2>({words::lower(x), words::lower(y)},
                {words::upper(x), words::upper(y)})});
        }
    }
}

// All sites walk the same bounded block in patch order. The console
// transfers its own cells directly between the mesh and the disk buffer.
template <bool writing>
void transfer(std::optional<H5::H5File>& file, auto& mesh) {
    auto const& type = H5::PredType::NATIVE_DOUBLE;
    hsize_t cells = 0;
    for (auto const& p : mesh.layout) cells += p.box.volume();
    std::optional<H5::DataSet> ds;
    Buffer block;
    console([&] {
        ds.emplace(dataset<writing>(*file, "cells", type, cells, fields));
        block.resize(std::min(cells, capacity) * fields);
    });
    auto const me = distributed::rank(), sites = distributed::sites();
    bool invalid = false;
    std::size_t patch = 0, within = 0;
    for (hsize_t base = 0; base < cells; base += capacity) {
        hsize_t const count = std::min(cells - base, capacity);
        auto const disk = [&] {
            hsize_t const start[] = {base, 0}, shape[] = {count, fields};
            auto slab = ds->getSpace();
            slab.selectHyperslab(H5S_SELECT_SET, shape, start);
            H5::DataSpace const mem(2, shape);
            if constexpr (writing) ds->write(block.data(), type, mem, slab);
            else ds->read(block.data(), type, mem, slab);
        };
        std::size_t const p0 = patch, i0 = within;
        auto const visit = [&](auto const& apply) {
            patch = p0;
            within = i0;
            for (hsize_t i = 0; i < count; ++i) {
                apply(mesh.part.owner(patch), i * fields);
                if (++within == std::size_t(mesh.layout[patch].box.volume())) {
                    ++patch;
                    within = 0;
                }
            }
        };
        auto const valid = [](State const& u) {
            if (!std::ranges::all_of(u, [](double x) { return std::isfinite(x); }) ||
                !u.sanityCheck()) return false;
            double const p = u.getPressure();
            return p > 0 && std::isfinite(p);
        };
        bool remote = false;
        Packets rows;
        Buffer row;
        if constexpr (writing) {
            visit([&](std::size_t owner, hsize_t offset) {
                remote |= owner != 0;
                if (owner != me) return;
                auto const& u = mesh.cells[patch][within];
                invalid |= !valid(u);
                if (me) row.insert(row.end(), u.begin(), u.end());
                else std::copy(u.begin(), u.end(), block.begin() + offset);
            });
            if (remote) rows = distributed::gatherRows(std::move(row));
            console([&] {
                if (remote) {
                    std::vector<std::size_t> pos(sites);
                    visit([&](std::size_t owner, hsize_t offset) {
                        if (owner)
                            for (hsize_t f = 0; f < fields; ++f)
                                block[offset + f] = rows[owner].at(pos[owner]++);
                    });
                }
                disk();
            });
        } else {
            console([&] {
                disk();
                visit([&](std::size_t owner, hsize_t offset) {
                    if (owner) {
                        if (!remote) rows.resize(sites);
                        remote = true;
                        auto& dest = rows[owner];
                        dest.insert(dest.end(), block.begin() + offset, block.begin() + offset + fields);
                    } else {
                        auto& u = mesh.cells[patch][within];
                        std::copy_n(block.begin() + offset, fields, u.begin());
                        invalid |= !valid(u);
                    }
                });
            });
            std::size_t expected = 0;
            if (me) visit([&](std::size_t owner, hsize_t) {
                remote |= owner != 0;
                if (owner == me) expected += fields;
            });
            if (remote) {
                row = distributed::scatterRows(std::move(rows));
                if (row.size() != expected) invalid = true;
                else if (expected) {
                    std::size_t pos = 0;
                    visit([&](std::size_t owner, hsize_t) {
                        if (owner != me) return;
                        auto& u = mesh.cells[patch][within];
                        std::copy_n(row.data() + pos, fields, u.begin());
                        pos += fields;
                        invalid |= !valid(u);
                    });
                }
            }
        }
    }
    require(!distributed::maximum({double(invalid), 0, 0, 0})[0], "invalid state");
    console([&] {
        ds->close();
        file->close();
    });
}

}    // namespace

void writeCheckpoint(Mesh const& mesh, History const& history, int order, std::string const& path) {
    setup(mesh.width, order);
    std::optional<H5::H5File> file;
    output_detail::PendingOutput pending(path + ".tmp");
    console([&] {
        auto h = Header::capture(history);
        h.restore(3.);
        file.emplace(pending.path, H5F_ACC_EXCL);
        pending.owned = true;
        metadata<true>(*file, mesh.width, order, h, mesh.layout);
    });
    transfer<true>(file, mesh);
    console([&] { pending.publish(path); });
}

Mesh readCheckpoint(int width, int order, std::string const& path, double end, History& history) {
    setup(width, order);
    require(end >= 0 && end <= 3, "invalid final time");
    std::optional<H5::H5File> file;
    Header h;
    Layout layout;
    console([&] {
        file.emplace(path, H5F_ACC_RDONLY);
        metadata<false>(*file, width, order, h, layout);
    });
    share(h, layout);
    auto const restored = h.restore(end);
    // Validate nonperiodic coverage, overlap and balance before field allocation.
    Mesh mesh(width, std::move(layout));
    transfer<false>(file, mesh);
    history = restored;
    return mesh;
}

}    // namespace amr::corner
