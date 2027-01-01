// Private HDF5 snapshot of one synchronized gas and radiation epoch.
// Layout order is independent of the number of HPX owners.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <memory>
#include <optional>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <utility>
#include <vector>

#include <H5Cpp.h>

#include "amr_console.hpp"
#include "checkpoint_dataset.hpp"
#include "constants.hpp"
#include "fld_euler_detail.hpp"
#include "options.hpp"
#include "pending_output.hpp"

namespace fld {
namespace {
namespace dist = amr::distributed;
using Buffer = std::vector<double>;
using File = std::optional<H5::H5File>;
using Gas = Euler::Gas;
constexpr unsigned grayVersion = 1, groupVersion = 2;
constexpr unsigned headerSize = 18;

void require(bool ok) {
    if (!ok) throw std::runtime_error("Incompatible FLD Euler checkpoint");
}

void console(auto const &work) {
    euler_detail::checked([&] {
        if (dist::rank()) return;
        try {
            work();
        } catch (H5::Exception const &e) {
            throw std::runtime_error("FLD Euler checkpoint " + e.getDetailMsg());
        }
    });
}

// Older files did not record these choices. Check each present attribute
// before allocating the mesh. A synchronized restart may change subcycling.
template <bool Write>
void settings(H5::H5File &file) {
    auto const check = [&]<class T>(char const *name, T value) {
        auto const &type = std::is_same_v<T, int> ? H5::PredType::NATIVE_INT : H5::PredType::NATIVE_DOUBLE;
        if constexpr (Write) {
            file.createAttribute(name, type, H5::DataSpace(H5S_SCALAR)).write(type, &value);
        } else if (file.attrExists(name)) {
            auto const attribute = file.openAttribute(name);
            T actual;
            if (attribute.getSpace().getSimpleExtentType() == H5S_SCALAR && attribute.getDataType() == type) {
                attribute.read(type, &actual);
                if (actual == value) return;
            }
            throw std::runtime_error("Incompatible fld_euler checkpoint " + std::string(name));
        }
    };
    auto const &o = getOptions();
    check("fu_shu_threshold", o.hydro.fuShuThreshold);
    check("pressure_switch", o.hydro.dualEnergy.pressureSwitch);
    check("update_switch", o.hydro.dualEnergy.updateSwitch);
    check("amr_threshold", o.amr.threshold);
    check("regrid_interval", o.amr.regridInterval);
    check("layout_mode", int(o.amr.layout == "octree"));
    check("block_size", o.amr.blockSize);
}

template <bool Write>
H5::DataSet dataset(File &file, std::string const &name, H5::DataSpace const &space) {
    auto const &type = H5::PredType::NATIVE_DOUBLE;
    if constexpr (Write) return file->createDataSet(name, type, space);
    auto data = file->openDataSet(name);
    checkpoint::requireDataset(data, space, type, name, file->getFileName());
    return data;
}

int integer(double x, int max = std::numeric_limits<int>::max()) {
    require(x >= 0 && x <= max && x == std::floor(x));
    return int(x);
}

template <bool Write>
void vectorData(File &file, char const *name, Buffer &row) {
    console([&] {
        hsize_t const n = row.size();
        auto data = dataset<Write>(file, name, H5::DataSpace(1, &n));
        if constexpr (Write) data.write(row.data(), H5::PredType::NATIVE_DOUBLE);
        else data.read(row.data(), H5::PredType::NATIVE_DOUBLE);
    });
    if constexpr (!Write) row = dist::broadcastRows(std::move(row));
}

// Bound console memory independently of mesh size. The only data sent are
// actual cell coefficients, with a single gather or scatter per remote block.
template <bool Write>
void transfer(File &file, auto &s) {
    auto &gas = s.gas;
    auto const columns = s.groups + 6 * kModeSize<3, Gas::order>;
    std::size_t total = 0;
    for (auto const &patch : gas.layout()) total += patch.box.volume();
    std::optional<H5::DataSet> data;
    console([&] {
        hsize_t const shape[]{total, columns};
        data.emplace(dataset<Write>(file, s.groups == 1 ? "gas_gray" : "gas_groups",
            H5::DataSpace(2, shape)));
    });
    std::size_t p = 0, j = 0;
    auto const me = dist::rank(), n = dist::sites();
    constexpr std::size_t block = 512;
    Buffer buffer;
    if (!me) buffer.resize(columns * std::min(block, total));
    for (std::size_t first = 0; first < total; first += block) {
        std::size_t const count = std::min(block, total - first);
        auto visit = [&](auto const &apply) {
            std::size_t patch = p, cell = j;
            for (std::size_t k = 0; k < count; ++k) {
                apply(patch, cell, k);
                if (++cell == std::size_t(gas.region(patch).box.volume())) {
                    ++patch;
                    cell = 0;
                }
            }
            return std::pair{patch, cell};
        };
        std::vector<std::size_t> sizes(n);
        auto const next = visit([&](auto q, auto, auto) { sizes[gas.owner(q)] += columns; });
        bool const remote = sizes[0] != columns * count;
        Buffer local(sizes[me]);
        std::vector<Buffer> rows;
        auto owned = [&] {
            std::size_t i = 0;
            require(local.size() == sizes[me]);
            visit([&](auto q, auto k, auto) {
                if (!gas.owns(q)) return;
                auto field = [&](auto &value) {
                    if constexpr (Write) local[i] = value;
                    else value = local[i];
                    require(std::isfinite(local[i]));
                    ++i;
                };
                for (auto &u : gas.state(q))
                    for (auto &mode : u) field(mode[k]);
                auto *e = s.light.data() + s.groups * (s.offsets[q] + k);
                for (std::size_t g = 0; g < s.groups; ++g) {
                    field(e[g]);
                    require(e[g] >= 0);
                }
            });
        };
        if constexpr (Write) {
            euler_detail::checked(owned);
            if (remote) rows = dist::gatherRows(me ? std::move(local) : Buffer{});
        }
        console([&] {
            hsize_t const shape[]{count, columns}, start[]{first, 0};
            H5::DataSpace const memory(2, shape);
            auto disk = data->getSpace();
            disk.selectHyperslab(H5S_SELECT_SET, shape, start);
            if constexpr (!Write) {
                data->read(buffer.data(), H5::PredType::NATIVE_DOUBLE, memory, disk);
                if (remote) {
                    rows.resize(n);
                    for (std::size_t i = 1; i < n; ++i) rows[i].resize(sizes[i]);
                }
            }
            std::vector<std::size_t> cursor(n);
            visit([&](auto q, auto, auto k) {
                auto const peer = gas.owner(q);
                auto &row = peer ? rows.at(peer) : local;
                require(row.size() == sizes[peer]);
                double *const chunk = row.data() + cursor[peer];
                double *const blockRow = buffer.data() + columns * k;
                if constexpr (Write) std::copy_n(chunk, columns, blockRow);
                else std::copy_n(blockRow, columns, chunk);
                cursor[peer] += columns;
            });
            if constexpr (Write)
                data->write(buffer.data(), H5::PredType::NATIVE_DOUBLE, memory, disk);
        });
        if constexpr (!Write) {
            if (remote) {
                auto row = dist::scatterRows(std::move(rows));
                if (me) local = std::move(row);
            }
            euler_detail::checked(owned);
        }
        p = next.first;
        j = next.second;
    }
    console([&] { data->close(); });
}
}    // namespace

void Euler::save(std::string const &path) const {
    auto const &s = *impl_;
    auto const c = getCodeConstants();
    auto const &m = s.medium;
    auto const &o = s.options;
    double const version = m.bands.empty() ? grayVersion : groupVersion;
    Buffer header{version, Gas::order, double(gas().baseWidth()), double(gas().maxLevel()),
        double(amr::refinementRatio()), double(gas().size()), time(), double(steps()),
        m.bands.empty() ? m.absorption : double(s.groups), m.scattering, m.molecularWeight, double(m.fixedMaterial),
        o.tolerance, double(o.maxCycles), o.maxDiffusionLength, c.c, c.aR, c.amu / c.kB};
    require(header.size() == headerSize && steps() < (1ULL << 53));
    output_detail::PendingOutput temp(path + ".part");
    File file;
    Buffer layout;
    console([&] {
        file.emplace(temp.prepare(), H5F_ACC_EXCL);
        temp.claim();
        settings<true>(*file);
        layout.reserve(gas().size() * 7);
        for (auto const &[level, box] : gas().layout()) {
            layout.push_back(level);
            for (int d = 0; d < 3; ++d) {
                layout.push_back(box.lowerBound(d));
                layout.push_back(box.upperBound(d));
            }
        }
    });
    vectorData<true>(file, "fld_euler", header);
    if (!m.bands.empty()) {
        Buffer bands;
        bands.reserve(3 * s.groups);
        for (auto const &g : m.bands)
            bands.insert(bands.end(), {g.upper, g.absorption, g.scattering});
        vectorData<true>(file, "frequency_groups", bands);
    }
    vectorData<true>(file, "layout", layout);
    transfer<true>(file, s);
    console([&] {
        file->close();
        temp.publish(path);
    });
}

std::unique_ptr<Euler> Euler::restore(std::string const &path, bool cuda) {
    File file;
    console([&] {
        file.emplace(path, H5F_ACC_RDONLY);
        settings<false>(*file);
    });
    Buffer h(headerSize);
    vectorData<false>(file, "fld_euler", h);
    auto const c = getCodeConstants();
    require((h[0] == grayVersion || h[0] == groupVersion) && h[1] == Gas::order && h[3] == getOptions().amr.levels &&
        h[4] == amr::refinementRatio() && h[6] >= 0 && std::isfinite(h[6]) &&
        h[7] >= 0 && h[7] < 0x1p53 && h[7] == std::floor(h[7]) &&
        (h[6] == 0) == (h[7] == 0) && h[15] == c.c && h[16] == c.aR && h[17] == c.amu / c.kB);
    int const width = integer(h[2], 32768);
    int const patches = integer(h[5]);
    require(patches > 0 && width >= 2 && amr::fitsHierarchy<3>(width, integer(h[3], 14)));
    EulerMedium medium{h[8], h[9], h[10], bool(integer(h[11], 1))};
    if (h[0] == groupVersion) {
        int const count = integer(h[8]);
        require(count >= 2 && h[9] == 0);
        Buffer bands;
        console([&] {
            auto const data = file->openDataSet("frequency_groups");
            require(data.getSpace().getSimpleExtentNpoints() == 3LL * count);
            bands.resize(3ULL * count);
        });
        vectorData<false>(file, "frequency_groups", bands);
        medium.absorption = 0.;
        medium.bands.reserve(count);
        for (std::size_t k = 0; k < bands.size(); k += 3)
            medium.bands.push_back({bands[k], bands[k + 1], bands[k + 2]});
    }
    Options const opts{Boundary::periodic, h[12], integer(h[13]), h[14], cuda};
    Buffer boxes;
    console([&] {
        auto const data = file->openDataSet("layout");
        require(data.getSpace().getSimpleExtentNpoints() == 7LL * patches);
        boxes.resize(7ULL * patches);
    });
    vectorData<false>(file, "layout", boxes);
    Layout mesh;
    mesh.reserve(patches);
    for (std::size_t k = 0; k < boxes.size(); k += 7) {
        amr::PointD<3> lo, hi;
        for (int d = 0; d < 3; ++d) {
            lo[d] = integer(boxes[k + 2 * d + 1], 32768);
            hi[d] = integer(boxes[k + 2 * d + 2], 32768);
        }
        mesh.push_back({integer(boxes[k], getOptions().amr.levels), amr::Region<3>(lo, hi)});
    }
    auto s = Impl::create(mesh, width, std::move(medium), opts);
    transfer<false>(file, *s);
    euler_detail::checked([&] { s->gas.checkOwnedRestart(true); });
    s->time = h[6];
    s->steps = std::size_t(h[7]);
    return std::unique_ptr<Euler>(new Euler(std::move(s)));
}

}    // namespace fld
