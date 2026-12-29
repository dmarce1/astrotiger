// FLD has its own restart schema. No rank numbers, hierarchy caches or
// solver vectors go to disk. A single accepted epoch is sufficient for BE.
#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <exception>
#include <limits>
#include <memory>
#include <optional>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include <H5Cpp.h>

#include "amr_partition.hpp"
#include "amr_regrid.hpp"
#include "checkpoint_dataset.hpp"
#include "constants.hpp"
#include "fld_group_owner_checkpoint.hpp"
#include "fld_profile.hpp"
#include "options.hpp"
#include "pending_output.hpp"

namespace fld {
namespace {

namespace d = amr::distributed;
using Buffer = std::vector<double>;
using Packets = std::vector<Buffer>;
using File = std::optional<H5::H5File>;
using Table = std::optional<H5::DataSet>;
constexpr std::size_t batch = GroupCheckpoint::blockRows;

void require(bool valid, char const *message) {
    if (!valid) throw std::runtime_error(std::string("Multigroup FLD checkpoint: ") + message);
}

// Finish all catch handlers before suspending in HPX. A failed read on the
// console must stop the other localities before the next field exchange.
void collectively(auto const &work) {
    std::exception_ptr failure;
    try {
        work();
    } catch (H5::Exception const &e) {
        failure = std::make_exception_ptr(std::runtime_error("Multigroup FLD HDF5: " + e.getDetailMsg()));
    } catch (...) {
        failure = std::current_exception();
    }
    if (d::maximum({failure ? 1. : 0., 0., 0., 0.})[0]) {
        if (failure) std::rethrow_exception(failure);
        throw std::runtime_error("Another owner rejected the multigroup FLD checkpoint");
    }
}

void console(auto const &work) {
    collectively([&] {
        if (!d::rank()) work();
    });
}

// Finish staging broadcast allocations before entering the exchange.
Buffer share(Buffer data, GroupStream &stats) {
    if (d::sites() == 1) return data;
    Packets packets;
    collectively([&] {
        packets.resize(d::sites());
        if (!d::rank())
            for (std::size_t i = 1; i < packets.size(); ++i) packets[i] = data;
    });
    auto received = d::exchange(std::move(packets));
    if (d::rank()) data = std::move(received[0]);
    stats.metadataPackets += d::sites() - 1;
    stats.metadataBytes += data.size() * sizeof(double) * (d::sites() - 1);
    return data;
}

std::size_t rowsPerBlock(std::size_t columns) {
    return std::clamp<std::size_t>(GroupCheckpoint::targetValues / columns, 1, batch);
}

struct Epoch {
    std::uint64_t steps = 0;
    double time = 0;
    int remaining = 0;
    int patches = 0;
};

void validate(GroupSetup const &setup, Epoch const &epoch, double finalTime) {
    auto const &a = getOptions().amr;
    require(setup.width >= 4 && std::has_single_bit(unsigned(setup.width)) &&
        a.levels >= 0 && a.levels <= 14 && amr::fitsHierarchy<3>(setup.width, a.levels) &&
        a.blockSize >= 2 && a.blockSize % 2 == 0 && setup.width % a.blockSize == 0 &&
        a.threshold > 0 && std::isfinite(a.threshold) && a.regridInterval >= 0 &&
        !a.subcycle && (a.distributed || d::sites() == 1) && (a.layout == "octree" || a.layout == "patch") &&
        (setup.options.boundary == Boundary::periodic || setup.options.boundary == Boundary::reflecting) &&
        !setup.options.cuda, "invalid setup");
    auto const &m = setup.medium;
    auto const positive = [](double v) { return v > 0 && std::isfinite(v); };
    require(positive(setup.length) && positive(m.density) && positive(m.molecularWeight) &&
        positive(m.gamma - 1.) && positive(m.lightRatio) && m.lightRatio >= 1 &&
        setup.options.tolerance > 0 && setup.options.tolerance < 1 && setup.options.maxCycles > 0 &&
        setup.options.maxDiffusionLength > 0 && m.bands.size() >= 2 &&
        m.bands.size() < std::numeric_limits<std::uint32_t>::max() / sizeof(double) - 1,
        "invalid medium, solver or spectrum size");
    double lower = 0;
    for (auto const &band : m.bands) {
        require(band.upper > lower && band.absorption >= 0 && band.scattering >= 0 &&
            std::isfinite(band.extinction()), "invalid frequency group");
        lower = band.upper;
    }
    require(std::isinf(lower), "incomplete spectrum");
    auto const n = std::uint64_t(setup.width) * amr::refinementPower(a.levels);
    require(epoch.patches > 0 && std::uint64_t(epoch.patches) <= n * n * n, "patch count");
    require(std::isfinite(epoch.time) && epoch.time >= 0 && std::isfinite(finalTime) &&
        epoch.time <= finalTime && (epoch.steps == 0) == (epoch.time == 0) &&
        epoch.steps < std::numeric_limits<std::size_t>::max(), "step or time");
    amr::RegridSchedule const schedule(a, 0);
    int const after = a.levels ? schedule.until(epoch.steps) : std::numeric_limits<int>::max();
    require(epoch.remaining == after ||
        (epoch.remaining == 0 && epoch.steps && a.levels && schedule.due(epoch.steps)),
        "invalid regrid phase");
}

template <bool Writing>
void openTable(Table &table, File &file, char const *name, H5::PredType const &type,
    hsize_t rows, hsize_t columns) {
    hsize_t const dims[]{rows, columns};
    H5::DataSpace const space(2, dims);
    if constexpr (Writing) {
        H5::DSetCreatPropList props;
        hsize_t const chunk[]{std::min<hsize_t>(rows, rowsPerBlock(columns)), columns};
        props.setChunk(2, chunk);
        props.setFletcher32();
        table.emplace(file->createDataSet(name, type, space, props));
    } else {
        table.emplace(file->openDataSet(name));
        auto const props = table->getCreatePlist();
        hsize_t chunk[2]{};
        unsigned flags = 0;
        std::size_t parameters = 0;
        require(props.getLayout() == H5D_CHUNKED && props.getChunk(2, chunk) == 2 &&
            chunk[0] == std::min<hsize_t>(rows, rowsPerBlock(columns)) && chunk[1] == columns &&
            props.getNfilters() == 1 &&
            H5Pget_filter2(props.getId(), 0, &flags, &parameters, nullptr, 0, nullptr, nullptr) ==
                H5Z_FILTER_FLETCHER32 && !(flags & H5Z_FLAG_OPTIONAL), "invalid chunk or checksum");
        checkpoint::requireDataset(*table, space, type, name, file->getFileName());
    }
}

template <bool Writing>
void slab(Table &table, H5::PredType const &type, auto *data, hsize_t first,
    hsize_t count, hsize_t columns) {
    hsize_t const start[]{first, 0}, dims[]{count, columns};
    auto space = table->getSpace();
    space.selectHyperslab(H5S_SELECT_SET, dims, start);
    H5::DataSpace const mem(2, dims);
    if constexpr (Writing) table->write(data, type, mem, space);
    else {
#if H5_VERSION_GE(1, 10, 5)
        // A direct chunk write can skip a filter even on a checksummed
        // dataset. Do not accept a skipped or absent checksum.
        unsigned skipped = 0;
        haddr_t address = HADDR_UNDEF;
        hsize_t bytes = 0;
        require(H5Dget_chunk_info_by_coord(table->getId(), start, &skipped, &address, &bytes) >= 0 &&
            !skipped && address != HADDR_UNDEF && bytes, "unprotected or absent chunk");
#endif
        table->read(data, type, mem, space);
    }
}

// Compare every locality with the console before using the layout.
// The clock and phase go into a checksummed integer row. A pending
// regrid and a completed one can be valid at the same time and step.
// Split the accepted step into two exact words for the double channel.
template <bool Writing>
void header(File &file, GroupSetup const &setup, Epoch &epoch, double finalTime,
    GroupStream &stats, RunHistory *history) {
    auto const &a = getOptions().amr;
    auto const &m = setup.medium;
    auto const &opts = setup.options;
    auto const c = getCodeConstants();
    // Periodic checkpoints keep versions 1 and 2. Version 3 declares
    // reflecting walls explicitly and always records both accuracy fields,
    // so an older reader cannot silently wrap a physical boundary.
    bool const reflecting = opts.boundary == Boundary::reflecting;
    bool const controlled = setup.accuracy.relative != 0.;
    double const version = reflecting ? 3. : (controlled ? 2. : 1.);
    std::pair<char const *, double> const settings[] = {
        {"octoII_group_fld", version}, {"width", double(setup.width)}, {"length", setup.length},
        {"levels", double(a.levels)}, {"ratio", double(a.ratio)}, {"block_size", double(a.blockSize)},
        {"octree", double(a.layout == "octree")}, {"threshold", a.threshold},
        {"regrid_interval", double(a.regridInterval)}, {"fine_step", double(a.regridByFineStep)},
        {"distributed", double(a.distributed)}, {"groups", double(m.bands.size())}, {"density", m.density},
        {"molecular_weight", m.molecularWeight}, {"gamma", m.gamma}, {"light_ratio", m.lightRatio},
        {"speed_of_light", c.c}, {"radiation_constant", c.aR}, {"atomic_mass", c.amu},
        {"boltzmann", c.kB}, {"tolerance", opts.tolerance}, {"max_cycles", double(opts.maxCycles)},
        {"max_diffusion_length", opts.maxDiffusionLength}};
    Buffer data;
    console([&] {
        auto const scalar = [&](char const *key, auto &value, H5::PredType const &type) {
            if constexpr (Writing) {
                file->createAttribute(key, type, H5::DataSpace(H5S_SCALAR)).write(type, &value);
            } else {
                auto attr = file->openAttribute(key);
                require(attr.getSpace().getSimpleExtentType() == H5S_SCALAR &&
                    attr.getDataType() == type, key);
                attr.read(type, &value);
            }
        };
        auto const setting = [&](char const *name, double expected) {
            auto value = expected;
            scalar(name, value, H5::PredType::NATIVE_DOUBLE);
            require(value == expected, name);
            data.push_back(value);
        };
        for (auto const &[name, expected] : settings) setting(name, expected);
        if (reflecting) setting("reflecting", 1.);
        if (reflecting || controlled) {
            setting("pointwise_relative", setup.accuracy.relative);
            setting("pointwise_contrast", setup.accuracy.contrast);
        }
        if (history) {
            scalar("radiation_fld_initial_mean", history->initialMean, H5::PredType::NATIVE_DOUBLE);
            scalar("layout_changes", history->changes, H5::PredType::NATIVE_UINT64);
            data.insert(data.end(), {history->initialMean, double(history->changes >> 32),
                double(std::uint32_t(history->changes))});
        }
        Table clock;
        auto const &type = H5::PredType::NATIVE_UINT64;
        openTable<Writing>(clock, file, "epoch", type, 1, 4);
        std::array<std::uint64_t, 4> row{epoch.steps, std::bit_cast<std::uint64_t>(epoch.time),
            std::uint64_t(epoch.remaining), std::uint64_t(epoch.patches)};
        slab<Writing>(clock, type, row.data(), 0, 1, 4);
        clock->close();
        require(row[2] <= std::numeric_limits<int>::max() &&
            row[3] <= std::numeric_limits<int>::max(), "invalid epoch integers");
        epoch = {row[0], std::bit_cast<double>(row[1]), int(row[2]), int(row[3])};
        data.insert(data.end(), {double(epoch.steps >> 32), double(std::uint32_t(epoch.steps)),
            epoch.time, double(epoch.remaining), double(epoch.patches)});
    });
    data = share(std::move(data), stats);
    collectively([&] {
        std::size_t j = 0;
        for (auto const &[name, value] : settings) require(data.at(j++) == value, name);
        if (reflecting) require(data.at(j++) == 1., "reflecting");
        if (reflecting || controlled) {
            require(data.at(j++) == setup.accuracy.relative, "pointwise_relative");
            require(data.at(j++) == setup.accuracy.contrast, "pointwise_contrast");
        }
        if (history) {
            history->initialMean = data.at(j);
            history->changes = (std::uint64_t(data.at(j + 1)) << 32) | std::uint32_t(data.at(j + 2));
            j += 3;
        }
        Epoch const saved{(std::uint64_t(data.at(j)) << 32) | std::uint32_t(data.at(j + 1)),
            data.at(j + 2), int(data.at(j + 3)), int(data.at(j + 4))};
        if constexpr (Writing)
            require(epoch.steps == saved.steps && epoch.time == saved.time &&
                epoch.remaining == saved.remaining && epoch.patches == saved.patches, "inconsistent owners");
        epoch = saved;
        validate(setup, epoch, finalTime);
        if (history) {
            // Only scheduled regrids can increment the driver count. Initial
            // sampling and repartition on restart do not. A validated pending
            // regrid is at a positive step and has not yet changed the mesh.
            auto const completed = epoch.steps - (epoch.remaining == 0);
            auto const opportunities = a.levels && a.regridInterval ? completed / a.regridInterval : 0;
            require(std::isfinite(history->initialMean) && history->initialMean > 0 &&
                history->changes <= opportunities, "invalid FLD run history");
        }
    });
}

// Storing extinction alone cannot distinguish a heating spectrum from
// a scattering spectrum. Compare each physical upper edge and both rates
// on every owner before sizing any mesh-dependent arrays.
template <bool Writing>
void spectrum(File &file, GroupMedium const &medium, GroupStream &stats) {
    auto const groups = medium.bands;
    Table table;
    console([&] {
        openTable<Writing>(table, file, "bands", H5::PredType::NATIVE_DOUBLE, groups.size(), 3);
    });
    for (std::size_t first = 0; first < groups.size(); first += batch) {
        auto const count = std::min(batch, groups.size() - first);
        Buffer data;
        console([&] {
            data.resize(3 * count);
            if constexpr (Writing) {
                for (std::size_t j = 0; j < count; ++j) {
                    auto const &g = groups[first + j];
                    data[3 * j] = g.upper;
                    data[3 * j + 1] = g.absorption;
                    data[3 * j + 2] = g.scattering;
                }
            }
            slab<Writing>(table, H5::PredType::NATIVE_DOUBLE, data.data(), first, count, 3);
        });
        data = share(std::move(data), stats);
        collectively([&] {
            require(data.size() == count * 3, "truncated spectrum");
            for (std::size_t j = 0; j < count; ++j) {
                auto const &g = groups[first + j];
                require(g.upper == data[3 * j] && g.absorption == data[3 * j + 1] &&
                    g.scattering == data[3 * j + 2], "different frequency group");
            }
        });
    }
    console([&] { table->close(); });
}

// Stream topology too. A forged count or an unallocated HDF5 tail must
// fail before any rank reserves a field of that size.
template <bool Writing>
void topology(File &file, auto &layout, std::size_t count, GroupStream &stats) {
    using Box = amr::Region<3>;
    using Row = std::array<int, 7>;
    Table table;
    console([&] { openTable<Writing>(table, file, "patches", H5::PredType::NATIVE_INT, count, 7); });
    for (std::size_t start = 0; start < count; start += batch) {
        auto const n = std::min(batch, count - start);
        Buffer wire;
        console([&] {
            std::vector<Row> rows(n);
            if constexpr (Writing) {
                for (std::size_t i = 0; i < n; ++i) {
                    auto const &[level, box] = layout[start + i];
                    rows[i] = {level, box.lowerBound(0), box.lowerBound(1), box.lowerBound(2),
                        box.upperBound(0), box.upperBound(1), box.upperBound(2)};
                }
            }
            slab<Writing>(table, H5::PredType::NATIVE_INT, rows.data(), start, n, 7);
            // Like amr_corner_checkpoint, pack integer coordinates on
            // the double channel. The 3D lower corner plus a four-bit
            // level occupies at most 52 bits. Check before narrowing.
            wire.reserve(n * 2);
            for (auto const &v : rows) {
                require(v[0] >= 0 && v[0] <= getOptions().amr.levels, "invalid patch level");
                std::uint64_t lo = v[0], hi = 0;
                for (int j = 1; j <= 3; ++j) {
                    require(v[j] >= 0 && v[j] < v[j + 3] && v[j + 3] <= 32768, "invalid patch bounds");
                    lo = (lo << 16) | unsigned(v[j]);
                    hi = (hi << 16) | unsigned(v[j + 3]);
                }
                wire.push_back(double(lo));
                wire.push_back(double(hi));
            }
        });
        wire = share(std::move(wire), stats);
        collectively([&] {
            require(wire.size() == n * 2, "truncated patch table");
            auto const point = [](std::uint64_t x) {
                return amr::PointD<3>{int((x >> 32) & 65535), int((x >> 16) & 65535), int(x & 65535)};
            };
            for (std::size_t i = 0; i < n; ++i) {
                auto const lo = std::uint64_t(wire[2 * i]);
                int const level = int(lo >> 48);
                Box const box(point(lo), point(std::uint64_t(wire[2 * i + 1])));
                if constexpr (Writing) {
                    auto const &p = layout[start + i];
                    require(level == p.level && box == p.box, "inconsistent patch layout");
                } else {
                    layout.push_back({level, box});
                }
            }
        });
    }
    console([&] { table->close(); });
}

// Uniform patch grids (and a domain-wide root block) are cut into
// x slabs solely for ownership. Rebuild the cut before routing rows so
// the first scheduled regrid after a restart cannot count it as a mesh
// change. Only the exact initialLayout/taggedLayout pattern qualifies.
// Concatenating these slabs is the original cube's flatten order.
void restoreUniformCut(Layout &layout, int width) {
    auto const &a = getOptions().amr;
    int const level = layout.front().level;
    if (!a.distributed || level < 0 || level > a.levels ||
        (a.layout == "octree" && (level || width != a.blockSize))) return;
    int const n = width * amr::refinementPower(level);
    if (layout.size() > std::size_t(n)) return;
    int const old = int(layout.size());
    int const count = int(std::min<std::size_t>(n, d::sites()));
    if (old == count) return;
    auto const slab = [n](int i, int parts) {
        return amr::Region<3>({i * n / parts, 0, 0}, {(i + 1) * n / parts, n, n});
    };
    for (int i = 0; i < old; ++i)
        if (layout[i].level != level || layout[i].box != slab(i, old)) return;
    layout.clear();
    for (int i = 0; i < count; ++i) layout.push_back({level, slab(i, count)});
}

// Each owner's cells occupy a contiguous slice of its packed state
// even when a disk block spans patches owned by several sites.
template <bool Writing>
void fields(File &file, Layout const &layout, GroupSetup const &setup, auto &values,
    GroupStream &stats, Profile *profile = nullptr) {
    auto const width = setup.width;
    auto const stride = setup.medium.bands.size() + 1;
    auto const limit = rowsPerBlock(stride);
    std::vector<std::size_t> sizes, offsets;
    auto const sites = d::sites(), me = d::rank();
    std::vector<std::size_t> owners;
    std::size_t cells = 0, local = 0;
    collectively([&] {
        int const levels = getOptions().amr.levels;
        if constexpr (!Writing) (void)amr::validateLayout(layout, width, levels);
        owners = d::partition<3>(layout, levels, sites, false);
        for (std::size_t p = 0; p < layout.size(); ++p) {
            amr::layout_detail::checkPatchSize(layout[p].box);
            if (getOptions().amr.layout == "octree") {
                int const side = getOptions().amr.blockSize;
                auto const &box = layout[p].box;
                if (width == side && !layout[p].level) {
                    // initialLayout splits a single domain-wide block into
                    // x slabs. The saved slab count can differ from sites.
                    require(layout.size() <= std::size_t(width), "invalid root slab count");
                    int const count = int(layout.size());
                    amr::Region<3> const slab({int(p) * width / count, 0, 0},
                        {(int(p) + 1) * width / count, width, width});
                    require(box == slab, "invalid root slab");
                } else {
                    for (int axis = 0; axis < 3; ++axis)
                        require(box.span(axis) == side && box.lowerBound(axis) % side == 0,
                            "invalid octree block");
                }
            }
            std::size_t const n = layout[p].box.volume();
            cells += n;
            if (owners[p] == me) local += n;
        }
        require(local < std::numeric_limits<std::uint32_t>::max(), "owner too large");
        require(local <= Buffer{}.max_size() / stride, "field size overflow");
        if constexpr (Writing) require(stride * local == values.size(), "wrong field count");
        sizes.resize(sites);
        if (!me) offsets.resize(sites);
    });
    Table table;
    Buffer block;
    console([&] {
        if (file) openTable<Writing>(table, file, "band_energy_heat", H5::PredType::NATIVE_DOUBLE, cells, stride);
        block.resize(stride * std::min(cells, limit));
    });
    if constexpr (!Writing) collectively([&] { values.resize(stride * local); });

    bool complete = true;
    std::size_t patch = 0, within = 0, cursor = 0;
    for (std::size_t first = 0; first < cells; first += limit) {
        auto const count = std::min(limit, cells - first);
        ++stats.blocks;
        stats.peakRows = std::max(stats.peakRows, count);
        stats.peakValues = std::max(stats.peakValues, count * stride);
        auto const initial = patch, skip = within;
        auto const visit = [&](auto const &run) {
            patch = initial;
            within = skip;
            std::size_t i = 0;
            while (i < count) {
                std::size_t const length = layout[patch].box.volume();
                auto const n = std::min(count - i, length - within);
                run(owners[patch], stride * i, stride * n);
                i += n;
                within += n;
                if (within == length) {
                    within = 0;
                    ++patch;
                }
            }
        };
        std::ranges::fill(sizes, 0);
        visit([&](auto site, auto, auto n) { sizes[site] += n; });
        bool const remote = sizes[0] < stride * count;
        for (std::size_t i = 1; i < sites; ++i) {
            stats.bytes += sizes[i] * sizeof(double);
            stats.packets += sizes[i] != 0;
        }
        auto const disk = [&] {
            auto const io = [&] {
                slab<Writing>(table, H5::PredType::NATIVE_DOUBLE, block.data(), first, count, stride);
            };
            if constexpr (!Writing) io();
            for (std::size_t i = 0; i < count * stride; i += stride) {
                for (std::size_t j = 0; j + 1 < stride; ++j)
                    require(std::isfinite(block[i + j]) && block[i + j] >= 0, "invalid band energy");
                double const heat = block[i + stride - 1];
                double const pressure = heat * (setup.medium.gamma - 1.);
                require(std::isfinite(heat) && heat > 0 && std::isfinite(pressure) && pressure > 0,
                    "invalid material energy or pressure");
            }
            if constexpr (Writing) {
                if (file) io();
                if (profile) profile->write(layout, width, std::span(block).first(stride * count));
            }
        };

        Packets data;
        auto const pack = [&] {
            std::ranges::fill(offsets, 0);
            visit([&](auto site, auto base, auto n) {
                if (site) require(data[site].size() == sizes[site], "truncated checkpoint block");
                auto *p = site ? data[site].data() : values.data() + cursor;
                if constexpr (Writing)
                    std::copy_n(p + offsets[site], n, block.data() + base);
                else
                    std::copy_n(block.data() + base, n, p + offsets[site]);
                offsets[site] += n;
            });
        };
        if constexpr (Writing) {
            if (remote) {
                collectively([&] {
                    data.resize(sites);
                    if (me && sizes[me])
                        data[0].assign(values.begin() + cursor, values.begin() + cursor + sizes[me]);
                });
                data = d::exchange(std::move(data));
            }
            console([&] {
                pack();
                disk();
            });
        } else {
            collectively([&] {
                if (remote) data.resize(sites);
                if (!me) {
                    disk();
                    if (remote)
                        for (std::size_t i = 1; i < sites; ++i) data[i].resize(sizes[i]);
                    pack();
                }
            });
            if (remote) {
                data = d::exchange(std::move(data));
                if (me && sizes[me]) {
                    if (data.empty() || data[0].size() != sizes[me]) complete = false;
                    else std::copy_n(data[0].data(), sizes[me], values.data() + cursor);
                }
            }
        }
        cursor += sizes[me];
    }
    collectively([&] {
        require(complete && cursor == values.size(), "incomplete checkpoint stream");
        if (!me) {
            if (file) {
                table->close();
                file->close();
            }
            if (profile) profile->out.close();
        }
    });
}

}    // namespace

GroupStream GroupCheckpoint::save(GroupToken key, std::string const &path,
    RunHistory const *history, std::string const &csv) {
    auto &slot = groupOwners();
    double const id = key && key == slot.key() && slot.get(key).currentGrid() ? key : 0;
    double const mode = !path.empty() + 2 * !csv.empty() + 4 * bool(history);
    auto const vote = d::maximum({id, -id, mode, -mode});
    require(vote[0] && vote[0] == -vote[1] && vote[2] == -vote[3] &&
        (!path.empty() || !csv.empty()), "stale write source or inconsistent output");
    auto const &owner = slot.get(key);
    auto const setup = owner.setup();
    auto const &layout = owner.layout();
    Epoch epoch{owner.steps(), owner.time(), owner.untilRegrid(), int(layout.size())};
    std::optional<output_detail::PendingOutput> pending, text;
    std::optional<Profile> profile;
    File file;
    console([&] {
        if (!path.empty()) {
            pending.emplace(path + ".tmp");
            file.emplace(pending->path, H5F_ACC_EXCL);
            pending->owned = true;
        }
        if (!csv.empty()) {
            text.emplace(csv + ".tmp");
            auto &out = profile.emplace().out;
            profile->length = setup.length;
            profile->groups = setup.medium.bands.size();
            out.open(text->path, std::ios::noreplace);
            require(out.is_open(), "unable to create FLD profile");
            text->owned = true;
            out.exceptions(std::ios::badbit | std::ios::failbit);
            profile->columns();
        }
    });
    GroupStream stats;
    if (!path.empty()) {
        auto copy = history ? *history : RunHistory{};
        header<true>(file, setup, epoch, owner.time(), stats, history ? &copy : nullptr);
        spectrum<true>(file, setup.medium, stats);
        topology<true>(file, layout, epoch.patches, stats);
    }
    auto data = owner.values();
    fields<true>(file, layout, setup, data, stats, profile ? &*profile : nullptr);
    console([&] {
        if (pending) pending->publish(path);
        if (text) text->publish(csv);
    });
    return stats;
}

GroupStream GroupCheckpoint::load(GroupToken key, GroupToken next, GroupSetup const &setup,
    std::string const &path, double finalTime, Review const &review, RunHistory *history) {
    auto &slot = groupOwners();
    std::optional<d::OwnerSlot<GroupOwner>::Change> change;
    if (key) {
        try {
            if (slot.get(key).currentGrid()) change.emplace(slot.prepare(key, next));
        } catch (std::logic_error const &) {
            // A stale attempt contributes zero to the same vote as a missing owner.
        }
    }
    bool const valid = next && (key ? change.has_value() : slot.key() == 0);
    double const id = valid ? double(next) + (history ? .5 : 0.) : 0.;
    auto const vote = d::maximum({id, -id, double(key), -double(key)});
    require(vote[0] && vote[0] == -vote[1] && vote[2] == -vote[3], "stale restore token or owner configuration");

    Epoch epoch;
    Layout layout;
    Buffer values;
    File file;
    console([&] { file.emplace(path, H5F_ACC_RDONLY); });
    GroupStream stats;
    RunHistory restored;
    header<false>(file, setup, epoch, finalTime, stats, history ? &restored : nullptr);
    spectrum<false>(file, setup.medium, stats);
    topology<false>(file, layout, epoch.patches, stats);
    collectively([&] { restoreUniformCut(layout, setup.width); });
    fields<false>(file, layout, setup, values, stats);
    std::unique_ptr<GroupOwner> candidate;
    collectively([&] {
        candidate = GroupOwner::restored(setup, std::move(layout), std::move(values),
            epoch.time, epoch.steps, epoch.remaining == 0);
        require(!review || review(*candidate), "candidate vetoed");
    });
    if (change) {
        change->candidate = std::move(candidate);
        require(d::commitOwners(true, *change), "replacement rejected");
    } else {
        // Opening an empty slot can still discover a previously consumed
        // key. Do not leave any provisional owner live on a rejected open.
        bool opened = false;
        try {
            slot.open(next, std::move(candidate));
            opened = true;
        } catch (std::logic_error const &) {
        }
        if (d::maximum({double(!opened), 0., 0., 0.})[0]) {
            if (opened) slot.close(next);
            throw std::runtime_error("Multigroup FLD restart open rejected");
        }
    }
    if (history) *history = restored;
    return stats;
}

}    // namespace fld
