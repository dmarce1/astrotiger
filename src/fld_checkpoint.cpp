// FLD has its own restart schema. No rank numbers, hierarchy caches or
// solver vectors go to disk. A single accepted epoch is sufficient for BE.
#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <exception>
#include <fstream>
#include <iomanip>
#include <limits>
#include <memory>
#include <optional>
#include <span>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include <H5Cpp.h>

#include "amr_partition.hpp"
#include "amr_regrid.hpp"
#include "checkpoint_dataset.hpp"
#include "constants.hpp"
#include "fld_checkpoint.hpp"
#include "options.hpp"
#include "pending_output.hpp"

namespace fld {
namespace {

namespace d = amr::distributed;
using Buffer = std::vector<double>;
using Packets = std::vector<Buffer>;
using File = std::optional<H5::H5File>;
using Table = std::optional<H5::DataSet>;
constexpr std::size_t batch = GrayCheckpoint::blockRows;

void require(bool valid, char const *message) {
    if (!valid) throw std::runtime_error(std::string("Gray FLD checkpoint: ") + message);
}

// Finish all catch handlers before suspending in HPX. A failed read on the
// console must stop the other localities before the next field exchange.
void collectively(auto const &work) {
    std::exception_ptr failure;
    try {
        work();
    } catch (H5::Exception const &e) {
        failure = std::make_exception_ptr(std::runtime_error("Gray FLD HDF5: " + e.getDetailMsg()));
    } catch (...) {
        failure = std::current_exception();
    }
    if (d::maximum({failure ? 1. : 0., 0., 0., 0.})[0]) {
        if (failure) std::rethrow_exception(failure);
        throw std::runtime_error("Another owner rejected the gray FLD checkpoint");
    }
}

void console(auto const &work) {
    collectively([&] {
        if (!d::rank()) work();
    });
}

Buffer share(Buffer data) {
    if (d::sites() == 1) return data;
    Packets packets(d::sites());
    if (!d::rank())
        for (std::size_t i = 1; i < packets.size(); ++i) packets[i] = data;
    auto received = d::exchange(std::move(packets));
    return d::rank() ? std::move(received[0]) : std::move(data);
}

struct Epoch {
    std::uint64_t steps = 0;
    double time = 0;
    int remaining = 0;
    int patches = 0;
};

void validate(GraySetup const &setup, Epoch const &epoch, double finalTime) {
    auto const &a = getOptions().amr;
    require(setup.width >= 4 && std::has_single_bit(unsigned(setup.width)) &&
        a.levels >= 0 && a.levels <= 14 && amr::fitsHierarchy<3>(setup.width, a.levels) &&
        a.blockSize >= 2 && a.blockSize % 2 == 0 && setup.width % a.blockSize == 0 &&
        a.threshold > 0 && std::isfinite(a.threshold) && a.regridInterval >= 0 &&
        !a.subcycle && (a.layout == "octree" || a.layout == "patch") &&
        setup.options.boundary == Boundary::periodic && !setup.options.cuda, "invalid setup");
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

// Compare every locality with the console before using the layout.
// The accepted step uses a native uint64 attribute. Split it into two
// exactly representable words for the double channel.
template <bool Writing>
void header(File &file, GraySetup const &setup, Epoch &epoch, double finalTime, GrayHistory *history) {
    auto const &a = getOptions().amr;
    auto const &m = setup.medium;
    auto const &opts = setup.options;
    auto const c = getCodeConstants();
    std::pair<char const *, double> const settings[] = {
        {"octoII_gray_fld", 1}, {"width", double(setup.width)}, {"length", setup.length},
        {"levels", double(a.levels)}, {"ratio", double(a.ratio)}, {"block_size", double(a.blockSize)},
        {"octree", double(a.layout == "octree")}, {"threshold", a.threshold},
        {"regrid_interval", double(a.regridInterval)}, {"fine_step", double(a.regridByFineStep)},
        {"absorption", m.absorption}, {"scattering", m.scattering}, {"density", m.density},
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
        for (auto const &[name, expected] : settings) {
            auto value = expected;
            scalar(name, value, H5::PredType::NATIVE_DOUBLE);
            require(value == expected, name);
            data.push_back(value);
        }
        if (history) {
            scalar("radiation_fld_initial_mean", history->initialMean, H5::PredType::NATIVE_DOUBLE);
            scalar("layout_changes", history->changes, H5::PredType::NATIVE_UINT64);
            data.insert(data.end(), {history->initialMean, double(history->changes >> 32),
                double(std::uint32_t(history->changes))});
        }
        scalar("step", epoch.steps, H5::PredType::NATIVE_UINT64);
        scalar("time", epoch.time, H5::PredType::NATIVE_DOUBLE);
        scalar("until_regrid", epoch.remaining, H5::PredType::NATIVE_INT);
        scalar("patch_count", epoch.patches, H5::PredType::NATIVE_INT);
        data.insert(data.end(), {double(epoch.steps >> 32), double(std::uint32_t(epoch.steps)),
            epoch.time, double(epoch.remaining), double(epoch.patches)});
    });
    data = share(std::move(data));
    collectively([&] {
        std::size_t j = 0;
        for (auto const &[name, value] : settings) require(data.at(j++) == value, name);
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
        if (history)
            require(std::isfinite(history->initialMean) && history->initialMean > 0 &&
                history->changes <= epoch.steps, "invalid FLD run history");
    });
}

template <bool Writing>
void openTable(Table &table, File &file, char const *name, H5::PredType const &type,
    hsize_t rows, hsize_t columns) {
    hsize_t const dims[]{rows, columns};
    H5::DataSpace const space(2, dims);
    if constexpr (Writing) {
        H5::DSetCreatPropList props;
        hsize_t const chunk[]{std::min<hsize_t>(rows, batch), columns};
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
            chunk[0] == std::min<hsize_t>(rows, batch) && chunk[1] == columns &&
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

// Stream topology too. A forged count or an unallocated HDF5 tail must
// fail before any rank reserves a field of that size.
template <bool Writing>
void topology(File &file, auto &layout, std::size_t count) {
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
            wire.reserve(n * 7);
            for (auto const &row : rows) wire.insert(wire.end(), row.begin(), row.end());
        });
        wire = share(std::move(wire));
        collectively([&] {
            require(wire.size() == n * 7, "truncated patch table");
            for (std::size_t i = 0; i < n; ++i) {
                auto const *v = wire.data() + 7 * i;
                int const level = int(v[0]);
                Box const box({int(v[1]), int(v[2]), int(v[3])}, {int(v[4]), int(v[5]), int(v[6])});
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
    if (level < 0 || level > a.levels ||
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

// Consume the same layout-ordered blocks as HDF5, including blocks which
// straddle patches. Keep only the current position and the stream buffer.
struct Profile {
    std::ofstream out;
    double length;
    std::size_t patch = 0, used = 0;

    void write(Layout const &layout, int width, std::span<double const> rows) {
        while (!rows.empty()) {
            auto const &[level, box] = layout[patch];
            double const dx = length / (width * amr::refinementPower(level));
            auto const n = std::min<std::size_t>(rows.size() / 2, box.volume() - used);
            auto offset = used;
            int x[3];
            for (int d = 2; d >= 0; --d) {
                x[d] = box.lowerBound(d) + int(offset % box.span(d));
                offset /= box.span(d);
            }
            for (std::size_t i = 0; i < n; ++i) {
                for (int v : x) out << (v + .5) * dx << ',';
                out << rows[2 * i] << ',' << rows[2 * i + 1] << ',' << rows[2 * i] << ','
                    << level << ',' << dx << '\n';
                for (int d = 2; d >= 0 && ++x[d] == box.upperBound(d); --d)
                    x[d] = box.lowerBound(d);
            }
            rows = rows.subspan(2 * n);
            used += n;
            if (used == std::size_t(box.volume())) {
                ++patch;
                used = 0;
            }
        }
    }
};

template <bool Writing>
GrayStream fields(File &file, Layout const &layout, int width, auto &values, Profile *profile = nullptr) {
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
        if constexpr (Writing) require(2 * local == values.size(), "row count");
    });
    Table table;
    Buffer block;
    console([&] {
        if (file) openTable<Writing>(table, file, "energy_heat", H5::PredType::NATIVE_DOUBLE, cells, 2);
        block.resize(2 * std::min(cells, batch));
    });
    if constexpr (!Writing) collectively([&] { values.resize(2 * local); });

    GrayStream stats;
    std::size_t patch = 0, within = 0, cursor = 0;
    std::vector<std::size_t> sizes(sites), offsets(sites);
    for (std::size_t first = 0; first < cells; first += batch) {
        auto const count = std::min(batch, cells - first);
        ++stats.blocks;
        stats.peakRows = std::max(stats.peakRows, count);
        auto const initial = patch, skip = within;
        auto const visit = [&](auto const &run) {
            patch = initial;
            within = skip;
            std::size_t i = 0;
            while (i < count) {
                std::size_t const length = layout[patch].box.volume();
                auto const n = std::min(count - i, length - within);
                run(owners[patch], 2 * i, 2 * n);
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
        bool const remote = sizes[0] < 2 * count;
        for (std::size_t i = 1; i < sites; ++i) {
            stats.bytes += sizes[i] * sizeof(double);
            stats.packets += sizes[i] != 0;
        }
        auto const disk = [&] {
            auto const io = [&] {
                slab<Writing>(table, H5::PredType::NATIVE_DOUBLE, block.data(), first, count, 2);
            };
            if constexpr (!Writing) io();
            for (std::size_t i = 0; i < 2 * count; i += 2)
                require(std::isfinite(block[i]) && block[i] >= 0 &&
                    std::isfinite(block[i + 1]) && block[i + 1] > 0, "invalid energy or heat");
            if constexpr (Writing) {
                if (table) io();
                if (profile) profile->write(layout, width, std::span(block).first(2 * count));
            }
        };
        if constexpr (!Writing) console(disk);

        // In layout order each owner's part of a block is one contiguous
        // slice of its packed state, even across several disjoint patches.
        Packets data(sites);
        if constexpr (Writing) {
            if (me && sizes[me])
                data[0].assign(values.begin() + cursor, values.begin() + cursor + sizes[me]);
            if (remote) data = d::exchange(std::move(data));
        }
        if (!me) {
            std::ranges::fill(offsets, 0);
            if constexpr (!Writing)
                for (std::size_t i = 1; i < sites; ++i) data[i].resize(sizes[i]);
            visit([&](auto site, auto base, auto n) {
                auto *p = site ? data[site].data() : values.data() + cursor;
                if constexpr (Writing)
                    std::copy_n(p + offsets[site], n, block.data() + base);
                else
                    std::copy_n(block.data() + base, n, p + offsets[site]);
                offsets[site] += n;
            });
        }
        if constexpr (Writing) console(disk);
        else if (remote) {
            data = d::exchange(std::move(data));
            if (me && sizes[me]) std::copy_n(data[0].data(), sizes[me], values.data() + cursor);
        }
        cursor += sizes[me];
    }
    console([&] {
        if (table) table->close();
        if (file) file->close();
        if (profile) profile->out.close();
    });
    return stats;
}

}    // namespace

GrayStream GrayCheckpoint::save(Token key, std::string const &path,
    GrayHistory const *history, std::string const &csv) {
    auto &slot = grayOwners();
    double const id = key == slot.key() ? key : 0;
    double const mode = !path.empty() + 2 * !csv.empty() + 4 * bool(history);
    auto const vote = d::maximum({id, -id, mode, -mode});
    require(vote[0] && vote[0] == -vote[1] && vote[2] == -vote[3] &&
        (!path.empty() || !csv.empty()), "stale write source or inconsistent output");
    auto const &owner = slot.get(key);
    auto const &layout = owner.layout();
    Epoch epoch{owner.steps(), owner.time(), owner.untilRegrid(), int(layout.size())};
    output_detail::PendingOutput pending(path + ".tmp");
    output_detail::PendingOutput text(csv + ".tmp");
    File file;
    std::optional<Profile> profile;
    console([&] {
        if (!path.empty()) {
            file.emplace(pending.path, H5F_ACC_EXCL);
            pending.owned = true;
        }
        if (!csv.empty()) {
            auto &out = profile.emplace().out;
            profile->length = owner.setup().length;
            out.open(text.path, std::ios::noreplace);
            require(out.is_open(), "unable to create FLD profile");
            text.owned = true;
            out.exceptions(std::ios::badbit | std::ios::failbit);
            out << "x,y,z,E,gas_energy,E_g0,level,dx\n" << std::setprecision(17);
        }
    });
    if (!path.empty()) {
        GrayHistory copy = history ? *history : GrayHistory{};
        header<true>(file, owner.setup(), epoch, owner.time(), history ? &copy : nullptr);
        topology<true>(file, layout, epoch.patches);
    }
    auto data = owner.values();
    auto stats = fields<true>(file, layout, owner.width(), data, profile ? &*profile : nullptr);
    console([&] {
        if (file) pending.publish(path);
        if (profile) text.publish(csv);
    });
    return stats;
}

GrayStream GrayCheckpoint::load(Token key, Token next, GraySetup const &setup,
    std::string const &path, double finalTime, GrayHistory *history) {
    auto &slot = grayOwners();
    std::optional<d::OwnerSlot<GrayOwner>::Change> change;
    if (key) {
        try {
            change.emplace(slot.prepare(key, next));
        } catch (std::logic_error const &) {
            // A stale attempt contributes zero to the same vote as a missing owner.
        }
    }
    double const id = (key ? change.has_value() : slot.key() == 0) ? next : 0;
    auto const vote = d::maximum({id, -id, double(key), -double(key)});
    require(vote[0] && vote[0] == -vote[1] && vote[2] == -vote[3], "stale restore token");

    Epoch epoch;
    Layout layout;
    Buffer values;
    File file;
    console([&] { file.emplace(path, H5F_ACC_RDONLY); });
    GrayHistory restored;
    header<false>(file, setup, epoch, finalTime, history ? &restored : nullptr);
    topology<false>(file, layout, epoch.patches);
    if (history) collectively([&] { restoreUniformCut(layout, setup.width); });
    auto stats = fields<false>(file, layout, setup.width, values);
    std::unique_ptr<GrayOwner> candidate;
    collectively([&] {
        candidate = GrayOwner::restored(setup, std::move(layout), std::move(values),
            epoch.time, epoch.steps, epoch.remaining == 0);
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
            throw std::runtime_error("Gray FLD restart open rejected");
        }
    }
    if (history) *history = restored;
    return stats;
}

}    // namespace fld
