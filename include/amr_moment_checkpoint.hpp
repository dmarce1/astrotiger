// Private restart for a completed moving-band DG step. The file stores
// physical order, never the writing locality count or runtime labels.
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <memory>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include <H5Cpp.h>

#include "amr_moment_remap.hpp"
#include "checkpoint_dataset.hpp"
#include "pending_output.hpp"

namespace amr::moments {

struct CheckpointTraffic {
    // Per owner. Exclude local copies, HDF5 metadata and HPX framing.
    std::size_t bytes = 0, buffers = 0, batches = 0, peakRows = 0;
};

class PulseCheckpoint {
    using Run = MovingPulse;
    using Placement = Run::Placement;
    using Packets = Run::Packets;
    using Geometry = Run::Geometry;
    static constexpr hsize_t columns = PulseLine::kModeCount * PulseLine::State::kFields;
    static constexpr char original[] = "gaussian_pulse_m1_dg_v1";
    static constexpr char tagged[] = "gaussian_pulse_m1_dg_tiles_v1";
    static constexpr char variable[] = "gaussian_pulse_m1_dg_tiles_v2";
    static constexpr char flags[] = "refined_tiles";
    static constexpr int batch = 64;

    static void require(bool ok) {
        if (!ok) throw std::runtime_error("Invalid moving M1 checkpoint");
    }

    // Always leave HDF5 and exception handlers before an HPX suspension.
    static auto console(auto work) {
        std::array<double, 4> status{};
        if (!distributed::rank()) {
            try {
                work(status);
            } catch (...) {
                status[0] = 1;
            }
        }
        status = distributed::maximum(status);
        require(!status[0]);
        return status;
    }

    // Both original schemas use width 256. Other widths store the
    // packed flags in a dataset with one row per 64 tiles.
    // Complement words detect changes to the mask with unchanged cell
    // count. The record does not authenticate the checkpoint.
    static auto header(Geometry const& g, int cycle, double time) {
        auto const first = g.mask.empty() ? 0 : g.mask.front();
        return std::array{double(g.gap), double(cycle), time, double(g.base),
            double(PulseLine::kModeCount), 2., double(g.threshold ? Run::tile : Run::band),
            double(Run::interval), kGaussianOpacities.chi, g.threshold,
            double(std::uint32_t(first)), double(first >> 32),
            double(std::uint32_t(~first)), double(~first >> 32)};
    }

    using WordRow = std::array<std::uint64_t, 2>;

    static void writeTags(H5::H5File& file, TagWords const& mask) {
        std::vector<WordRow> rows;
        rows.reserve(mask.size());
        for (auto word : mask) rows.push_back({word, ~word});
        hsize_t const shape[] = {rows.size(), 2};
        auto const& type = H5::PredType::NATIVE_UINT64;
        file.createDataSet(flags, type, H5::DataSpace(2, shape)).write(rows.data(), type);
    }

    static void readTags(H5::H5File& file, TagWords& mask, int base) {
        hsize_t const shape[] = {wordCount(base), 2};
        auto const& type = H5::PredType::NATIVE_UINT64;
        auto data = file.openDataSet(flags);
        checkpoint::requireDataset(data, H5::DataSpace(2, shape), type, flags, file.getFileName());
        std::vector<WordRow> rows(shape[0]);
        data.read(rows.data(), type);
        for (std::size_t i = 0; i < rows.size(); ++i) {
            require(rows[i][0] == ~rows[i][1]);
            mask[i] = rows[i][0];
        }
        require(validTags(mask, base));
    }

    struct Slice {
        int first = 0, end = 0;
    };

    // Partition in increasing physical order. Each owner holds a single
    // interval even when the locality labels run in reverse order.
    static auto slices(Run const& run) {
        auto const patches = Run::layout(run.geometry_);
        auto const owner = PulseLine::owners(patches, 1, distributed::sites(), run.placement_);
        std::vector<Slice> result(distributed::sites());
        int at = 0;
        for (std::size_t p = 0; p < patches.size(); ++p) {
            auto& s = result[owner[p]];
            if (s.end == 0) s.first = at;
            else require(s.end == at);
            at += int(patches[p].box.volume());
            s.end = at;
        }
        return std::pair{std::move(result), at};
    }

    // The console stages only the current hyperslab. Each peer packs
    // directly from its local interval and unpacks into the trial field.
    template <bool writing>
    static void transfer(auto& run, H5::H5File* file, std::string const& path, CheckpointTraffic& stats) {
        auto const [ranges, rows] = slices(run);
        auto const me = distributed::rank();
        auto const& type = H5::PredType::NATIVE_DOUBLE;
        H5::DataSet data;
        console([&](auto&) {
            hsize_t const shape[] = {hsize_t(rows), columns};
            H5::DataSpace space(2, shape);
            if constexpr (writing) data = file->createDataSet("modes", type, space);
            else {
                data = file->openDataSet("modes");
                checkpoint::requireDataset(data, space, type, "modes", path);
            }
        });
        for (int start = 0; start < rows; start += batch) {
            int const end = std::min(start + batch, rows);
            ++stats.batches;
            stats.peakRows = std::max(stats.peakRows, std::size_t(end - start));
            auto const local = ranges[me];
            int const first = std::max(start, local.first), last = std::min(end, local.end);
            Packets buffers(ranges.size());
            auto const exchange = [&] {
                for (std::size_t peer = 0; peer < buffers.size(); ++peer) {
                    if (peer == me || buffers[peer].empty()) continue;
                    ++stats.buffers;
                    stats.bytes += buffers[peer].size() * sizeof(double);
                }
                buffers = distributed::exchange(std::move(buffers));
            };
            if constexpr (writing) {
                if (first < last) buffers[0].reserve(columns * (last - first));
                for (int i = first; i < last; ++i)
                    Run::pack(buffers[0], Run::load(run.line_, i - local.first));
                exchange();
            }
            console([&](auto&) {
                auto space = data.getSpace();
                for (std::size_t site = 0; site < ranges.size(); ++site) {
                    int const a = std::max(start, ranges[site].first);
                    int const b = std::min(end, ranges[site].end);
                    if (a >= b) continue;
                    hsize_t const offset[] = {hsize_t(a), 0}, shape[] = {hsize_t(b - a), columns};
                    space.selectHyperslab(H5S_SELECT_SET, shape, offset);
                    H5::DataSpace slab(2, shape);
                    auto& packet = buffers[site];
                    if constexpr (writing) {
                        require(packet.size() == shape[0] * columns);
                        data.write(packet.data(), type, slab, space);
                    } else {
                        packet.resize(shape[0] * columns);
                        data.read(packet.data(), type, slab, space);
                    }
                }
            });
            if constexpr (!writing) {
                exchange();
                std::size_t at = 0;
                for (int i = first; i < last; ++i)
                    Run::store(run.line_, i - local.first, Run::unpack(buffers[0], at));
            }
        }
    }

public:
    static CheckpointTraffic save(Run const& run, std::string const& path) {
        require(run.placement_ != Placement::serial && run.cycle_ > 0 && !run.pending_);
        output_detail::PendingOutput temp(path + ".tmp");
        std::unique_ptr<H5::H5File> file;
        console([&](auto&) {
            file = std::make_unique<H5::H5File>(temp.path, H5F_ACC_EXCL);
            temp.owned = true;
            auto const values = header(run.geometry_, run.cycle_, run.time_);
            bool const adaptive = run.geometry_.threshold > 0;
            bool const packed = run.baseWidth() != Run::width;
            hsize_t const count = packed ? 10 : adaptive ? 14 : 9;
            auto const& type = H5::PredType::NATIVE_DOUBLE;
            file->createDataSet(packed ? variable : adaptive ? tagged : original,
                type, H5::DataSpace(1, &count)).write(values.data(), type);
            if (packed) writeTags(*file, run.tileWords());
        });
        CheckpointTraffic stats;
        transfer<true>(run, file.get(), path, stats);
        console([&](auto&) {
            file->close();
            temp.publish(path);
        });
        return stats;
    }

    static Run load(std::string const& path, Placement placement = Placement::natural,
        CheckpointTraffic* traffic = nullptr, int expectedWidth = Run::width) {
        bool const valid = placement != Placement::serial && refinementRatio() == 2 &&
            fitsHierarchy<1>(expectedWidth, 1);
        double const span = valid ? expectedWidth : 0;
        auto const bounds = distributed::maximum({span, -span, double(placement == Placement::natural),
            double(placement == Placement::reversed)});
        require(bounds[0] > 0 && bounds[0] == -bounds[1] && bounds[2] + bounds[3] == 1);
        bool const packed = expectedWidth != Run::width;
        TagWords mask(packed ? wordCount(expectedWidth) : 0);
        std::unique_ptr<H5::H5File> file;
        std::array<double, 4> tags{};
        auto const state = console([&](auto& status) {
            file = std::make_unique<H5::H5File>(path, H5F_ACC_RDONLY);
            bool const legacy = file->nameExists(tagged);
            bool const adaptive = packed || legacy;
            require(packed == file->nameExists(variable) &&
                int(legacy) + int(packed) + int(file->nameExists(original)) == 1);
            auto const* key = packed ? variable : legacy ? tagged : original;
            hsize_t const count = packed ? 10 : adaptive ? 14 : 9;
            auto const data = file->openDataSet(key);
            auto const& type = H5::PredType::NATIVE_DOUBLE;
            checkpoint::requireDataset(data, H5::DataSpace(1, &count), type, key, path);
            auto values = header({}, 0, 0);
            data.read(values.data(), type);
            double const gap = values[0], cycle = values[1], time = values[2];
            require(cycle > 0 && cycle < std::numeric_limits<int>::max() && cycle == std::floor(cycle) &&
                time > 0 && std::isfinite(time));
            require(values[3] == expectedWidth);
            if (adaptive) {
                require(gap == 0 && values[9] > 0 && std::isfinite(values[9]));
                if (packed) {
                    readTags(*file, mask, expectedWidth);
                } else {
                    constexpr double full = std::numeric_limits<std::uint32_t>::max();
                    for (int i : {10, 11})
                        require(values[i] >= 0 && values[i] <= full && values[i] == std::floor(values[i]) &&
                            values[i + 2] == full - values[i]);
                }
                tags = {values[9], values[10], values[11], 0};
            } else {
                require(gap >= 0 && gap <= Run::width && gap == std::floor(gap));
            }
            auto const schema = header(Geometry{0, tags[0], expectedWidth, {}}, 0, 0);
            require(std::equal(values.begin() + 3, values.begin() + 9, schema.begin() + 3));
            status = {0, packed ? tags[0] : gap, cycle, time};
        });
        int gap = 0;
        if (packed) {
            tags[0] = state[1];
            if (distributed::sites() > 1) mask = unionTags(std::move(mask));
        } else {
            gap = int(state[1]);
            tags = distributed::maximum(tags);
            if (tags[0]) mask.push_back(std::uint64_t(tags[1]) | (std::uint64_t(tags[2]) << 32));
        }
        Run run(placement, Geometry{gap, tags[0], expectedWidth, std::move(mask)},
            int(state[2]), state[3]);
        CheckpointTraffic stats;
        transfer<false>(run, file.get(), path, stats);
        require(run.line_.limit(false, true));
        run.line_.accepted_.swap(run.line_.trial_);
        run.line_.ready_ = true;
        run.line_.traffic_ = {};
        if (traffic) *traffic = stats;
        return run;
    }
};

}    // namespace amr::moments
