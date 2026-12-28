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

    // Keep the original symmetric schema. The general case encodes all
    // tile decisions exactly as two 32-bit integers, including bit 63.
    // Complement words detect changes to the mask with unchanged cell
    // count. The record does not authenticate the checkpoint.
    static auto header(Geometry g, int cycle, double time) {
        return std::array{double(g.gap), double(cycle), time, double(Run::width),
            double(PulseLine::kModeCount), 2., double(g.threshold ? Run::tile : Run::band),
            double(Run::interval), kGaussianOpacities.chi, g.threshold,
            double(std::uint32_t(g.mask)), double(g.mask >> 32),
            double(std::uint32_t(~g.mask)), double(~g.mask >> 32)};
    }

    static hsize_t length(bool adaptive) { return adaptive ? 14 : 9; }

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
            auto const count = length(adaptive);
            auto const& type = H5::PredType::NATIVE_DOUBLE;
            file->createDataSet(adaptive ? tagged : original, type, H5::DataSpace(1, &count))
                .write(values.data(), type);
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
        CheckpointTraffic* traffic = nullptr) {
        auto const bounds = distributed::maximum({double(placement == Placement::serial ||
            refinementRatio() != 2), double(placement == Placement::natural),
            double(placement == Placement::reversed), 0});
        require(!bounds[0] && bounds[1] + bounds[2] == 1);
        std::unique_ptr<H5::H5File> file;
        std::array<double, 4> tags{};
        auto const state = console([&](auto& status) {
            file = std::make_unique<H5::H5File>(path, H5F_ACC_RDONLY);
            bool const adaptive = file->nameExists(tagged);
            require(adaptive != file->nameExists(original));
            auto const* key = adaptive ? tagged : original;
            auto const count = length(adaptive);
            auto const data = file->openDataSet(key);
            auto const& type = H5::PredType::NATIVE_DOUBLE;
            checkpoint::requireDataset(data, H5::DataSpace(1, &count), type, key, path);
            auto values = header({}, 0, 0);
            data.read(values.data(), type);
            double const gap = values[0], cycle = values[1], time = values[2];
            require(cycle > 0 && cycle < std::numeric_limits<int>::max() && cycle == std::floor(cycle) &&
                time > 0 && std::isfinite(time));
            if (adaptive) {
                require(gap == 0 && values[9] > 0 && std::isfinite(values[9]));
                for (int i : {10, 11}) {
                    constexpr double full = std::numeric_limits<std::uint32_t>::max();
                    require(values[i] >= 0 && values[i] <= full && values[i] == std::floor(values[i]) &&
                        values[i + 2] == full - values[i]);
                }
                tags = {values[9], values[10], values[11], 0};
            } else {
                require(gap >= 0 && gap <= Run::width && gap == std::floor(gap));
            }
            auto const schema = header(Geometry{0, tags[0], 0}, 0, 0);
            require(std::equal(values.begin() + 3, values.begin() + 9, schema.begin() + 3));
            status = {0, gap, cycle, time};
        });
        tags = distributed::maximum(tags);
        Geometry const g{int(state[1]), tags[0], std::uint64_t(tags[1]) | (std::uint64_t(tags[2]) << 32)};
        Run run(placement, g, int(state[2]), state[3]);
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
