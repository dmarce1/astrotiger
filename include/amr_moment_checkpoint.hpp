// Private restart for a completed moving-band DG step. The file stores
// physical order, never the writing locality count or runtime labels.
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <stdexcept>
#include <string>
#include <utility>

#include <H5Cpp.h>

#include "amr_moment_remap.hpp"
#include "checkpoint_dataset.hpp"
#include "pending_output.hpp"

namespace amr::moments {

class PulseCheckpoint {
    using Run = MovingPulse;
    using Placement = Run::Placement;
    using Packets = Run::Packets;
    static constexpr hsize_t columns = PulseLine::kModeCount * PulseLine::State::kFields;
    static constexpr char key[] = "gaussian_pulse_m1_dg_v1";
    static constexpr auto schema = std::array{double(Run::width), double(PulseLine::kModeCount),
        2., double(Run::band), double(Run::interval), kGaussianOpacities.chi};

    static void require(bool ok) {
        if (!ok) throw std::runtime_error("Invalid moving M1 checkpoint");
    }

    // Root groups one contiguous slab per owner in spatial order. Total
    // staging on the console is bounded by 320 rows of six doubles.
    template <bool writing>
    static void rows(H5::H5File& file, int gap, Placement placement, Packets& packets) {
        auto const& type = H5::PredType::NATIVE_DOUBLE;
        hsize_t shape[] = {Run::cells, columns};
        H5::DataSpace space(2, shape);
        auto data = writing ? file.createDataSet("modes", type, space) : file.openDataSet("modes");
        if constexpr (!writing)
            checkpoint::requireDataset(data, space, type, "modes", file.getFileName());
        auto const patches = Run::layout(gap);
        auto const owner = PulseLine::owners(patches, 1, packets.size(), placement);
        hsize_t offset[] = {0, 0};
        for (std::size_t p = 0; p < patches.size();) {
            auto const site = owner[p];
            hsize_t count[] = {0, columns};
            do {
                count[0] += patches[p++].box.volume();
            } while (p < patches.size() && owner[p] == site);
            space.selectHyperslab(H5S_SELECT_SET, count, offset);
            H5::DataSpace slab(2, count);
            auto& packet = packets[site];
            if constexpr (writing) {
                require(packet.size() == count[0] * columns);
                data.write(packet.data(), type, slab, space);
            } else {
                packet.resize(count[0] * columns);
                data.read(packet.data(), type, slab, space);
            }
            offset[0] += count[0];
        }
        require(offset[0] == Run::cells);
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

    using Header = std::array<double, schema.size() + 3>;

public:
    static void save(Run const& run, std::string const& path) {
        require(run.placement_ != Placement::serial && run.cycle_ > 0 && !run.pending_);
        Packets send(distributed::sites());
        send[0].reserve(columns * run.line_.size());
        run.line_.visit([&](int, int, double, auto const& u) { Run::pack(send[0], u); });
        auto packets = distributed::exchange(std::move(send));
        console([&](auto&) {
            output_detail::PendingOutput temp(path + ".tmp");
            H5::H5File file(temp.path, H5F_ACC_EXCL);
            temp.owned = true;
            Header header{double(run.gap_), double(run.cycle_), run.time_};
            std::copy(schema.begin(), schema.end(), header.begin() + 3);
            hsize_t count = header.size();
            auto const& type = H5::PredType::NATIVE_DOUBLE;
            file.createDataSet(key, type, H5::DataSpace(1, &count)).write(header.data(), type);
            rows<true>(file, run.gap_, run.placement_, packets);
            file.close();
            temp.publish(path);
        });
    }

    static Run load(std::string const& path, Placement placement = Placement::natural) {
        // The console chooses packet sizes using this placement. Reject
        // inconsistent reader choices before any locality starts unpacking.
        auto const bounds = distributed::maximum({double(placement == Placement::serial ||
            refinementRatio() != 2), double(placement == Placement::natural),
            double(placement == Placement::reversed), 0});
        require(!bounds[0] && bounds[1] + bounds[2] == 1);
        Packets packets(distributed::sites());
        auto const state = console([&](auto& status) {
            H5::H5File file(path, H5F_ACC_RDONLY);
            Header header{};
            hsize_t count = header.size();
            auto const data = file.openDataSet(key);
            auto const& type = H5::PredType::NATIVE_DOUBLE;
            checkpoint::requireDataset(data, H5::DataSpace(1, &count), type, key, path);
            data.read(header.data(), type);
            require(std::equal(schema.begin(), schema.end(), header.begin() + 3));
            double const gap = header[0], cycle = header[1], time = header[2];
            require(gap >= 0 && gap <= Run::width && gap == std::floor(gap) &&
                cycle > 0 && cycle < std::numeric_limits<int>::max() && cycle == std::floor(cycle) &&
                time > 0 && std::isfinite(time));
            rows<false>(file, int(gap), placement, packets);
            status = {0, gap, cycle, time};
        });
        Run run(placement, int(state[1]), int(state[2]), state[3]);
        auto const input = distributed::exchange(std::move(packets));
        std::size_t at = 0;
        for (int i = 0; i < run.line_.size(); ++i)
            Run::store(run.line_, i, Run::unpack(input[0], at));
        // Never silently repair an inadmissible checkpoint by limiting it.
        require(run.line_.limit());
        bool changed = false;
        at = 0;
        for (int i = 0; i < run.line_.size(); ++i)
            for (auto const& field : run.line_.trial_)
                for (auto const& mode : field) changed |= mode[i] != input[0][at++];
        require(!distributed::maximum({double(changed), 0, 0, 0})[0]);
        run.line_.accepted_.swap(run.line_.trial_);
        run.line_.ready_ = true;
        run.line_.traffic_ = {};
        return run;
    }
};

}    // namespace amr::moments
