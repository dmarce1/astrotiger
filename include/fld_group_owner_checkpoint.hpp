// Single accepted, synchronized backward-Euler epoch. Only the console
// opens HDF5. File order is independent of the owner partition.
#pragma once

#include <cstddef>
#include <functional>
#include <string>

#include "fld_group_owner.hpp"
#include "fld_run_history.hpp"

namespace fld {

struct GroupStream {
    // Global nonempty application payloads. Metadata counts the console
    // broadcast of settings, bands and topology. No transport or votes.
    std::size_t bytes = 0, packets = 0, metadataBytes = 0, metadataPackets = 0;
    std::size_t blocks = 0, peakRows = 0, peakValues = 0;
};

class GroupCheckpoint {
public:
    // Stream whole cells, reducing the row count for wide spectra.
    // A single row is indivisible even if wider than targetValues.
    static constexpr std::size_t blockRows = 256, targetValues = 4096;
    using Review = std::function<bool(GroupOwner const &)>;

    // All sites call in the same order, outside advance and regrid.
    // Set amr.distributed=true on every run for a changed site count.
    // Uniform native x slabs are recut for the destination partition.
    // An optional final CSV and checkpoint share the same row stream.
    static GroupStream save(GroupToken key, std::string const &path,
        RunHistory const *history = nullptr, std::string const &csv = {});

    // key=0 for a cold open. Each live replacement needs a fresh token.
    // The optional local review sees the rebuilt state before publication.
    static GroupStream load(GroupToken key, GroupToken next, GroupSetup const &expected,
        std::string const &path, double finalTime, Review const &review = {}, RunHistory *history = nullptr);
};

}    // namespace fld
