// FLD-specific, versioned checkpoint of one synchronized gray epoch.
#pragma once

#include <cstddef>
#include <cstdint>
#include <string>

#include "fld_owners.hpp"

namespace fld {

struct GrayStream {
    // Global logical field payloads between the console and remote owners,
    // excluding metadata, control votes and transport overhead.
    std::size_t bytes = 0, packets = 0, blocks = 0, peakRows = 0;
};

// The radiation_fld driver preserves its original energy budget on resume.
// Private solver snapshots without this history cannot start a public run.
struct GrayHistory {
    double initialMean = 0;
    std::uint64_t changes = 0;
};

class GrayCheckpoint {
    using Token = amr::distributed::MeshToken;

public:
    static constexpr std::size_t blockRows = 256;

    // Call collectively, with identical AMR options and no batch in flight.
    // Only the console opens the file. The key is never part of the file.
    // Either filename can be empty. Simultaneous CSV and checkpoint
    // output share the same bounded transfer of native leaf values.
    static GrayStream save(Token key, std::string const &path,
        GrayHistory const *history = nullptr, std::string const &csv = {});

    // Use key=0 for an empty slot. For a live slot, retain the old epoch
    // until all participants accept the complete replacement. Each attempt
    // needs a fresh next token. Only the ownership partition may differ.
    static GrayStream load(Token key, Token next, GraySetup const &setup,
        std::string const &path, double finalTime, GrayHistory *history = nullptr);
};

}    // namespace fld
