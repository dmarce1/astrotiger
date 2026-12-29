#pragma once

#include <cstdint>

namespace fld {

// The radiation_fld driver preserves its original energy budget on resume.
// Private solver snapshots without this history cannot start a public run.
struct RunHistory {
    double initialMean = 0;
    std::uint64_t changes = 0;
};

}    // namespace fld
