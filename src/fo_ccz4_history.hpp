// Stage a complete history alongside the previous run. The stream must
// close before the temporary file is removed during exception unwinding.
#pragma once

#include <fstream>
#include <string>
#include <string_view>

#include "pending_output.hpp"

namespace fo_ccz4 {

class HistoryFile {
    std::string const name_;
    output_detail::PendingOutput pending_;
    std::ofstream out_;

public:
    HistoryFile(std::string_view problem, bool enabled)
      : name_(enabled ? std::string(problem) + ".csv" : std::string{}),
        pending_(name_ + ".tmp") {
        if (enabled) {
            out_.exceptions(std::ios::failbit | std::ios::badbit);
            out_.open(pending_.path, std::ios::noreplace);
            pending_.owned = true;
        }
    }

    std::ofstream *stream() {
        return out_.is_open() ? &out_ : nullptr;
    }

    void publish() {
        if (out_.is_open()) {
            out_.close();
            pending_.publish(name_);
        }
    }
};

} // namespace fo_ccz4
