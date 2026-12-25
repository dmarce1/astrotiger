#pragma once

#include <cstddef>
#include <filesystem>
#include <iterator>
#include <stdexcept>
#include <string>
#include <system_error>
#include <utility>

namespace output_detail {

// Silo and HDF5 transfer the requested number of cells through a raw pointer.
inline auto* modeData(auto& mode, std::size_t cells) {
    if (std::size(mode) != cells) {
        throw std::runtime_error("Field mode size does not match the grid");
    }
    return std::begin(mode);
}

// Mark a temporary path as owned only after exclusive creation succeeds.
// On failure remove our partial file, leaving the last completed step intact.
struct PendingOutput {
    std::string const path;
    bool owned = false;

    explicit PendingOutput(std::string name) : path(std::move(name)) {}
    PendingOutput(PendingOutput const&) = delete;
    PendingOutput& operator=(PendingOutput const&) = delete;

    ~PendingOutput() {
        if (owned) {
            std::error_code ignored;
            std::filesystem::remove(path, ignored);
        }
    }

    void publish(std::string const& filename) {
        std::filesystem::rename(path, filename);
        owned = false;
    }
};

}    // namespace output_detail
