// Single-block Silo snapshots and their VisIt time series.
#pragma once

#include <array>
#include <charconv>
#include <cstddef>
#include <filesystem>
#include <fstream>
#include <iterator>
#include <memory>
#include <stdexcept>
#include <string>
#include <string_view>
#include <system_error>
#include <type_traits>
#include <valarray>
#include <vector>

#include <silo.h>

namespace visualization {

inline void recordFrame(
    std::string const& index, std::string const& frame, int cycle, bool restart) {
    constexpr char kHeader[] = "!NBLOCKS 1";
    bool append = cycle != 0 && std::filesystem::exists(index);
    if (append && restart) {
        // Keep complete frames preceding the checkpoint, even if its frame was never written.
        std::ifstream input(index);
        if (!input) {
            throw std::runtime_error("Cannot read VisIt series " + index);
        }
        std::string entry;
        std::streamoff keep = 0;
        if (std::getline(input, entry) && !input.eof() && entry == kHeader) {
            keep = input.tellg();
            auto const prefix = std::filesystem::path(index).stem().string() + ".";
            while (std::getline(input, entry) && !input.eof() && entry.starts_with(prefix)) {
                int previous;
                auto const end = entry.data() + entry.size();
                auto const [suffix, error] =
                    std::from_chars(entry.data() + prefix.size(), end, previous);
                if (error != std::errc{} || previous >= cycle ||
                    std::string_view(suffix, end) != ".silo") {
                    break;
                }
                keep = input.tellg();
            }
        }
        if (input.bad() || keep < 0) {
            throw std::runtime_error("Cannot read VisIt series " + index);
        }
        std::filesystem::resize_file(index, keep);
        append = keep != 0;
    }
    std::ofstream output(index, append ? std::ios::app : std::ios::trunc);
    if (!append) {
        output << kHeader << '\n';
    }
    output << frame << '\n';
    output.close();
    if (!output) {
        throw std::runtime_error("Cannot write VisIt series " + index);
    }
}

template <int dimensions, int width, typename T>
void writeSilo(std::string const& base, int cycle, double time, T h, auto const& fields,
    std::vector<std::string> const& names, bool restart = false) {
    static_assert(dimensions >= 1 && dimensions <= 3);
    static_assert(std::is_same_v<T, float> || std::is_same_v<T, double>);
    constexpr int kType = std::is_same_v<T, float> ? DB_FLOAT : DB_DOUBLE;
    auto const filename = base + "." + std::to_string(cycle) + ".silo";
    // Keep the indexed snapshot intact until all fields and the file
    // itself have closed. Never remove an existing temporary file.
    struct PendingFrame {
        std::string path;
        bool owned = false;
        ~PendingFrame() {
            if (owned) {
                std::error_code ignored;
                std::filesystem::remove(path, ignored);
            }
        }
    } pending{filename + ".tmp"};
    // Reserve the path ourselves. Some Silo HDF5 builds reject
    // DB_NOCLOBBER even when the file does not yet exist.
    if (!std::ofstream(pending.path, std::ios::noreplace)) {
        throw std::runtime_error("Cannot create temporary Silo output " + pending.path);
    }
    pending.owned = true;
    std::unique_ptr<DBfile, decltype(&DBClose)> file(
        DBCreate(pending.path.c_str(), DB_CLOBBER, DB_LOCAL, "AstroTiger", DB_HDF5), DBClose);
    std::unique_ptr<DBoptlist, decltype(&DBFreeOptlist)> options(DBMakeOptlist(3), DBFreeOptlist);
    // Silo's column-major convention puts the last physical axis at unit stride.
    int order = DB_COLMAJOR;
    if (!file || !options || DBAddOption(options.get(), DBOPT_MAJORORDER, &order) < 0 ||
        DBAddOption(options.get(), DBOPT_CYCLE, &cycle) < 0 ||
        DBAddOption(options.get(), DBOPT_DTIME, &time) < 0) {
        throw std::runtime_error("Cannot initialize Silo output " + filename);
    }

    std::array<T, width + 1> axis;
    for (int i = 0; i <= width; ++i) {
        axis[i] = T(i) * h;
    }
    std::array<void const*, dimensions> coordinates;
    coordinates.fill(axis.data());
    std::array<int, dimensions> shape;
    shape.fill(width + 1);
    if (DBPutQuadmesh(file.get(), "mesh", nullptr, coordinates.data(), shape.data(), dimensions,
            kType, DB_COLLINEAR, options.get()) < 0) {
        throw std::runtime_error("Cannot write Silo mesh in " + filename);
    }

    shape.fill(width);
    for (size_t field = 0; field < fields.size(); ++field) {
        for (size_t mode = 0; mode < fields[field].size(); ++mode) {
            auto const name = names.at(field) + "_" + std::to_string(mode);
            if (DBPutQuadvar1(file.get(), name.c_str(), "mesh", std::begin(fields[field][mode]),
                    shape.data(), dimensions, nullptr, 0, kType, DB_ZONECENT, options.get()) < 0) {
                throw std::runtime_error("Cannot write " + name + " in " + filename);
            }
        }
    }
    if (DBClose(file.release()) < 0) {
        throw std::runtime_error("Cannot close Silo output " + filename);
    }
    std::filesystem::rename(pending.path, filename);
    pending.owned = false;
    recordFrame(base + ".visit", std::filesystem::path(filename).filename(), cycle, restart);
}

}    // namespace visualization
