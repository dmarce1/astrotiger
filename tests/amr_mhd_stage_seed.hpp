// Same-build scratch for the fixed W8 sheet. Keep production restart
// formats independent of the step-201 and step-237 comparison boundaries.
#pragma once

#include <cstddef>
#include <fstream>
#include <stdexcept>
#include <utility>
#include <vector>

#include "amr_mhd_sheet.hpp"

namespace sheet_seed {

using volume_retry::Grid;
struct Snapshot {
    char const *file;
    double time;
};
inline constexpr Snapshot initial{"sheet201.bin", 0.069380353886703341};
inline constexpr Snapshot transferred{"sheet237.bin", 0.076630425477739544};

inline void save(Grid const &grid, double time, Snapshot snapshot = initial) {
    sheet_retry::validate(grid);
    if (time != snapshot.time)
        throw std::runtime_error("changed sheet endpoint");
    std::ofstream out;
    out.exceptions(std::ios::failbit | std::ios::badbit);
    out.open(snapshot.file, std::ios::binary | std::ios::noreplace);
    auto const write = [&](auto const &value) {
        out.write(reinterpret_cast<char const *>(&value), sizeof(value));
    };
    write(time);
    for (size_t p = 0; p < grid.size(); ++p) {
        for (auto const &field : grid.state(p))
            for (auto const &mode : field)
                for (double x : mode)
                    write(x);
        for (auto const &a : grid.potential(p))
            write(a);
    }
    out.close();
}

inline double load(Grid &grid, Snapshot snapshot = initial) {
    sheet_retry::validate(grid);
    std::ifstream in;
    in.exceptions(std::ios::failbit | std::ios::badbit);
    in.open(snapshot.file, std::ios::binary);
    auto const read = [&](auto &value) {
        in.read(reinterpret_cast<char *>(&value), sizeof(value));
    };
    double time;
    read(time);
    if (time != snapshot.time)
        throw std::runtime_error("wrong sheet seed time");
    Grid::Layout layout;
    std::vector<Grid::Fields> fields(grid.size());
    Grid::Potentials potential(grid.size());
    layout.reserve(grid.size());
    for (size_t p = 0; p < grid.size(); ++p) {
        layout.push_back(grid.region(p));
        auto const n = grid.region(p).box.volume();
        for (auto &field : fields[p])
            for (auto &mode : field) {
                mode.resize(n);
                for (double &x : mode)
                    read(x);
            }
        potential[p].resize(n);
        for (auto &a : potential[p])
            read(a);
    }
    if (in.peek() != std::ifstream::traits_type::eof())
        throw std::runtime_error("trailing sheet seed data");
    grid.restore(layout, fields, true, grid.background(), std::move(potential));
    sheet_retry::inspect(grid);
    return time;
}

}    // namespace sheet_seed
