// Same-build scratch for the fixed W8 sheet. Keep production restart
// formats independent of this comparison at the step-201 boundary.
#pragma once

#include <cstddef>
#include <fstream>
#include <stdexcept>
#include <utility>
#include <vector>

#include "amr_mhd_sheet.hpp"

namespace sheet_seed {

using volume_retry::Grid;
inline constexpr double endpoint = 0.069380353886703341;

inline void save(Grid const &grid, double time) {
    sheet_retry::validate(grid);
    if (time != endpoint)
        throw std::runtime_error("changed step-201 endpoint");
    std::ofstream out;
    out.exceptions(std::ios::failbit | std::ios::badbit);
    out.open("sheet201.bin", std::ios::binary | std::ios::noreplace);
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

inline double load(Grid &grid) {
    sheet_retry::validate(grid);
    std::ifstream in;
    in.exceptions(std::ios::failbit | std::ios::badbit);
    in.open("sheet201.bin", std::ios::binary);
    auto const read = [&](auto &value) {
        in.read(reinterpret_cast<char *>(&value), sizeof(value));
    };
    double time;
    read(time);
    if (time != endpoint)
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
