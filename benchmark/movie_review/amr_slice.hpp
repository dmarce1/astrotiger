// Rasterize cell averages and leaf refinement on the same XY cut.
#pragma once

#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstddef>
#include <fstream>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <vector>

#include "amr_layout.hpp"

namespace movie {

class Slice {
    int n;
    std::size_t plane;
    std::vector<float> data, horizontal;

public:
    explicit Slice(int width) : n(width), plane(std::size_t(n) * n), data(3 * plane) {}

    // z is in [0,1). Shared faces belong to the upper cell. The field callback
    // returns two scalars and, for MHD, Bx from that same leaf mean.
    std::vector<std::size_t> write(auto const &grid, double z, double time,
        std::string const &path, auto const &fields) {
        constexpr int dimensions = std::remove_cvref_t<decltype(grid)>::dimensions;
        static_assert(dimensions == 2 || dimensions == 3);
        static_assert(std::endian::native == std::endian::little);
        if (!(z >= 0 && z < 1) || grid.baseWidth() * amr::refinementPower(grid.maxLevel()) != n)
            throw std::invalid_argument("Slice geometry does not match the mesh");
        using Values = decltype(fields(grid.state(std::size_t{}), 0));
        static_assert(std::tuple_size_v<Values> == 2 || std::tuple_size_v<Values> == 3);
        constexpr bool magnetic = std::tuple_size_v<Values> == 3;
        if constexpr (magnetic)
            horizontal.resize(plane);
        std::fill(data.begin() + 2 * plane, data.end(), -1.f);
        std::vector<std::size_t> pixels(grid.maxLevel() + 1);
        for (std::size_t p = 0; p < grid.size(); ++p) {
            auto const &[level, box] = grid.region(p);
            if (level < 0 || level > grid.maxLevel())
                throw std::runtime_error("Invalid AMR level");
            int const scale = amr::refinementPower(grid.maxLevel() - level);
            int const k = int(z * n) / scale;
            if constexpr (dimensions == 3) {
                if (k < box.lowerBound(2) || k >= box.upperBound(2))
                    continue;
            }
            int const width = n / scale;
            for (int d = 0; d < dimensions; ++d)
                if (box.lowerBound(d) < 0 || box.upperBound(d) > width)
                    throw std::runtime_error("Leaf outside unit domain");
            auto const &state = grid.state(p);
            for (int i = box.lowerBound(0); i < box.upperBound(0); ++i) {
                for (int j = box.lowerBound(1); j < box.upperBound(1); ++j) {
                    std::array<int, dimensions> point{i, j};
                    if constexpr (dimensions == 3)
                        point[2] = k;
                    auto const values = fields(state, box.flatten(point));
                    auto const a = values[0], b = values[1];
                    if constexpr (magnetic) {
                        if (!std::isfinite(float(values[2])))
                            throw std::runtime_error("Nonfinite magnetic component");
                    }
                    if (!std::isfinite(float(a)) || !std::isfinite(float(b)))
                        throw std::runtime_error("Nonfinite AMR field");
                    for (int y = j * scale; y < (j + 1) * scale; ++y) {
                        for (int x = i * scale; x < (i + 1) * scale; ++x) {
                            auto const r = std::size_t(y) * n + x;
                            if (data[2 * plane + r] >= 0)
                                throw std::runtime_error("Overlapping AMR leaves");
                            if constexpr (magnetic)
                                horizontal[r] = float(values[2]);
                            data[r] = float(a);
                            data[plane + r] = float(b);
                            data[2 * plane + r] = float(level);
                            ++pixels[level];
                        }
                    }
                }
            }
        }
        if (std::find(data.begin() + 2 * plane, data.end(), -1.f) != data.end())
            throw std::runtime_error("Incomplete AMR slice");
        std::ofstream out;
        out.exceptions(std::ios::failbit | std::ios::badbit);
        out.open(path, std::ios::binary);
        out.write(reinterpret_cast<char const *>(&time), sizeof(time));
        out.write(reinterpret_cast<char const *>(data.data()), data.size() * sizeof(float));
        out.close();
        if constexpr (magnetic) {
            out.open(path + ".bx", std::ios::binary);
            out.write(reinterpret_cast<char const *>(&time), sizeof(time));
            out.write(reinterpret_cast<char const *>(horizontal.data()), plane * sizeof(float));
            out.close();
        }
        return pixels;
    }
};

}    // namespace movie
