// Fixed physical tiles on a plane. Only the pilot controls use L0.
#pragma once

#include <algorithm>
#include <stdexcept>
#include <string_view>
#include <utility>
#include <vector>

#include "amr_planar_step.hpp"

namespace amr::planar {

inline auto layout(int n, std::string_view name) {
    if (name == "keplerian_disk") return physical::diskLayout<2>(n);
    if (name == "double_mach") return physical::machLayout<2>(n);
    auto const& a = getOptions().amr;
    int const b = a.blockSize;
    bool const rt = name == "rayleigh_taylor";
    if (n < 4 || n > 256 || a.levels < 0 || a.levels > 1 || a.ratio != 2 ||
        b < 2 || b % 2 || n % b || (!rt && name != "noh" && name != "implosion"))
        throw std::invalid_argument("Invalid planar FV hierarchy");

    // Liska & Wendroff (2003), sections 4.5 and 4.7. Refine blocks touching
    // the initial diagonal cut, or the centered Noh shock path through t=.6.
    // The latter reaches radius 1/5 at that time. Use integer coordinates
    // so both selections commute with x/y interchange, even at tangencies.
    std::vector<std::vector<PointD<2>>> tags(a.levels);
    if (rt) {
        // Refine complete horizontal layers on both sides of the initial
        // density discontinuity. The coarse/fine faces are normal to gravity.
        if (a.levels) {
            int const below = (n / 2 - 1) / b * b, above = n / 2 / b * b;
            for (int i = 0; i < n; i += b) {
                tags[0].push_back({i, below});
                if (above != below) tags[0].push_back({i, above});
            }
        }
        return makeLayout<2>(n, std::move(tags), LayoutMode::octree, b, physical::rtTopology<2>);
    }
    if (a.levels) {
        auto const gap = [&](int x) { return std::max({0, x - n / 2, n / 2 - (x + b)}); };
        for (int i = 0; i < n; i += b) {
            for (int j = 0; j < n; j += b) {
                bool const diagonal = i + j <= n / 2 && i + j + 2 * b >= n / 2;
                bool const center = 25 * (gap(i) * gap(i) + gap(j) * gap(j)) <= n * n;
                if (name == "implosion" ? diagonal : center) tags[0].push_back({i, j});
            }
        }
    }
    return makeLayout<2>(n, std::move(tags), LayoutMode::octree, b, physical::topology<2>);
}

}    // namespace amr::planar
