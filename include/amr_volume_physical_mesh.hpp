#pragma once

#include <algorithm>
#include <stdexcept>
#include <string_view>
#include <utility>
#include <vector>

#include "amr_planar_step.hpp"

namespace amr::volume_physical {

inline constexpr Topology<3> boundaries(std::string_view name) {
    if (name == "double_mach_3d" || name == "keplerian_disk_3d") return physical::machTopology<3>;
    return name == "rayleigh_taylor_3d" ? physical::rtTopology<3> : physical::topology<3>;
}

inline constexpr int aspect(std::string_view name) {
    return name == "double_mach_3d" ? 4 : 1;
}

// The tetrahedral and spherical cuts are invariant under axis swaps.
// The spherical Noh shock reaches r = t/3 = 1/5 at the native end time
// (Sutherland 2010, section 7.3, Table 19). Shorter runs use the same mesh.
inline std::vector<PatchBox<3>> layout(int w, std::string_view name) {
    if (name == "keplerian_disk_3d") return physical::diskLayout<3>(w);
    if (name == "double_mach_3d") {
        if (w > 32) throw std::invalid_argument("Double Mach volume width exceeds 32");
        return physical::machLayout<3>(w);
    }
    auto const& a = getOptions().amr;
    int const b = a.blockSize;
    bool const noh = name == "noh_3d";
    bool const rt = name == "rayleigh_taylor_3d";
    if ((!noh && !rt && name != "implosion_3d") || w < 4 || a.levels < 0 || a.levels > 1 ||
        a.ratio != 2 || !fitsHierarchy<3>(w, a.levels, 128) || b < 2 || b % 2 || w % b)
        throw std::invalid_argument("Invalid physical volume hierarchy");

    std::vector<std::vector<PointD<3>>> tags(a.levels);
    if (a.levels && rt) {
        // Refine the blocks touching the density jump across every x,z
        // column. All coarse/fine faces then have a common vertical
        // coordinate, including at the periodic seams.
        for (int j = (w / 2 - 1) / b * b; j <= w / 2; j += b)
            for (int i = 0; i < w; i += b)
                for (int k = 0; k < w; k += b)
                    tags[0].push_back({i, j, k});
    } else if (a.levels) {
        // Twice the minimum distance from the centre to a block, in
        // base-cell units. All cuts use integer arithmetic.
        auto const square = [=](int i) {
            int const d = std::max({0, 2 * i - w, w - 2 * (i + b)});
            return d * d;
        };
        for (int i = 0; i < w; i += b)
            for (int j = 0; j < w; j += b)
                for (int k = 0; k < w; k += b) {
                    bool const refine = noh ? 25 * (square(i) + square(j) + square(k)) < 4 * w * w :
                                              2 * (i + j + k) < w;
                    if (refine) tags[0].push_back({i, j, k});
                }
    }
    return makeLayout<3>(w, std::move(tags), LayoutMode::octree, b, boundaries(name));
}

}    // namespace amr::volume_physical
