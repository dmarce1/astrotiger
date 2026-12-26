#pragma once

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <stdexcept>
#include <vector>

#include "amr_layout.hpp"

namespace amr::distributed {

template <int D>
std::vector<size_t> partition(std::vector<PatchBox<D>> const &layout, int levels,
    size_t count, bool subcycle) {
    static_assert(D >= 1 && D <= 3);
    if (!count || levels < 0 || levels > 14) {
        throw std::invalid_argument("Invalid AMR locality count or refinement depth");
    }
    // Weighted Morton order, using the patch centre in finest-level half cells.
    // Width <= 32768, so even a 3D key fits in 48 bits.
    struct Item {
        std::uint64_t key, weight;
        size_t patch;
    };
    std::vector<Item> order;
    order.reserve(layout.size());
    std::uint64_t remaining = 0;
    for (size_t p = 0; p < layout.size(); ++p) {
        auto const &[level, box] = layout[p];
        if (level < 0 || level > levels || box.empty() ||
            !Region<D>(32768 >> (levels - level)).contains(box)) {
            throw std::invalid_argument("Patch outside the AMR Morton key range");
        }
        std::uint64_t key = 0;
        for (int d = 0; d < D; ++d) {
            unsigned const x = (box.lowerBound(d) + box.upperBound(d)) << (levels - level);
            for (int b = 0; b < 16; ++b) {
                key |= std::uint64_t((x >> b) & 1u) << (D * b + d);
            }
        }
        auto const weight = std::uint64_t(box.volume()) << (subcycle ? level : 0);
        order.push_back({key, weight, p});
        remaining += weight;
    }
    std::sort(order.begin(), order.end(), [](Item const &a, Item const &b) {
        return a.key != b.key ? a.key < b.key : a.patch < b.patch;
    });
    std::vector<size_t> owners(order.size());
    size_t at = 0;
    size_t const used = std::min(count, order.size());
    for (size_t site = 0; site < used; ++site) {
        auto const target = remaining / (used - site);
        std::uint64_t load = 0;
        // Cut at the closer side of the boundary patch. Keep at least one
        // patch available for each remaining active site.
        do {
            owners[order[at].patch] = site;
            load += order[at++].weight;
        } while (at < order.size() - (used - site - 1) &&
            (site + 1 == used || (load < target && order[at].weight <= 2 * (target - load))));
        remaining -= load;
    }
    return owners;
}

}    // namespace amr::distributed
