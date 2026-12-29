#pragma once

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <stdexcept>
#include <vector>

#include "amr_layout.hpp"
#include "options.hpp"

namespace amr::distributed {

template <int D, typename Owner = size_t>
std::vector<Owner> partition(std::vector<PatchBox<D>> const &layout, int levels,
    size_t count, bool subcycle, AmrPartition policy = getOptions().amr.partition) {
    static_assert(D >= 1 && D <= 3);
    if (!count || levels < 0 || levels > 14) {
        throw std::invalid_argument("Invalid AMR locality count or refinement depth");
    }
    // An equal number of updates per cycle can still leave one site doing
    // every fine-only tick. Split each occupied level on the same spatial
    // curve when enough patches exist to keep all sites active.
    bool const normalize = D == 3 && subcycle && policy != AmrPartition::morton;
    bool separate = normalize && policy == AmrPartition::level;
    struct Range {
        size_t patches = 0;
        std::uint64_t weight = 0;
    };
    std::array<Range, 15> ranges{};
    unsigned width = 0;
    for (auto const &[level, box] : layout) {
        if (level < 0 || level > levels || box.empty() ||
            !Region<D>(32768 / refinementPower(levels - level)).contains(box)) {
            throw std::invalid_argument("Patch outside the AMR Morton key range");
        }
        if (normalize) {
            for (int d = 0; d < D; ++d) {
                width = std::max(width, unsigned(box.upperBound(d)) * refinementPower(levels - level));
            }
            ++ranges[level].patches;
        }
    }
    if (separate) {
        for (auto const &range : ranges) {
            if (range.patches && range.patches < count) {
                // Otherwise different sparse levels can all leave the same
                // sites idle, even when there are enough patches in total.
                separate = false;
                break;
            }
        }
    }
    if (!separate) {
        ranges = {};
        ranges[0].patches = layout.size();
    }
    struct Item {
        std::uint64_t key, weight;
        size_t patch;
    };
    std::vector<Item> order;
    order.reserve(layout.size());
    for (size_t p = 0; p < layout.size(); ++p) {
        auto const &[level, box] = layout[p];
        int const group = separate ? level : 0;
        std::uint64_t key = std::uint64_t(group) << 48;
        for (int d = 0; d < D; ++d) {
            // A centre in finest-level half cells lies in [1, 2*width).
            // Scale to 16 bits so the highest Morton split bisects the
            // physical domain even when the width is not a power of two.
            unsigned x = (box.lowerBound(d) + box.upperBound(d)) * refinementPower(levels - level);
            if (normalize) {
                x = (x << 15) / width;
            }
            for (int b = 0; b < 16; ++b) {
                key |= std::uint64_t((x >> b) & 1u) << (D * b + d);
            }
        }
        auto const weight = std::uint64_t(box.volume()) * refinementPower(subcycle ? level : 0);
        order.push_back({key, weight, p});
        ranges[group].weight += weight;
    }
    std::sort(order.begin(), order.end(), [](Item const &a, Item const &b) {
        return a.key != b.key ? a.key < b.key : a.patch < b.patch;
    });
    std::vector<Owner> owners(order.size());
    size_t at = 0;
    for (auto const &range : ranges) {
        size_t const end = at + range.patches;
        size_t const used = std::min(count, range.patches);
        if (used && used - 1 > std::numeric_limits<Owner>::max())
            throw std::overflow_error("AMR owner exceeds locality index range");
        auto remaining = range.weight;
        for (size_t site = 0; site < used; ++site) {
            // Compare the doubled midpoint to the doubled mean. Only the
            // midpoint is integral, so truncate the mean after doubling.
            auto const twiceTarget = 2 * remaining / (used - site);
            std::uint64_t load = 0;
            // Cut at the closer side of the boundary patch. Keep at least
            // one patch available for each remaining active site.
            do {
                owners[order[at].patch] = Owner(site);
                load += order[at++].weight;
            } while (at < end - (used - site - 1) &&
                (site + 1 == used || 2 * load + order[at].weight <= twiceTarget));
            remaining -= load;
        }
    }
    return owners;
}

}    // namespace amr::distributed
