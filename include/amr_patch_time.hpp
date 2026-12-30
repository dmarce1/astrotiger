// Local time stepping for an unpartitioned dyadic ADER hierarchy.
#pragma once

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <span>

#include "amr_exchange.hpp"

namespace amr::hydro_detail {

struct PatchInterval {
    double dt;
    int depth;
};

// Use the largest power-of-two multiple of the shortest CFL step that
// somebody can use. Quantize again after clipping the final interval.
// A temporal level is a subdivision count, independent of the cell width.
template <int D>
PatchInterval patchInterval(ExchangePlanD<D> const &plan, std::span<std::uint8_t> bins,
    double remaining, auto const &stable) {
    double shortest = remaining, longest = 0;
    for (std::size_t p = 0; p < bins.size(); ++p) {
        double const dt = stable(p);
        shortest = std::min(shortest, dt);
        longest = std::max(longest, dt);
    }
    // Refresh wave speeds after at most eight fine steps, even at extreme contrast.
    int depth = 0;
    while (depth < 3 && shortest * (2 << depth) <= longest &&
        shortest * (1 << depth) < remaining)
        ++depth;
    double const dt = std::min(remaining, shortest * (1 << depth));
    for (std::size_t p = 0; p < bins.size(); ++p) {
        int level = 0;
        double const limit = stable(p);
        while (level < depth && dt > limit * (1 << level))
            ++level;
        bins[p] = level;
    }
    // Enforce a single hanging midpoint on every stencil, including the
    // corner donors used by the dual-energy switch. Only shorten steps.
    // No patch adjacency graph or per-face work arrays are needed.
    if (depth > 1) {
        bool changed;
        do {
            changed = false;
            for (std::size_t p = 0; p < bins.size(); ++p) {
                auto const &halo = plan.halos[p];
                auto const balance = [&](auto const &ghosts) {
                    for (auto const &g : ghosts) {
                        for (int i = 0; i < g.count; ++i) {
                            auto &a = bins[p];
                            auto &b = bins[halo.donor(g, i).patch];
                            if (a + 1 < b) {
                                a = b - 1;
                                changed = true;
                            } else if (b + 1 < a) {
                                b = a - 1;
                                changed = true;
                            }
                        }
                    }
                };
                for (auto const &face : halo.faces)
                    balance(face);
                balance(halo.corners);
            }
        } while (changed);
    }
    // If the slowest patch was accelerated by a neighbor, synchronize at
    // the first common endpoint. Refresh the CFL limits and allow regridding
    // there instead of taking many steps on a stale wave-speed estimate.
    if (depth > 1) {
        int const first = *std::min_element(bins.begin(), bins.end());
        if (first) {
            for (auto &level : bins)
                level -= first;
            return {dt / (1 << first), depth - first};
        }
    }
    return {dt, depth};
}

}    // namespace amr::hydro_detail
