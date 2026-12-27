// Third-order finite-volume stencils on refined Cartesian patches.
#pragma once

#include <array>
#include <bit>
#include <cstddef>
#include <span>

#include "amr_distribution.hpp"
#include "amr_exchange.hpp"
#include "amr_halo_fields.hpp"
#include "amr_transfer.hpp"
#include "weno_amr_species.hpp"

namespace amr::weno_detail {

// A WENO stencil uses diagonal as well as face neighbors. Only a shared
// interface needs a Riemann trace. Mixed stencils also need dense output
// while the coarse patch waits, including on the far side of a fine block.
inline distributed::HydroPacket packet(distributed::HaloUse use, distributed::HydroTrace what,
    int level, int start, int modes) {
    using distributed::HaloUse;
    using enum distributed::HydroTrace;
    if (level < start)
        return {};
    unsigned const active = HaloUse::same | HaloUse::finer | (level > start ? HaloUse::coarser : 0);
    unsigned const stencil = (use.volume | use.corner) & active;
    bool const mixed = start >= 0 && (stencil & ~HaloUse::same);
    distributed::HydroPacket p;
    if (what == predictor || what == limitedStart || what == limited) {
        bool const waiting = what == predictor && start >= 0 && (stencil & HaloUse::finer);
        p.save = what == limitedStart && mixed;
        p.state = use.interface || waiting || p.save ? modes : 0;
        p.species = p.state != 0;
        p.speciesHistory = p.save;
    } else {
        bool const increment = what == rkFirst || what == rkSecond;
        p.state = (increment ? stencil & HaloUse::same : stencil) ? 1 : 0;
        p.history = increment && mixed ? modes : 0;
        p.species = p.state != 0;
        p.speciesHistory = p.history != 0;
    }
    return p;
}

// A parent P2 has zero mean on either half interval. For dyadic refinement
// only slopes and bilinear modes contribute beyond the mean.
template <int D>
inline constexpr auto childModes = [] {
    std::array<int, D * (D + 1) / 2> modes{};
    auto const &pairs = DgModeTable<double, D, 3>::pairs;
    int next = 0;
    for (int d = 0; d < D; ++d) {
        int const slope = pairs[d][0].high;
        modes[next++] = slope;
        for (int e = 0; e < d; ++e)
            modes[next++] = pairs[e][slope].high;
    }
    return modes;
}();

// The parent needs only the children's means, but a child needs the
// reconstructed parent. Finish the coarser level before descending. See
// Dumbser et al., https://arxiv.org/abs/1212.3585, sections 3.1.3 and 3.1.4.
template <int D, int fields>
void reconstructLevels(auto const &layout, distributed::Partition<D> *partition, int start,
    auto const &reconstruct, auto const &checked, auto const &state, int species,
    auto const &block) {
    // At larger ratios the pure quadratic modes also enter child means.
    static constexpr auto allModes = [] {
        std::array<int, kModeSize<D, 3> - 1> modes{};
        for (size_t i = 0; i < modes.size(); ++i)
            modes[i] = int(i) + 1;
        return modes;
    }();
    std::span<int const> const modes = refinementRatio() == 2 ?
        std::span<int const>(childModes<D>) : std::span<int const>(allModes);
    if (species < 2)
        species = 0;
    unsigned levels = 0;
    for (auto const &patch : layout)
        if (patch.level >= start)
            levels |= 1u << patch.level;
    while (levels) {
        int const level = std::countr_zero(levels);
        levels &= levels - 1;
        if (!partition || !levels) {
            reconstruct(level);
            continue;
        }
        // All owners, including empty ones, must agree before exchanging
        // traces. The caller checks the last level before its next exchange.
        checked([&] { reconstruct(level); });
        auto const length = [&](Cell c, distributed::HaloUse use) -> size_t {
            bool const parent = (use.volume | use.corner) & distributed::HaloUse::finer;
            return parent && layout[c.patch].level == level ?
                (fields + species) * modes.size() : 0;
        };
        partition->selectedHalos(length,
            [&](Cell c, distributed::HaloUse, auto const &transfer) {
                for (auto &row : state(c.patch))
                    for (int m : modes)
                        transfer(row[m][c.index]);
                if (species) {
                    constexpr int stride = kModeSize<D, 3> - 1;
                    auto &u = partial(block(c.patch));
                    for (int s = 0; s < species; ++s)
                        for (int m : modes)
                            transfer(u.higher[(s * stride + m - 1) * u.cells + c.index]);
                }
            }, nullptr);
    }
}

// The exchange plan already includes edges and corners for dual energy.
// Fill these too: a face-only stencil would lose the xy, xz and yz modes.
template <int D>
void fillGhostMeans(auto &result, auto const &global, auto const &halo,
    auto const &state, auto const &predict, auto const &stage, auto const &layout) {
    auto const fill = [&](GhostD<D> const &g) {
        auto const dst = global.flatten(g.point);
        auto const [q, j] = g.donors[0];
        for (int f = 0; f < int(result.size()); ++f) {
            auto &mean = result[f][0][dst];
            if (g.count > 1) {
                auto const weights = stage.fine();
                double const fraction = 1. / g.count;
                mean = 0;
                for (int c = 0; c < g.count; ++c) {
                    auto const donor = g.donors[c];
                    double const value = weights.k0 || weights.k1 ?
                        predict(donor, f, weights)[0] : state(donor.patch)[f][0][donor.index];
                    mean += value * fraction;
                }
            } else if (g.child >= 0) {
                auto const parent = predict(g.donors[0], f, stage.coarse(layout[q].level));
                mean = prolong<D, 3>(parent, g.child)[0];
            } else {
                mean = state(q)[f][0][j];
            }
        }
    };
    for (auto const &side : halo.faces)
        for (auto const &g : side)
            fill(g);
    for (auto const &g : halo.corners)
        fill(g);
}

}    // namespace amr::weno_detail
