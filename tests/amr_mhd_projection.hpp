// One bounded experiment after a real terminal rejection. No change to
// the standard projection, its acceptance criteria or the CT solver.
#pragma once

#include <algorithm>
#include <cstddef>
#include <cstdio>
#include <stdexcept>

#include "amr_mhd_sheet.hpp"

namespace sheet_probe {

// The prior retry can edit other cells while a cold fine cell misses the
// pressure target within 32 iterations. Continue only those projections.
inline double retry(volume_retry::Grid &grid, volume_retry::Report &report,
    volume_retry::Report const &failed, auto const &step) {
    using namespace volume_retry;
    Report attempt = report;
    auto edits = propose(grid, attempt, Trigger::sheetPressure);
    size_t const base = edits.size();
    size_t cold = 0, exhausted = 0;
    for (size_t p = 0; p < grid.size(); ++p) {
        if (grid.region(p).level != grid.maxLevel())
            continue;
        auto const &state = grid.state(p);
        for (int c = 0; c < grid.region(p).box.volume(); ++c) {
            State mean;
            Fluid u;
            for (int f = 0; f < 9; ++f)
                mean[f] = state[f][0][c];
            for (size_t f = 0; f < u.size(); ++f)
                for (size_t m = 0; m < u[f].size(); ++m)
                    u[f][m] = state[f][m][c];
            auto nodes = magnetic(curl(grid, p, c));
            auto const old = margin(u, nodes, mean);
            if (!(old.minimum > 0))
                throw std::runtime_error("invalid saved fine sample");
            if (old.pressureRatio > Margin::sheetThreshold)
                continue;
            ++cold;
            if (project(u[4], nodes, mean))
                continue;
            ++exhausted;
            auto const first = margin(u, nodes, mean);
            if (exhausted == 1) {
                std::fprintf(stderr, "Cold patch=%zu cell=%d level=%d q=%d p=%.12g anchor=%.12g "
                    "mean=%.12g ratio=%.12g ratio32=%.12g\n", p, c, grid.region(p).level,
                    old.node, old.pressure, old.anchor, mean.getPressure(),
                    old.pressureRatio, first.pressureRatio);
            }
            // Each block begins by checking the last iterate, including
            // the update made on iteration 32 of the preceding block.
            for (int block = 2; block <= 8; ++block) {
                bool const accepted = project(u[4], nodes, mean);
                auto const next = margin(u, nodes, mean);
                if (exhausted == 1)
                    std::fprintf(stderr, "Projection block=%d accepted=%d ratio=%.12g\n",
                        block, int(accepted), next.pressureRatio);
                if (!accepted)
                    continue;
                if (next.minimum > Margin::threshold && next.pressureRatio > old.pressureRatio) {
                    edits.push_back({p, c, u[4]});
                    attempt.minBefore = std::min(attempt.minBefore, old.minimum);
                    attempt.minAfter = std::min(attempt.minAfter, next.minimum);
                }
                break;
            }
        }
    }
    std::fprintf(stderr, "Probe cold=%zu original=%zu exhausted=%zu additional=%zu\n",
        cold, base, exhausted, edits.size() - base);
    if (edits.size() == base)
        return 0;

    attempt.bytes += failed.bytes;
    attempt.buffers += failed.buffers;
    attempt.remote += failed.remote;
    attempt.faces += failed.faces;
    attempt.mixed += failed.mixed;
    attempt.vetoBytes += failed.bytes;
    attempt.vetoBuffers += failed.buffers;
    auto const totals = grid.totals();
    double const div = grid.maxMagneticDivergence(), jump = grid.maxNormalJump();
    try {
        return applyEdits(grid, report, attempt, edits, [&] {
            sheet_retry::inspect(grid);
            if (grid.totals() != totals || div != grid.maxMagneticDivergence() ||
                    jump != grid.maxNormalJump())
                throw std::runtime_error("projection changed means or CT constraints");
            return step();
        });
    } catch (std::runtime_error const &e) {
        if (e.what() != veto)
            throw;
    }
    return 0;
}

}    // namespace sheet_probe
