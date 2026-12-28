// One bounded experiment after a real terminal rejection. No change to
// the standard projection, its acceptance criteria or the CT solver.
#pragma once

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <stdexcept>

#include "amr_mhd_sheet.hpp"

namespace sheet_probe {

// An inadmissible intermediate polynomial returns a failed Margin with
// pressureRatio still set to its initializer. Report the actual minimum
// without letting this diagnostic participate in acceptance.
inline double reportedRatio(volume_retry::Margin const &margin, volume_retry::Nodes const &nodes,
    volume_retry::State const &mean) {
    if (margin.minimum > 0)
        return margin.pressureRatio;
    double lowest = mean.getPressure();
    for (size_t q = 0; q < nodes[0].size(); ++q) {
        volume_retry::State u{};
        for (int f = 0; f < 8; ++f)
            u[f] = nodes[f][q];
        if (!(u[3] > 0 && std::isfinite(u[3])))
            throw std::runtime_error("invalid intermediate density");
        double const pressure = u.getPressure();
        if (!std::isfinite(pressure))
            throw std::runtime_error("nonfinite intermediate pressure");
        lowest = std::min(lowest, pressure);
    }
    return lowest / mean.getPressure();
}

// The prior retry can edit other cells while a cold fine cell misses the
// pressure target within 32 iterations. Continue only those projections.
inline double retry(volume_retry::Grid &grid, volume_retry::Report &report,
    volume_retry::Report const &failed, auto const &step, bool extended = false) {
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
                    old.pressureRatio, reportedRatio(first, nodes, mean));
            }
            // Each block begins by checking the last iterate, including
            // the update made on iteration 32 of the preceding block.
            int const limit = extended ? 32 : 8;
            for (int block = 2; block <= limit; ++block) {
                bool const accepted = project(u[4], nodes, mean);
                auto const next = margin(u, nodes, mean);
                if (exhausted == 1)
                    std::fprintf(stderr, "Projection block=%d accepted=%d ratio=%.12g\n",
                        block, int(accepted), reportedRatio(next, nodes, mean));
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
