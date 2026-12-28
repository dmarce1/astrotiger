// Private coarse-cell follow-up for the tagged W8 current sheet.
#pragma once

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <exception>
#include <stdexcept>
#include <vector>

#include "amr_mhd_retry.hpp"

namespace sheet_retry {

using namespace volume_retry;

struct Audit {
    double native = 1, mortar = 1;
    size_t nativeCount = 0, mortarCount = 0;
};

// The fixed sheet tags refine the two rightmost columns in each group of
// four. Each remaining coarse cell touches exactly one fine-facing x face,
// including at the periodic seam. Check every leaf before using this fact.
inline void validate(Grid const &grid) {
    if (!grid.useCT() || grid.baseWidth() != 8 || grid.maxLevel() != 1 ||
        amr::refinementRatio() != 2 || grid.cells() != 2304 || grid.coarseFineFaces() != 1024)
        throw std::runtime_error("unexpected sheet hierarchy");
}

inline void traceReport(size_t p, int c, int side, Margin const &native,
    Subfaces const &face, State const &mean) {
    std::fprintf(stderr, "Restored coarse=%zu/%d side=%d q=%d rho=%.12g p=%.12g "
        "anchor=%.12g mean=%.12g\n", p, c, side, native.node, native.density,
        native.pressure, native.anchor, mean.getPressure());
    for (int half = 0; half < 4; ++half) {
        auto const v = sampleMargin(face.values, mean, 16 * half, 16 * (half + 1));
        std::fprintf(stderr, "Subface half=%d q=%d rho=%.12g p=%.12g anchor=%.12g\n",
            half, v.node % 16, v.density, v.pressure, v.anchor);
    }
}

// Check each native node and every incident coarse trace. With a proposal,
// stage only nonconstant energy modes. No edits are visible during the scan.
struct Proposal {
    std::vector<Edit> &edits;
    Report &attempt;
};

inline Audit inspect(Grid const &grid, Proposal *proposal = nullptr, bool diagnose = false) {
    validate(grid);
    Audit audit;
    for (size_t p = 0; p < grid.size(); ++p) {
        auto const &[level, box] = grid.region(p);
        auto const &state = grid.state(p);
        forEach(box, [&](auto const &x) {
            if ((x[0] / (1 << level) % 4 >= 2) != (level == 1))
                throw std::runtime_error("unexpected sheet refinement column");
            int const c = int(box.flatten(x));
            State mean;
            for (int f = 0; f < 9; ++f)
                mean[f] = state[f][0][c];
            if (!mean.sanityCheck() || !(mean.getPressure() > 0) || !std::isfinite(mean.getPressure()))
                throw std::runtime_error("invalid sheet mean");
            Fluid u;
            for (size_t f = 0; f < u.size(); ++f)
                for (size_t m = 0; m < u[f].size(); ++m)
                    u[f][m] = state[f][m][c];
            auto const b = curl(grid, p, c);
            auto volume = magnetic(b);
            auto const native = margin(u, volume, mean);
            if (!(native.minimum > 0))
                throw std::runtime_error("invalid native sheet node");
            audit.native = std::min(audit.native, native.pressure);
            audit.nativeCount += 64;
            if (level)
                return;

            Subfaces face{x[0] % 4 == 0 ? -1 : 1};
            for (int f = 0; f < 5; ++f)
                face.fluid(f, u[f]);
            face.field(b);
            auto const mortar = sampleMargin(face.values, mean);
            if (!(mortar.minimum > 0))
                throw std::runtime_error("invalid coarse sheet trace");
            audit.mortar = std::min(audit.mortar, mortar.pressure);
            audit.mortarCount += 64;
            // R6 rejected the next stage at patch 1 cell 7, native node 31.
            if (diagnose && p == 1 && c == 7)
                traceReport(p, c, face.side, native, face, mean);
            if (!proposal)
                return;
            double const old = std::min(native.pressureRatio, mortar.pressureRatio);
            if (old > Margin::sheetThreshold || !project(u[4], volume, mean, &face))
                return;
            auto const next = margin(u, volume, mean);
            face.fluid(4, u[4]);
            auto const trace = sampleMargin(face.values, mean);
            if (!(std::min(next.minimum, trace.minimum) > Margin::threshold) ||
                !(std::min(next.pressureRatio, trace.pressureRatio) > old))
                return;
            auto &[edits, attempt] = *proposal;
            edits.push_back({p, c, u[4]});
            ++attempt.coarseCells;
            attempt.minBefore = std::min({attempt.minBefore, native.minimum, mortar.minimum});
            attempt.minAfter = std::min({attempt.minAfter, next.minimum, trace.minimum});
        });
    }
    if (audit.nativeCount != 2304 * 64 || audit.mortarCount != 1024 * 16)
        throw std::runtime_error("incomplete sheet quadrature");
    return audit;
}

// Give the unmodified fine-only control the first opportunity. Its failed
// second call has already swapped the fine energies back. Make exactly
// one additional attempt, only if there are also eligible coarse cells.
inline double advance(Grid &grid, Report &report, Report const &failed,
    auto const &step, bool diagnose) {
    std::exception_ptr rejection;
    try {
        return volume_retry::advance(grid, report, step, Trigger::sheetPressure);
    } catch (std::runtime_error const &e) {
        if (e.what() != veto)
            throw;
        rejection = std::current_exception();
    }
    Report attempt = report;
    auto edits = propose(grid, attempt, Trigger::sheetPressure);
    Proposal proposal{edits, attempt};
    inspect(grid, &proposal, diagnose);
    if (attempt.coarseCells == report.coarseCells)
        std::rethrow_exception(rejection);
    ++attempt.coarseRetries;
    attempt.bytes += failed.bytes;
    attempt.buffers += failed.buffers;
    attempt.remote += failed.remote;
    attempt.faces += failed.faces;
    attempt.mixed += failed.mixed;
    attempt.vetoBytes += failed.bytes;
    attempt.vetoBuffers += failed.buffers;
    return applyEdits(grid, report, attempt, edits, step);
}

}    // namespace sheet_retry
