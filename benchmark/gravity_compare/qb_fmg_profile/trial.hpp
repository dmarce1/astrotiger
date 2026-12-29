#pragma once

#include <algorithm>
#include <cmath>
#include <cstddef>

#include "trace.hpp"

namespace trial {

// Driver-owned controls. A joined phase uses one immutable weight.
// Keep the original point update as the exact control.
inline double before = 1., after = 1., scale = 1.;
inline bool collect = false;
inline wp::Packet defects;
inline double startup = 0., scanned = 0., firstRounds = 0., firstBytes = 0.;

inline double relax(double old, double value, double omega) {
    return omega == 1. ? value : old + omega * (value - old);
}

// Extra complete residual scans only in an untimed repeat. Sum squares
// independently on each rank. Keep the original convergence test intact.
template <bool isolated>
void record(auto const &level, double norm) {
    double total = 0., edge = 0., face = 0., peak = 0.;
    int const n = level.slabs.n;
    for (int i = 0; i < level.x.size(); ++i) {
        int const x = level.x.first + i;
        for (int j = 0; j < n; ++j) {
            for (int k = 0; k < n; ++k) {
                int const boundaries = int(!x || x == n - 1) +
                    int(!j || j == n - 1) + int(!k || k == n - 1);
                auto const p = level.at(i, j, k);
                double const defect = level.template stencil<isolated>(i, j, k, p) - 6 * level.phi[p];
                double const value = defect * defect;
                total += value;
                peak = std::max(peak, std::abs(defect));
                if (boundaries == 1) face += value;
                if (boundaries >= 2) edge += value;
            }
        }
    }
    double const denom = norm * norm;
    defects.insert(defects.end(), {total / denom, face / denom, edge / denom, peak / norm});
}

}    // namespace trial
