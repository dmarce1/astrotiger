// Included only by the generated W8 CT restart diagnostic.
#pragma once

#include <cstddef>
#include <cstdio>
#include <cstring>
#include <stdexcept>

#include "amr_mhd_stage_seed.hpp"
#include "dg/dg_transforms.hpp"

namespace sheet_restart {

inline constexpr sheet_seed::Snapshot start{"sheet334.bin", 0.10001099685663899};
inline constexpr sheet_seed::Snapshot split{"sheet340.bin", 0.1007094104136148};

// Synchronized RK consumes the shared-face replies serially on the fine
// driver. Count only those faces, even when a stage later rolls back.
inline size_t faces = 0, mixed = 0;

inline void compare(auto const &received, auto const &local, int axis, int half) {
    for (int f = 0; f < 5; ++f) {
        auto const modal = dgAnalyze<double, 2, 3, Quadrature::gaussLobatto>(local[f]);
        static_assert(modal.size() == 6);
        if (std::memcmp(modal.data(), received[f].data(), sizeof(double) * modal.size()))
            throw std::runtime_error("remote fluid face differs");
    }
    for (int d = 0; d < 3; ++d)
        if (d != axis && std::memcmp(local[5 + d].data(), received[5 + d].data(), 16 * sizeof(double)))
            throw std::runtime_error("remote induction face differs");
    ++faces;
    mixed += half >= 0;
}

inline void audit(unsigned step, double time, sheet_seed::Grid const &grid,
    volume_retry::Report const &report, bool resumed) {
    if (faces != report.faces || faces % 768 || mixed != faces / 768 * 512)
        throw std::runtime_error("incomplete owner face audit");
    sheet_seed::save(grid, time, {"end.bin", time});
    std::fprintf(stderr, "Audit step=%u resumed=%d faces=%zu mixed=%zu values=%zu t=%.17g\n",
        step, int(resumed), faces, mixed, 62 * faces, time);
}

}    // namespace sheet_restart
