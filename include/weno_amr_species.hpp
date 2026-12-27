// Partial densities use the same patch geometry and predictor times as gas.
#pragma once

#include <array>
#include <cstddef>
#include <vector>

#include "ader.hpp"
#include "amr_exchange.hpp"
#include "amr_transfer.hpp"
#ifdef ASTROTIGER_CUDA
#include "cuda_weno.hpp"
#endif
#include "species.hpp"
#include "weno.hpp"

namespace amr::weno_detail {

inline species::Field &partial(species::Block &b) {
    return b.started || b.remote ? b.trial : static_cast<species::Field &>(b);
}

template <int D, bool aderStep>
auto predictedPartial(species::Block &b, int s, size_t cell, auto w) {
    constexpr int modes = kModeSize<D, 3>;
    if (!w.k0 && !w.k1)
        return partial(b).template load<double, modes>(s, cell);
    if constexpr (aderStep) {
        auto const q = b.increments[0].template load<double, kModeSize<D + 1, 3>>(s, cell);
        std::array<double, modes> result;
        for (int m = 0; m < modes; ++m)
            result[m] = w.aderMode(m, [&](int j) { return q[j]; });
        return result;
    } else {
        auto result = b.initial().template load<double, modes>(s, cell);
        for (int j = 0; j < 2; ++j) {
            double const weight = j ? w.k1 : w.k0;
            if (weight) {
                auto const k = b.increments[j].template load<double, modes>(s, cell);
                for (int m = 0; m < modes; ++m)
                    result[m] += weight * k[m];
            }
        }
        return result;
    }
}

// Store one padded plane at a time, independent of the number of tracers.
// A field is only read through its mean on the level being reconstructed.
template <int D, bool aderStep>
void patchSpecies(size_t p, double h, int count, auto const &layout, auto const &halo,
    auto const &stage, auto const &block) {
    auto &field = partial(block(p));
    auto const &box = layout[p].box;
    auto const padded = box.pad(1);
    std::vector<double> means(padded.volume());
    for (int s = 0; s < count; ++s) {
        auto const fill = [&](GhostD<D> const &g) {
            auto const [q, j] = g.donors[0];
            auto &mean = means[padded.flatten(g.point)];
            if (g.count > 1) {
                auto const w = stage.fine();
                double const fraction = 1. / g.count;
                mean = 0;
                for (int i = 0; i < g.count; ++i) {
                    auto const [r, k] = g.donors[i];
                    auto &b = block(r);
                    double const v = w.k0 || w.k1 ? predictedPartial<D, aderStep>(b, s, k, w)[0] :
                        partial(b).density[s * b.cells + k];
                    mean += v * fraction;
                }
            } else if (g.child >= 0) {
                auto const values = predictedPartial<D, aderStep>(
                    block(q), s, j, stage.coarse(layout[q].level));
                mean = prolong<D, 3>(values, g.child)[0];
            } else {
                mean = partial(block(q)).density[s * block(q).cells + j];
            }
        };
        for (auto const &side : halo.faces)
            for (auto const &g : side)
                fill(g);
        for (auto const &g : halo.corners)
            fill(g);
        forEach(box, [&](auto const &x) {
            means[padded.flatten(x)] = field.density[s * field.cells + box.flatten(x)];
        });
#ifdef ASTROTIGER_CUDA
        if (astro_cuda::enabled(field.density.size())) {
            auto const a = astro_cuda::weno::layout<D, 3>(box, true, 1, h);
            astro_cuda::weno::execute<D, 3>(a, means.data(),
                field.higher.data() + s * field.cells * a.rows);
            continue;
        }
#endif
        forEach(box, [&](auto const &x) {
            auto const q = weno::reconstruct<double, D, 3>([&](auto offset) {
                for (int d = 0; d < D; ++d)
                    offset[d] += x[d];
                return means[padded.flatten(offset)];
            }, h);
            auto const i = box.flatten(x);
            for (size_t m = 1; m < q.size(); ++m)
                field.higher[(s * (q.size() - 1) + m - 1) * field.cells + i] = q[m];
        });
    }
}

}    // namespace amr::weno_detail
