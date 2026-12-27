// Cell-average WENO on the MHD leaf mesh. The magnetic field in CT remains
// the curl of the shared potential, including at hanging faces. See Balsara
// (2009), arXiv:0811.2192, and Balsara et al. (2010), arXiv:1006.2146.
#pragma once

#include <array>
#include <cstddef>

#include "amr_mhd.hpp"
#ifdef ASTROTIGER_CUDA
#include "cuda_weno.hpp"
#endif
#include "weno.hpp"

namespace amr {

template <int D, int N>
void MHD<D, N>::reconstruct(int level, int tick) {
    // Same-level reads use only means, so patches can write modes in place.
    static_assert(weno::radius<N> == 1);
    constexpr Region<D> offsets(-1, 2);
    int const width = width_ * refinementPower(level);
    forPatches(size(), [&](int p) {
        if (region(p).level != level)
            return;
        auto const &box = region(p).box;
        auto &fields = u_[p];
#ifdef ASTROTIGER_CUDA
        if (astro_cuda::enabled(box.volume())) {
            std::array<int, F> fluid;
            int count = 0;
            for (int f = 0; f < F; ++f)
                if (!staggered(f))
                    fluid[count++] = f;
            auto const a = astro_cuda::weno::layout<D, N>(box, true, count, h(p));
            auto const pack = [&](double *data) {
                // Gather each donor once, including the periodic edges and
                // corners. Waiting parents supply their time-interpolated mean.
                auto const padded = box.pad(1);
                forEach(box, [&](Point const &x) {
                    auto const i = box.flatten(x);
                    auto const j = padded.flatten(x);
                    for (int k = 0; k < count; ++k)
                        data[k * a.inputs + j] = fields[fluid[k]][0][i];
                });
                for (auto const &side : subtract(padded, box))
                    forEach(side, [&](Point x) {
                        auto const j = padded.flatten(x);
                        for (int &i : x) {
                            if (i < 0)
                                i += width;
                            else if (i >= width)
                                i -= width;
                        }
                        auto const mean = neighborMean(level, x, tick);
                        for (int k = 0; k < count; ++k)
                            data[k * a.inputs + j] = mean[fluid[k]];
                    });
            };
            astro_cuda::weno::block<D, N>(a, pack,
                [&](int k, int m) { return &fields[fluid[k]][m][0]; });
            return;
        }
#endif
        forEach(box, [&](Point const &x) {
            auto const cell = box.flatten(x);
            auto const store = [&](int f, auto const &sample) {
                auto const a = weno::reconstruct<double, D, N>(sample, h(p));
                for (int m = 1; m < M; ++m)
                    fields[f][m][cell] = a[m];
            };
            bool inside = true;
            for (int d = 0; d < D; ++d)
                inside &= x[d] > box.lowerBound(d) && x[d] + 1 < box.upperBound(d);
            if (inside) {
                auto const stride = box.strides();
                for (int f = 0; f < F; ++f)
                    if (!staggered(f))
                        store(f, [&](Point const &offset) {
                            auto i = cell;
                            for (int d = 0; d < D; ++d)
                                i += stride[d] * offset[d];
                            return fields[f][0][i];
                        });
                return;
            }
            // The root already owns all patches for the shared flux solve.
            // Resolve even diagonal donors here, once for all components,
            // before dispatching independent interiors to HPX workers.
            std::array<State, ipow(3, D)> stencil;
            forEach(offsets, [&](Point const &offset) {
                Point y;
                for (int d = 0; d < D; ++d) {
                    y[d] = x[d] + offset[d];
                    if (y[d] < 0)
                        y[d] += width;
                    else if (y[d] >= width)
                        y[d] -= width;
                }
                stencil[offsets.flatten(offset)] = neighborMean(level, y, tick);
            });
            for (int f = 0; f < F; ++f)
                if (!staggered(f))
                    store(f, [&](Point const &offset) {
                        return stencil[offsets.flatten(offset)][f];
                    });
        });
    });
}

// Extend the SSPRK stage interpolation to all means needed by a mixed
// stencil. Each fine ghost uses a coarse polynomial, and each coarse ghost
// averages a full family of fine siblings. Include periodic edges and corners
// even in GLM, where no CT edge would otherwise mark them.
template <int D, int N>
void MHD<D, N>::extendWenoBands(Subcycling &work) const {
    auto const add = [&](Cell cell, int level, bool coarse) {
        auto &mask = work.mask[cell.patch][cell.index];
        unsigned char const bit = coarse ? 1 : 2;
        if (mask & bit)
            return;
        auto &band = work.bands[level];
        (coarse ? band.coarse : band.fine).push_back(cell);
        mask |= bit;
    };
    auto const wrap = [](Point x, int width) {
        for (auto &i : x) {
            if (i < 0)
                i += width;
            else if (i >= width)
                i -= width;
        }
        return x;
    };
    for (auto const &[level, box] : layout_) {
        int const width = width_ * refinementPower(level);
        for (auto const &side : subtract(box.pad(1), box))
            forEach(side, [&](Point const &ghost) {
                auto const x = wrap(ghost, width);
                int const source = region(plan_.locate(layout_, level, x).patch).level;
                if (source < level) {
                    auto const center = parent(x);
                    forEach(Region<D>(-1, 2), [&](Point y) {
                        for (int d = 0; d < D; ++d)
                            y[d] += center[d];
                        auto const c = plan_.locate(layout_, source, wrap(y, width / refinementRatio()));
                        if (region(c.patch).level == source)
                            add(c, source, true);
                    });
                } else if (source > level) {
                    for (int child = 0; child < refinementPower(D); ++child) {
                        auto const c = plan_.locate(layout_, level + 1, childPoint(x, child));
                        if (region(c.patch).level == level + 1)
                            add(c, level, false);
                    }
                }
            });
    }
    // The mask also selects inactive CT volumes and faces. Restore those
    // selections after borrowing the two donor bits for deduplication.
    for (auto const &band : work.bands) {
        for (size_t i = band.coarseTraces; i < band.coarse.size(); ++i) {
            auto const [p, c] = band.coarse[i];
            work.mask[p][c] &= ~1u;
        }
        for (size_t i = band.fineTraces; i < band.fine.size(); ++i) {
            auto const [p, c] = band.fine[i];
            work.mask[p][c] &= ~2u;
        }
    }
}

}    // namespace amr
