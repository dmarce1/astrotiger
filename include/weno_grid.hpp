// Cartesian WENO on a uniform block or an AMR patch with transferred means.
#pragma once

#include <array>
#include <cstddef>
#include <type_traits>

#include "box.hpp"
#ifdef OCTOII_CUDA
#include "cuda_weno.hpp"
#endif
#include "weno.hpp"

namespace weno {

// Apply the existing boundary law to the zeroth coefficient. At a corner
// the second reflection acts on the first one.
template <typename T, int D, template <typename> class State>
T exterior(auto const& input, auto const& domain, int field, size_t cell,
    std::array<int, D> const& side, T dx) {
    State<std::array<T, 1>> edge;
    for (int f = 0; f < State<T>::fieldCount(); ++f)
        edge[f][0] = input[f][0][cell];
    for (int d = 0; d < D; ++d) {
        if (side[d]) {
            auto const powers = [](int) { return std::array<int, D>{}; };
            if constexpr (requires { domain.ghost(edge, d, side[d], dx, 1, powers); })
                domain.ghost(edge, d, side[d], dx, 1, powers);
            else
                domain.ghost(edge, d, side[d], dx, 1);
        }
    }
    return edge[field][0];
}

// Only means are read. Uniform blocks may write the higher coefficients
// in place. For patches the caller supplies one full halo including corners.
template <typename T, int D, int N, Degree G, int Width, bool Physical,
    template <typename> class State>
void block(Box<D, int> const& interior, T dx, auto const& domain, auto const& input,
    auto& output, auto const& ctField) {
    using Point = typename Box<D, int>::Point;
    auto const layout = Width ? interior : interior.pad(radius<N>);
    T const h = Width ? T(1) / T(Width) : dx;
#ifdef OCTOII_CUDA
    if constexpr (std::is_same_v<T, double> && D <= 3 && G == Degree::total &&
        (N == 2 || N == 3)) {
        if (astro_cuda::enabled(interior.volume())) {
            std::array<int, State<T>::fieldCount()> fields{};
            int count = 0;
            for (int f = 0; f < int(fields.size()); ++f)
                if (!ctField(f))
                    fields[count++] = f;
            if (!count)
                return;
            auto const a = astro_cuda::weno::layout<D, N>(interior, !Width || Physical, count, h);
            auto const pack = [&](double *dest) {
                if constexpr (!Width || !Physical) {
                    for (int j = 0; j < count; ++j)
                        std::copy_n(&input[fields[j]][0][0], a.inputs, dest + j * a.inputs);
                } else {
                    // Apply the domain law in the same axis order as exterior().
                    auto const padded = interior.pad(1);
                    forEach(padded, [&](Point const &ghost) {
                        Point point = ghost, side{};
                        bool outside = false;
                        for (int d = 0; d < D; ++d) {
                            if (point[d] < 0 || point[d] >= Width) {
                                if (domain.physical(d)) {
                                    side[d] = point[d] < 0 ? -1 : 1;
                                    point[d] = point[d] < 0 ? 0 : Width - 1;
                                    outside = true;
                                } else {
                                    point[d] = point[d] < 0 ? Width - 1 : 0;
                                }
                            }
                        }
                        size_t const i = interior.flatten(point);
                        for (int j = 0; j < count; ++j) {
                            int const f = fields[j];
                            dest[j * a.inputs + padded.flatten(ghost)] = outside ?
                                exterior<T, D, State>(input, domain, f, i, side, dx) : input[f][0][i];
                        }
                    });
                }
            };
            astro_cuda::weno::block<D, N>(a, pack,
                [&](int j, int m) { return &output[fields[j]][m][0]; });
            return;
        }
    }
#endif
    for (int f = 0; f < State<T>::fieldCount(); ++f) {
        if (ctField(f))
            continue;
        auto const& means = input[f][0];
        forEach(interior, [&](Point const& center) {
            auto const modes = reconstruct<T, D, N, G>([&](Point const& offset) {
                Point point;
                Point side{};
                bool physical = false;
                for (int d = 0; d < D; ++d) {
                    int x = center[d] + offset[d];
                    if constexpr (Width > 0) {
                        if (x < 0 || x >= Width) {
                            if constexpr (Physical) {
                                if (domain.physical(d)) {
                                    if constexpr (radius<N> > 1 &&
                                        requires { domain.ghostIndex(x, Width); }) {
                                        point[d] = domain.ghostIndex(x, Width);
                                        side[d] = x - point[d];
                                    } else {
                                        side[d] = x < 0 ? -1 : 1;
                                        point[d] = x < 0 ? 0 : Width - 1;
                                    }
                                    physical = true;
                                    continue;
                                }
                            }
                            x = (x % Width + Width) % Width;
                        }
                    }
                    point[d] = x;
                }
                size_t const cell = layout.flatten(point);
                if constexpr (Physical)
                    if (physical)
                        return exterior<T, D, State>(input, domain, f, cell, side, dx);
                return T(means[cell]);
            }, h);
            size_t const i = interior.flatten(center);
            for (size_t m = 1; m < modes.size(); ++m)
                output[f][m][i] = modes[m];
        });
    }
}

}    // namespace weno
