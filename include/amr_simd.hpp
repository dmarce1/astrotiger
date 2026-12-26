// Contiguous work within one grid, cell or mortar. Face adjacency and
// coarse/fine updates remain ordered by the exchange plan.
#pragma once

#include <algorithm>
#include <array>
#include <cstddef>
#include <experimental/simd>
#include <type_traits>
#include <valarray>

#include "box.hpp"
#include "simd.hpp"

namespace amr::simd_detail {

template <typename State>
inline State loadNode(auto const &values, size_t q) {
    State u;
    for (int f = 0; f < State::fieldCount(); ++f)
        u[f] = cell_simd::load<typename State::value_type>(&values[f][q]);
    return u;
}

inline void storeNode(auto &values, size_t q, auto const &u) {
    for (size_t f = 0; f < u.size(); ++f)
        cell_simd::store(&values[f][q], u[f]);
}

// The two traces are field-major even on hanging faces. Reuse the left
// trace as output when the caller no longer needs it.
template <template <typename> class State, typename T, size_t count, size_t fields>
inline void faceFlux(std::array<std::array<T, count>, fields> &flux,
    std::array<std::array<T, count>, fields> const &left,
    std::array<std::array<T, count>, fields> const &right, auto const &solve) {
    cell_simd::forEachPack<T, count>([&]<typename V>(size_t q) {
        auto const l = loadNode<State<V>>(left, q);
        auto const r = loadNode<State<V>>(right, q);
        storeNode(flux, q, solve(l, r, q));
    });
}

inline void update(auto &values, auto const &saved, auto const &rates, double dt, double weight) {
    forEachSimd<double>(Box<1, size_t>(values.size()), [&]<typename V>(auto const &point) {
        size_t const i = point[0];
        auto const base = cell_simd::load<V>(&saved[i]);
        auto const value = cell_simd::load<V>(&values[i]);
        auto const rate = cell_simd::load<V>(&rates[i]);
        cell_simd::store(&values[i], base + weight * ((value - base) + dt * rate));
    });
}

// A uniform grid uses one separable pass per axis. Within each span the
// first and last slices wrap or clamp, and all other neighbors are contiguous.
// Alternate distinct scratch rows so every lane reads the preceding pass.
template <typename T>
inline void directionalMaximum(std::valarray<T> const &energy, std::valarray<T> &maximum,
    size_t width, size_t stride, bool physical) {
    if (width <= 1) {
        maximum = energy;
        return;
    }
    size_t const span = width * stride;
    size_t const wrap = physical ? stride : span;
    auto const sweep = [&](size_t first, size_t lo, size_t hi, size_t length) {
        forEachSimd<T>(Box<1, size_t>(length), [&]<typename V>(auto const &point) {
            using std::max;
            auto const i = point[0];
            auto const neighbors =
                max(cell_simd::load<V>(energy, lo + i), cell_simd::load<V>(energy, hi + i));
            cell_simd::store(maximum, first + i, max(cell_simd::load<V>(energy, first + i), neighbors));
        });
    };
    for (size_t i = 0; i < energy.size(); i += span) {
        sweep(i, i + wrap - stride, i + stride, stride);
        sweep(i + stride, i, i + 2 * stride, span - 2 * stride);
        sweep(i + span - stride, i + span - 2 * stride, i + span - wrap, stride);
    }
}

// Include the one-cell halo filled from the coarse and fine donors. The
// contiguous dimension of a small octree patch can be shorter than a pack.
template <int D>
inline void energyMaximum(Box<D, int> const &box, std::valarray<double> const &energy,
    std::valarray<double> &maximum) {
    static_assert(D == 2 || D == 3);
    using Native = std::experimental::native_simd<double>;
    auto const padded = box.pad(1);
    auto const stride = padded.strides();
    forEachSimd<Native::size()>(box, [&]<int width>(auto const &x) {
        using V = std::conditional_t<width == 1, double,
            std::experimental::resize_simd_t<width, Native>>;
        using std::max;
        auto const center = padded.flatten(x);
        V value(0);
        for (int layer = 2 - D; layer <= D - 2; ++layer) {
            auto const plane = center + layer * stride[0];
            for (int j = -1; j <= 1; ++j) {
                auto const row = plane + j * stride[D - 2];
                for (int k = -1; k <= 1; ++k)
                    value = max(value, cell_simd::load<V>(energy, row + k));
            }
        }
        cell_simd::store(maximum, box.flatten(x), value);
    });
}

}    // namespace amr::simd_detail
