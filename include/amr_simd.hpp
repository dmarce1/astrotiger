// Contiguous work within one grid, cell or mortar. Face adjacency and
// coarse/fine updates remain ordered by the exchange plan.
#pragma once

#include <algorithm>
#include <array>
#include <cstddef>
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

// Leave long modal rows to the compiler. The fixed CT potential blocks
// below benefit from explicit packs.
inline void update(std::valarray<double> &values, std::valarray<double> const &saved,
    std::valarray<double> const &rates, double dt, double weight) {
    for (size_t i = 0; i < values.size(); ++i)
        values[i] = saved[i] + weight * ((values[i] - saved[i]) + dt * rates[i]);
}

template <size_t count>
inline void update(std::array<double, count> &values, std::array<double, count> const &saved,
    std::array<double, count> const &rates, double dt, double weight) {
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
        for (size_t i = 0; i < length; ++i)
            maximum[first + i] = std::max(energy[first + i], std::max(energy[lo + i], energy[hi + i]));
    };
    for (size_t i = 0; i < energy.size(); i += span) {
        sweep(i, i + wrap - stride, i + stride, stride);
        sweep(i + stride, i, i + 2 * stride, span - 2 * stride);
        sweep(i + span - stride, i + span - 2 * stride, i + span - wrap, stride);
    }
}

// Store only the two face strips along each axis. The last-axis strips
// bookend each contiguous row, keeping shifted SIMD loads valid even
// for patches shorter than a pack. Other faces follow in axis order.
template <int D>
struct LimiterLayout {
    using Cells = Box<D, int>;
    Cells cells, rows;
    std::array<size_t, D> offset{};
    size_t count;

    explicit LimiterLayout(Cells const &box)
      : cells(box), rows(box.pad(D - 1, 1)), count(rows.volume()) {
        for (int d = 0; d < D - 1; ++d) {
            offset[d] = count;
            count += 2 * (box.volume() / box.span(d));
        }
    }

    size_t face(int d, typename Cells::Point const &point) const {
        if (d == D - 1) return rows.flatten(point);
        auto const strip = cells.slice(d, point[d]);
        return offset[d] + strip.flatten(point) +
            (point[d] >= cells.upperBound(d) ? strip.volume() : 0);
    }

    // ExchangePlan visits a low strip then a high strip in row-major
    // order. Avoid unflattening every ghost in each limiter sweep.
    size_t faceSlot(int d, size_t ordinal, size_t strip) const {
        if (d != D - 1) return offset[d] + ordinal;
        size_t const width = rows.span(d);
        return ordinal < strip ? ordinal * width : (ordinal - strip + 1) * width - 1;
    }

    size_t neighbor(typename Cells::Point point, size_t center, int d, int sign) const {
        point[d] += sign;
        if (d != D - 1 && (point[d] < cells.lowerBound(d) || point[d] >= cells.upperBound(d)))
            return face(d, point);
        auto const stride = rows.strides()[d];
        return sign < 0 ? center - stride : center + stride;
    }
};

// Include the one-cell halo filled from the coarse and fine donors. The
// contiguous dimension of a small octree patch can be shorter than a pack.
template <int D>
inline void energyMaximum(Box<D, int> const &box, std::valarray<double> const &energy,
    std::valarray<double> &maximum) {
    static_assert(D == 2 || D == 3);
    auto const padded = box.pad(1);
    auto const stride = padded.strides();
    // Expose the contiguous inner loop to the compiler even on short rows.
    forEachSimd<1>(box, [&]<int>(auto const &x) {
        auto const center = padded.flatten(x);
        double value = 0;
        for (int layer = 2 - D; layer <= D - 2; ++layer) {
            auto const plane = center + layer * stride[0];
            for (int j = -1; j <= 1; ++j) {
                auto const row = plane + j * stride[D - 2];
                for (int k = -1; k <= 1; ++k)
                    value = std::max(value, energy[row + k]);
            }
        }
        maximum[box.flatten(x)] = value;
    });
}

}    // namespace amr::simd_detail
