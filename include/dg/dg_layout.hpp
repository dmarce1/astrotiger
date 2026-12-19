// Layouts shared by the generated total-degree kernels and tensor products.
#pragma once

#include <array>
#include <cassert>
#include <cstddef>
#include <cstdint>
#include <functional>

#include "util.hpp"

namespace dg {

using Axis = std::int_fast8_t;
using Face = std::int_fast8_t;
using Sign = std::int8_t;

constexpr Axis face2axis(Face const face) {
    return face >> 1;
}

constexpr Sign face2sign(Face const face) {
    return (face & 1) ? +1 : -1;
}

constexpr Face toFace(Axis const axis, Sign const sign) {
    assert(sign == -1 || sign == +1);
    return 2 * axis + (sign > 0);
}

}    // namespace dg

enum class Degree : int { total, tensor };
enum class Quadrature : int { gaussLegendre, gaussLobatto };
enum class Placement : int { inPlace, outOfPlace };

namespace dg_detail {

inline bool disjoint(auto const& input, auto const& output, size_t const resultSize) {
    auto const before = std::less_equal<>{};
    return resultSize == 0 || before(input.data() + input.size(), output.data()) ||
        before(output.data() + resultSize, input.data());
}

inline bool validPlacement(Placement const placement, auto const& input, auto const& output,
    size_t const resultSize, size_t const inPlaceSize) {
    if (placement == Placement::inPlace) {
        return input.data() == output.data() && output.size() >= inPlaceSize;
    }
    return placement == Placement::outOfPlace && output.size() >= resultSize &&
        disjoint(input, output, resultSize);
}

}    // namespace dg_detail

template <int dimensions, int order>
constexpr int kTriangleSize = binco(order + dimensions - 1, dimensions);

template <int dimensions, int order>
constexpr int kSquareSize = ipow(order, dimensions);

template <int dimensions, int order, Degree degree = Degree::total>
constexpr int kModeSize =
    degree == Degree::total ? kTriangleSize<dimensions, order> : kSquareSize<dimensions, order>;

// Only the differentiated axis loses its constant test function.
template <int dimensions, int order, Degree degree = Degree::total>
constexpr int kDerivativeSize = degree == Degree::total ? kTriangleSize<dimensions, order - 1> :
                                                          (order - 1) * ipow(order, dimensions - 1);

template <int dimensions, int order, Quadrature rule = Quadrature::gaussLegendre>
constexpr int kNodeSize = ipow(order + int(rule == Quadrature::gaussLobatto), dimensions);

// Insert the fixed normal coordinate among the tangential base-(order+1) digits.
template <int dimensions, int order>
constexpr int dgLobattoFaceIndex(dg::Face const face, int const point) {
    constexpr int kWidth = order + 1;
    int const stride = ipow(kWidth, dimensions - 1 - dg::face2axis(face));
    int const endpoint = dg::face2sign(face) > 0 ? order : 0;
    return (point / stride * kWidth + endpoint) * stride + point % stride;
}

template <typename T>
struct DgModePair {
    int high;
    T slopeFactor;
};

template <typename T, int dimensions, int order, Degree degree = Degree::total>
struct DgModeTable;

template <typename T, int dimensions, int order>
struct DgModeTable<T, dimensions, order, Degree::tensor> {
    static constexpr auto pairs = [] {
        constexpr int kCount = kDerivativeSize<dimensions, order, Degree::tensor>;
        std::array<std::array<DgModePair<T>, kCount>, dimensions> result{};
        for (int d = 0; d < dimensions; ++d) {
            int const stride = ipow(order, dimensions - 1 - d);
            int j = 0;
            for (int high = 0; high < kSquareSize<dimensions, order>; ++high) {
                int const power = high / stride % order;
                if (power > 0) {
                    result[d][j++] = {high, T(1) / T(2 * power - 1)};
                }
            }
        }
        return result;
    }();

    static constexpr int lowIndex(dg::Axis const axis, int const j) {
        return pairs[axis][j].high - ipow(order, dimensions - 1 - axis);
    }

    static constexpr auto directionCount = [] {
        std::array<int, kSquareSize<dimensions, order>> result{};
        for (auto const& row : pairs) {
            for (auto const& pair : row) {
                ++result[pair.high];
            }
        }
        return result;
    }();
};
