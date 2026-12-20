// Layouts for total-degree modes and tensor-product nodes.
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

enum class Degree : int { total = 0 };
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
constexpr int kModeSize = kTriangleSize<dimensions, order>;

template <int dimensions, int order, Degree degree = Degree::total>
constexpr int kDerivativeSize = kTriangleSize<dimensions, order - 1>;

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
