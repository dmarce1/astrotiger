#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <experimental/simd>
#include <limits>
#include <numeric>
#include <string>
#include <vector>

#include <gtest/gtest.h>

#include "dg/dg_transforms.hpp"

namespace {

constexpr double kTolerance = 3e-13;

struct Point {
    double x;
    double weight;
};

// Closed forms for the Gauss–Legendre rules used by codegen (NIST DLMF 3.5(v)).
Point gaussPoint(int order, int i) {
    double const sign = 2 * i < order ? -1.0 : 1.0;
    if (order == 1) {
        return {0, 2};
    }
    if (order == 2) {
        return {sign / std::sqrt(3.0), 1};
    }
    if (order == 3) {
        return i == 1 ? Point{0, 8.0 / 9} : Point{sign * std::sqrt(0.6), 5.0 / 9};
    }
    double const outer = i == 0 || i == 3 ? 1.0 : -1.0;
    return {sign * std::sqrt((3 + outer * 2 * std::sqrt(1.2)) / 7),
        (18 - outer * std::sqrt(30.0)) / 36};
}

double legendre(int degree, double x, bool derivative) {
    if (derivative) {
        return std::array{0.0, 1.0, 3 * x, (15 * x * x - 3) / 2}[degree];
    }
    return std::array{1.0, x, (3 * x * x - 1) / 2, (5 * x * x - 3) * x / 2}[degree];
}

// Enumerate weak compositions or the Cartesian product independently of
// codegen. A derivative shortens just the normal axis in the tensor space.
template <int dimensions, int order, Degree degree>
auto referenceModes(int const derivative = -1) {
    std::vector<std::array<int, dimensions>> modes;
    std::array<int, dimensions> powers{};
    auto const visit = [&](auto const& self, int const d, int const remaining) -> void {
        if (d == dimensions) {
            if (degree == Degree::tensor || remaining == 0) {
                modes.push_back(powers);
            }
            return;
        }
        int const end = degree == Degree::tensor ? order - int(d == derivative) : remaining + 1;
        for (int n = 0; n < end; ++n) {
            powers[d] = n;
            self(self, d + 1, remaining - n);
        }
    };
    if constexpr (degree == Degree::tensor) {
        visit(visit, 0, 0);
    } else {
        for (int total = 0; total < order - int(derivative >= 0); ++total) {
            visit(visit, 0, total);
        }
    }
    return modes;
}

template <int dimensions, int order, Degree degree = Degree::total>
struct Shape {
    static constexpr int kDim = dimensions;
    static constexpr int kOrder = order;
    static constexpr Degree kDegree = degree;
};

template <typename Config>
class Dg : public testing::Test {
public:
    static constexpr int kDim = Config::kDim;
    static constexpr int kOrder = Config::kOrder;
    static constexpr Degree kDegree = Config::kDegree;
    using Nodes = std::array<double, kSquareSize<kDim, kOrder>>;
    using Modes = std::array<double, kModeSize<kDim, kOrder, kDegree>>;
    using FaceModes = std::array<double, kModeSize<kDim - 1, kOrder, kDegree>>;
    using Powers = std::array<int, kDim>;

    static auto point(int node) {
        std::array<Point, kDim> result;
        for (int d = kDim - 1; d >= 0; --d) {
            result[d] = gaussPoint(kOrder, node % kOrder);
            node /= kOrder;
        }
        return result;
    }

    static double basis(int node, Powers powers, bool project, int derivative = -1) {
        auto const rule = point(node);
        double value = 1;
        for (int d = 0; d < kDim; ++d) {
            value *= legendre(powers[d], rule[d].x, d == derivative);
            if (project) {
                value *= rule[d].weight * (powers[d] + 0.5);
            }
        }
        return value;
    }
};

struct ShapeName {
    template <typename Config>
    static std::string GetName(int) {
        return "D" + std::to_string(Config::kDim) + "Order" + std::to_string(Config::kOrder) +
            (Config::kDegree == Degree::tensor ? "Tensor" : "");
    }
};

template <int dimensions, int order>
using Tensor = Shape<dimensions, order, Degree::tensor>;

using Shapes = testing::Types<Shape<1, 1>, Shape<1, 2>, Shape<1, 3>, Shape<1, 4>, Shape<2, 1>,
    Shape<2, 2>, Shape<2, 3>, Shape<2, 4>, Shape<3, 1>, Shape<3, 2>, Shape<3, 3>, Shape<3, 4>,
    Shape<4, 1>, Shape<4, 2>, Shape<4, 3>, Shape<4, 4>, Tensor<1, 1>, Tensor<1, 2>, Tensor<1, 3>,
    Tensor<1, 4>, Tensor<2, 1>, Tensor<2, 2>, Tensor<2, 3>, Tensor<2, 4>, Tensor<3, 1>,
    Tensor<3, 2>, Tensor<3, 3>, Tensor<3, 4>, Tensor<4, 1>, Tensor<4, 2>, Tensor<4, 3>,
    Tensor<4, 4>>;

template <typename Scalar, size_t count>
void compareLanes(auto transform) {
    using Pack = stdx::native_simd<Scalar>;
    std::array<Pack, count> input;
    for (size_t i = 0; i < count; ++i) {
        input[i] = Pack([i](auto lane) { return Scalar(std::sin((i + 1) * (lane + 1))); });
    }
    auto const packed = transform(input);
    for (size_t lane = 0; lane < Pack::size(); ++lane) {
        std::array<Scalar, count> cell;
        for (size_t i = 0; i < count; ++i) {
            cell[i] = input[i][lane];
        }
        auto const single = transform(cell);
        for (size_t i = 0; i < single.size(); ++i) {
            EXPECT_EQ(packed[i][lane], single[i])
                << "lane " << lane << " output " << i;
        }
    }
}

template <size_t capacity, typename T, size_t size>
auto checkBuffer(std::array<T, size> const& input, auto const transform, auto const inPlace) {
    using Scalar = typename ElementType<T>::type;
    static_assert(size <= capacity);
    std::array<T, capacity> data;
    data.fill(T(std::numeric_limits<Scalar>::quiet_NaN()));
    std::copy(input.begin(), input.end(), data.begin());
    auto const expected = transform(input);
    EXPECT_EQ(&inPlace(data), &data);
    for (size_t i = 0; i < expected.size(); ++i) {
        if constexpr (stdx::is_simd_v<T>) {
            EXPECT_TRUE(stdx::all_of(data[i] == expected[i])) << "index " << i;
        } else {
            EXPECT_EQ(data[i], expected[i]) << "index " << i;
        }
    }
    return expected;
}

template <Quadrature rule, Degree degree>
void checkPointFace() {
    std::array<double, 1> data{3.25};
    auto const& expanded = dgSynthesizeInPlace<double, 0, 4, rule, degree>(data);
    EXPECT_EQ(&expanded, &data);
    EXPECT_EQ(expanded[0], 3.25);
    auto const& result = dgAnalyzeInPlace<double, 0, 4, rule, degree>(data);
    ASSERT_EQ(result.size(), 1);
    EXPECT_EQ(&result, &data);
    EXPECT_EQ(result[0], 3.25);
}

}    // namespace
