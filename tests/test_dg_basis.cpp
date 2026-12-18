#include <array>
#include <cmath>
#include <cstddef>
#include <experimental/simd>

#include <gtest/gtest.h>

#include "dg_reference.hpp"
#include "dg_transforms.hpp"

namespace {

template <typename Config>
class DgBasis : public Dg<Config> {};

TYPED_TEST_SUITE(DgBasis, Shapes, ShapeName);

// Evaluate every converted Legendre column on an unisolvent tensor grid.
// The same Gauss rule integrates the product of any two basis functions exactly,
// giving independent inverse columns even for nets outside the total-degree space.
template <typename Fixture, size_t count>
void checkColumns(auto const evaluate, auto const forward, auto const inverse) {
    constexpr int kDim = Fixture::kDim;
    constexpr int kOrder = Fixture::kOrder;
    using Modes = typename Fixture::Modes;
    auto const modes = referenceModes<kDim, kOrder>();
    std::array<Modes, count> projected{};
    for (size_t m = 0; m < modes.size(); ++m) {
        Modes unit{};
        unit[m] = 1;
        auto const coefficients = forward(unit);
        for (int q = 0; q < kSquareSize<kDim, kOrder>; ++q) {
            auto const point = Fixture::point(q);
            double const test = Fixture::basis(q, modes[m], true);
            double value = 0;
            for (size_t j = 0; j < count; ++j) {
                double const shape = evaluate(j, point);
                value += coefficients[j] * shape;
                projected[j][m] += test * shape;
            }
            EXPECT_NEAR(value, Fixture::basis(q, modes[m], false), kTolerance)
                << "mode " << m << " node " << q;
        }
    }
    for (size_t j = 0; j < count; ++j) {
        std::array<double, count> unit{};
        unit[j] = 1;
        auto const actual = inverse(unit);
        for (size_t m = 0; m < modes.size(); ++m) {
            EXPECT_NEAR(actual[m], projected[j][m], kTolerance)
                << "coefficient " << j << " mode " << m;
        }
    }
}

TYPED_TEST(DgBasis, TensorBernsteinControlPoints) {
    constexpr int kDim = TypeParam::kDim;
    constexpr int kOrder = TypeParam::kOrder;
    auto const bernstein = [](size_t j, auto const& point) {
        double value = 1;
        for (int d = kDim - 1; d >= 0; --d) {
            int const i = j % kOrder;
            j /= kOrder;
            double const t = (point[d].x + 1) / 2;
            value *= binco(kOrder - 1, i) * std::pow(t, i) * std::pow(1 - t, kOrder - 1 - i);
        }
        return value;
    };
    checkColumns<TestFixture, kSquareSize<kDim, kOrder>>(bernstein,
        dgLegendreToBernstein<double, kDim, kOrder>, dgBernsteinToLegendre<double, kDim, kOrder>);
}

TYPED_TEST(DgBasis, TaylorCoefficientsAtCellCenter) {
    constexpr int kDim = TypeParam::kDim;
    constexpr int kOrder = TypeParam::kOrder;
    auto const powers = referenceModes<kDim, kOrder>();
    auto const monomial = [&](size_t const j, auto const& point) {
        double value = 1;
        for (int d = 0; d < kDim; ++d) {
            value *= std::pow(point[d].x, powers[j][d]);
        }
        return value;
    };
    checkColumns<TestFixture, kTriangleSize<kDim, kOrder>>(monomial,
        dgLegendreToTaylor<double, kDim, kOrder>, dgTaylorToLegendre<double, kDim, kOrder>);
}

template <typename Scalar, int dim, int order>
void checkBasisLanes() {
    constexpr size_t kNet = kSquareSize<dim, order>;
    constexpr size_t kModes = kTriangleSize<dim, order>;
    compareLanes<Scalar, kModes>([]<typename T>(std::array<T, kModes> const& x) {
        return checkBuffer<kNet>(
            x, dgLegendreToBernstein<T, dim, order>, dgLegendreToBernsteinInPlace<T, dim, order>);
    });
    compareLanes<Scalar, kNet>([]<typename T>(std::array<T, kNet> const& x) {
        return checkBuffer<kNet>(
            x, dgBernsteinToLegendre<T, dim, order>, dgBernsteinToLegendreInPlace<T, dim, order>);
    });
    compareLanes<Scalar, kModes>([]<typename T>(std::array<T, kModes> const& x) {
        return checkBuffer<kModes>(
            x, dgLegendreToTaylor<T, dim, order>, dgLegendreToTaylorInPlace<T, dim, order>);
    });
    compareLanes<Scalar, kModes>([]<typename T>(std::array<T, kModes> const& x) {
        return checkBuffer<kModes>(
            x, dgTaylorToLegendre<T, dim, order>, dgTaylorToLegendreInPlace<T, dim, order>);
    });
}

TYPED_TEST(DgBasis, InPlaceAndSimdMatchScalarOperators) {
    checkBasisLanes<float, TypeParam::kDim, TypeParam::kOrder>();
    checkBasisLanes<double, TypeParam::kDim, TypeParam::kOrder>();
}

}    // namespace
