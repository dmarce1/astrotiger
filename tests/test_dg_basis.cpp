#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <experimental/simd>

#include <gtest/gtest.h>

#include "dg_reference.hpp"
#include "dg/dg_transforms.hpp"

namespace {

template <typename Config>
class DgBasis : public Dg<Config> {};

TYPED_TEST_SUITE(DgBasis, Shapes, ShapeName);

// Check every column in both directions. Use analytic forward coefficients
// and independent Gauss projections of each 1D basis function for the inverse.
// This avoids evaluating large, alternating Taylor terms in four dimensions.
template <typename Fixture, int kCount>
void checkColumns(auto const& modes, auto const& indices, auto const coefficient,
    auto const evaluate, auto const forward, auto const inverse) {
    constexpr int kDim = Fixture::kDim;
    constexpr int kOrder = Fixture::kOrder;
    ASSERT_EQ(indices.size(), kCount);
    for (size_t m = 0; m < modes.size(); ++m) {
        typename Fixture::Modes unit{};
        unit[m] = 1;
        auto const actual = forward(unit);
        ASSERT_EQ(actual.size(), indices.size());
        for (size_t j = 0; j < indices.size(); ++j) {
            double expected = 1;
            for (int d = 0; d < kDim; ++d) {
                expected *= coefficient(modes[m][d], indices[j][d]);
            }
            EXPECT_NEAR(actual[j], expected, kTolerance) << "mode " << m << " coefficient " << j;
        }
    }
    std::array<std::array<double, kOrder>, kOrder> projected{};
    for (int q = 0; q < kOrder; ++q) {
        auto const [x, weight] = gaussPoint(kOrder, q);
        for (int m = 0; m < kOrder; ++m) {
            double const test = (m + 0.5) * weight * legendre(m, x, false);
            for (int j = 0; j < kOrder; ++j) {
                projected[m][j] += test * evaluate(j, x);
            }
        }
    }
    for (size_t j = 0; j < indices.size(); ++j) {
        std::array<double, kCount> unit{};
        unit[j] = 1;
        auto const actual = inverse(unit);
        ASSERT_EQ(actual.size(), modes.size());
        for (size_t m = 0; m < modes.size(); ++m) {
            double expected = 1;
            for (int d = 0; d < kDim; ++d) {
                expected *= projected[modes[m][d]][indices[j][d]];
            }
            EXPECT_NEAR(actual[m], expected, kTolerance) << "coefficient " << j << " mode " << m;
        }
    }
}

TYPED_TEST(DgBasis, BernsteinControlPoints) {
    constexpr int kDim = TypeParam::kDim;
    constexpr int kOrder = TypeParam::kOrder;
    constexpr Degree kDegree = TypeParam::kDegree;
    // Up through cubic order the endpoint values and first derivatives
    // determine all control points. On [-1,1], p'(-1) = n (b1 - b0) / 2.
    auto const control = [](int const m, int const j) {
        constexpr int n = kOrder - 1;
        static_assert(n <= 3);
        double const x = 2 * j <= n ? -1 : 1;
        double const value = legendre(m, x, false);
        if constexpr (n >= 2) {
            if (j > 0 && j < n) {
                return value - x * 2 * legendre(m, x, true) / n;
            }
        }
        return value;
    };
    auto const bernstein = [](int const j, double const x) {
        return binco(kOrder - 1, j) * std::pow((1 + x) / 2, j) *
            std::pow((1 - x) / 2, kOrder - 1 - j);
    };
    constexpr int kNet = kSquareSize<kDim, kOrder>;
    std::array<typename TestFixture::Powers, kNet> indices;
    for (int j = 0; j < kNet; ++j) {
        int index = j;
        for (int d = kDim - 1; d >= 0; --d) {
            indices[j][d] = index % kOrder;
            index /= kOrder;
        }
    }
    checkColumns<TestFixture, kNet>(referenceModes<kDim, kOrder>(), indices, control, bernstein,
        dgLegendre2Bernstein<double, kDim, kOrder, kDegree>,
        dgBernstein2Legendre<double, kDim, kOrder, kDegree>);
}

TEST(DgBasisIntervals, LinearMode) {
    std::array<double, 2> const x{0, 1};
    std::array<double, 2> const endpoints{-1, 1};
    std::array<double, 2> const shifted{-1, 2};
    EXPECT_EQ((dgLegendre2Bernstein<double, 1, 2>(x)), endpoints);
    EXPECT_EQ((dgBernstein2Legendre<double, 1, 2>(endpoints)), x);
    EXPECT_EQ((dgLegendre2Taylor<double, 1, 2>(x)), shifted);
    EXPECT_EQ((dgTaylor2Legendre<double, 1, 2>(shifted)), x);
}

TYPED_TEST(DgBasis, TaylorCoefficientsOnUnitCell) {
    constexpr int kDim = TypeParam::kDim;
    constexpr int kOrder = TypeParam::kOrder;
    constexpr Degree kDegree = TypeParam::kDegree;
    auto const coefficient = [](int const m, int const j) {
        // Row m gives the coefficients of P_m(2t - 1) in increasing powers of t.
        constexpr double shifted[4][4] = {{1}, {-1, 2}, {1, -6, 6}, {-1, 12, -30, 20}};
        return shifted[m][j];
    };
    auto const monomial = [](int const j, double const x) { return std::pow((1 + x) / 2, j); };
    auto const modes = referenceModes<kDim, kOrder>();
    checkColumns<TestFixture, kModeSize<kDim, kOrder>>(modes, modes, coefficient, monomial,
        dgLegendre2Taylor<double, kDim, kOrder, kDegree>,
        dgTaylor2Legendre<double, kDim, kOrder, kDegree>);
}

template <typename Scalar, int dim, int order>
void checkBernsteinMinimum() {
    constexpr size_t kModes = kModeSize<dim, order>;
    compareLanes<Scalar, kModes>([]<typename T>(std::array<T, kModes> const& input) {
        auto const check = [](auto const& modes) {
            using std::min;
            auto const net = dgLegendre2Bernstein<T, dim, order>(modes);
            T expected = net.front();
            for (size_t j = 1; j < net.size(); ++j) {
                expected = min(expected, net[j]);
            }
            T const actual = dgBernsteinMinimum<T, dim, order>(modes);
            EXPECT_TRUE(stdx::all_of(actual == expected));
            return actual;
        };
        // Make each control point the unique minimum in turn. In each axis
        // the controls differ from 6 (i - j)^2 / (order - 1) by a constant.
        std::array<T, kModes> modes;
        modes.fill(T(0));
        modes[0] = T(64);
        for (int target = 0; target < kSquareSize<dim, order>; ++target) {
            SCOPED_TRACE(target);
            if constexpr (order > 1) {
                int index = target;
                for (int d = dim - 1; d >= 0; --d) {
                    auto const& pairs = DgModeTable<Scalar, dim, order>::pairs[d];
                    int const linear = pairs[0].high;
                    modes[linear] = T(3 * (order - 1) - 6 * (index % order));
                    if constexpr (order > 2) {
                        modes[pairs[linear].high] = T(order - 2);
                    }
                    index /= order;
                }
            }
            check(modes);
        }
        // Include mixed modes and shift the minimum toward cancellation.
        for (int exponent : {-64, 0, 64}) {
            SCOPED_TRACE(exponent);
            for (size_t m = 0; m < kModes; ++m) {
                modes[m] = input[m] * std::ldexp(Scalar(1), exponent);
            }
            modes[0] -= check(modes);
            check(modes);
        }
        return std::array{check(input)};
    });
}

template <typename Scalar, int dim, int order, Degree degree>
void checkBasisLanes() {
    constexpr size_t kNet = kSquareSize<dim, order>;
    constexpr size_t kModes = kModeSize<dim, order, degree>;
    checkBernsteinMinimum<Scalar, dim, order>();
    compareLanes<Scalar, kModes>([]<typename T>(std::array<T, kModes> const& x) {
        return checkBuffer<kNet>(x, dgLegendre2Bernstein<T, dim, order, degree>,
            dgLegendre2Bernstein<T, dim, order, degree, Placement::inPlace>);
    });
    compareLanes<Scalar, kNet>([]<typename T>(std::array<T, kNet> const& x) {
        return checkBuffer<kNet>(x, dgBernstein2Legendre<T, dim, order, degree>,
            dgBernstein2Legendre<T, dim, order, degree, Placement::inPlace>);
    });
    compareLanes<Scalar, kModes>([]<typename T>(std::array<T, kModes> const& x) {
        return checkBuffer<kModes>(x, dgLegendre2Taylor<T, dim, order, degree>,
            dgLegendre2Taylor<T, dim, order, degree, Placement::inPlace>);
    });
    compareLanes<Scalar, kModes>([]<typename T>(std::array<T, kModes> const& x) {
        return checkBuffer<kModes>(x, dgTaylor2Legendre<T, dim, order, degree>,
            dgTaylor2Legendre<T, dim, order, degree, Placement::inPlace>);
    });
}

TYPED_TEST(DgBasis, InPlaceAndSimdMatchScalarOperators) {
    checkBasisLanes<float, TypeParam::kDim, TypeParam::kOrder, TypeParam::kDegree>();
    checkBasisLanes<double, TypeParam::kDim, TypeParam::kOrder, TypeParam::kDegree>();
}

}    // namespace
