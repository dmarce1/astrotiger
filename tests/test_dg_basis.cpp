#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <experimental/simd>
#include <limits>

#include <gtest/gtest.h>

#include "dg_reference.hpp"
#include "dg/dg_matrices.hpp"
#include "dg/dg_transforms.hpp"

namespace {

// The products for these columns exceed int even though the table uses long double.
static_assert(dg_detail::BasisMatrices<16>::taylor[8][15] == -3155170590.L);
static_assert(dg_detail::BasisMatrices<19>::taylor[18][18] == 9075135300.L);
static_assert(dg_detail::BasisMatrices<19>::bernstein[9][18] == -48620.L);

template <typename Config>
class DgBasis : public Dg<Config> {};

TYPED_TEST_SUITE(DgBasis, Shapes, ShapeName);

// Check every column in both directions. Use analytic forward coefficients
// and independent Gauss projections of each 1D basis function for the inverse.
// This avoids evaluating large, alternating Taylor terms in four dimensions.
template <typename Fixture, Degree target>
void checkColumns(
    auto const coefficient, auto const evaluate, auto const forward, auto const inverse) {
    constexpr int kDim = Fixture::kDim;
    constexpr int kOrder = Fixture::kOrder;
    constexpr int kCount = kModeSize<kDim, kOrder, target>;
    auto const modes = referenceModes<kDim, kOrder, Fixture::kDegree>();
    auto const indices = referenceModes<kDim, kOrder, target>();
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

TYPED_TEST(DgBasis, TensorBernsteinControlPoints) {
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
    checkColumns<TestFixture, Degree::tensor>(control, bernstein,
        dgLegendre2Bernstein<double, kDim, kOrder, kDegree>,
        dgBernstein2Legendre<double, kDim, kOrder, kDegree>);
}

TEST(DgBasisIntervals, HighOrderTaylorMoments) {
    std::array<double, 32> monomial{};
    monomial.back() = 1.;
    auto const modes = dgTaylor2Legendre<double, 1, 32>(monomial);
    // The mean of t^31 on [0,1] is 1/32. The next mode is
    // 3 times the integral of (2t - 1) t^31.
    EXPECT_DOUBLE_EQ(modes[0], 1. / 32);
    EXPECT_DOUBLE_EQ(modes[1], 31. / 352);
    double right = 0, left = 0;
    for (int k = 0; k < 32; ++k) {
        EXPECT_GT(modes[k], 0);
        right += modes[k];
        left += k % 2 ? -modes[k] : modes[k];
    }
    EXPECT_NEAR(right, 1., 16 * std::numeric_limits<double>::epsilon());
    EXPECT_NEAR(left, 0., 16 * std::numeric_limits<double>::epsilon());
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

template <typename T>
void checkEndpointCancellation() {
    using Scalar = typename ElementType<T>::type;
    Scalar const slope = std::nextafter(Scalar(1), Scalar(0));
    for (Scalar const s : {slope, -slope}) {
        // Computing one endpoint by reflecting its rounded partner loses the small one.
        std::array<T, 2> const modes{T(1), T(s)};
        auto controls = modes;
        dgLegendre2BernsteinInPlace<T, 1, 2>(controls);
        auto const nodes = dgSynthesize<T, 1, 2, Quadrature::gaussLobatto>(modes);
        for (int i = 0; i < 2; ++i) {
            T const expected(i == 0 ? 1 - s : 1 + s);
            EXPECT_TRUE(stdx::all_of(controls[i] == expected));
            EXPECT_TRUE(stdx::all_of(nodes[2 * i] == expected));
        }
    }

    // The mean is representable even though summing the unscaled pair would overflow.
    T const large(std::numeric_limits<Scalar>::max());
    auto const modes = dgBernstein2Legendre<T, 1, 2>({large, large});
    EXPECT_TRUE(stdx::all_of(modes[0] == large));
    EXPECT_TRUE(stdx::all_of(modes[1] == T(0)));
}

TEST(DgBasisIntervals, EndpointCancellation) {
    checkEndpointCancellation<float>();
    checkEndpointCancellation<double>();
    checkEndpointCancellation<stdx::native_simd<float>>();
    checkEndpointCancellation<stdx::native_simd<double>>();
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
    checkColumns<TestFixture, kDegree>(coefficient, monomial,
        dgLegendre2Taylor<double, kDim, kOrder, kDegree>,
        dgTaylor2Legendre<double, kDim, kOrder, kDegree>);
}

// Singleton lines still have to reach a disjoint destination on the first sweep.
TYPED_TEST(DgBasis, TaylorWritesAllModes) {
    using Kernel = DgModalKernels<double, TypeParam::kDim, TypeParam::kOrder, TypeParam::kDegree>;
    typename Kernel::Modes source;
    for (size_t m = 0; m < source.size(); ++m) {
        source[m] = 1.0 / (m + 1);
    }
    for (auto transform : {Kernel::legendre2Taylor, Kernel::taylor2Legendre}) {
        auto inPlace = source;
        transform(inPlace, inPlace, Placement::inPlace);
        typename Kernel::Modes separate;
        separate.fill(std::numeric_limits<double>::quiet_NaN());
        transform(source, separate, Placement::outOfPlace);
        EXPECT_EQ(separate, inPlace);
    }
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
    if constexpr (degree == Degree::total) {
        checkBernsteinMinimum<Scalar, dim, order>();
    }
    compareLanes<Scalar, kModes>([]<typename T>(std::array<T, kModes> const& x) {
        auto const net = checkBuffer<kNet>(x, dgLegendre2Bernstein<T, dim, order, degree>,
            dgLegendre2Bernstein<T, dim, order, degree, Placement::inPlace>);
        if constexpr (degree == Degree::tensor) {
            using std::min;
            T minimum = net[0];
            for (size_t j = 1; j < net.size(); ++j) {
                minimum = min(minimum, net[j]);
            }
            T const actual = dgBernsteinMinimum<T, dim, order, degree>(x);
            EXPECT_TRUE(stdx::all_of(actual == minimum));
        }
        return net;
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
