// Check the N+1 point Lobatto operators independently of the code generator.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <experimental/simd>
#include <limits>

#include <gtest/gtest.h>

#include "dg_reference.hpp"
#include "dg/dg_transforms.hpp"

namespace {

constexpr auto kLobatto = Quadrature::gaussLobatto;

// Endpoints and roots of P'_N, with weights 2 / (N (N + 1) P_N(x)^2).
Point lobattoPoint(int const order, int const i) {
    double const sign = 2 * i < order ? -1.0 : 1.0;
    if (i == 0 || i == order) {
        return {sign, 2.0 / (order * (order + 1))};
    }
    if (order == 2) {
        return {0, 4.0 / 3};
    }
    if (order == 3) {
        return {sign / std::sqrt(5.0), 5.0 / 6};
    }
    return i == 2 ? Point{0, 32.0 / 45} : Point{sign * std::sqrt(3.0 / 7), 49.0 / 90};
}

template <typename Config>
class DgLobatto : public testing::Test {
public:
    static constexpr int kDim = Config::kDim;
    static constexpr int kOrder = Config::kOrder;
    static constexpr Degree kDegree = Config::kDegree;
    static constexpr int kNodes = ipow(kOrder + 1, kDim);
    static_assert(kNodes == kNodeSize<kDim, kOrder, kLobatto>);
    using Nodes = std::array<double, kNodes>;
    using Modes = std::array<double, kModeSize<kDim, kOrder, kDegree>>;

    static auto point(int node) {
        std::array<Point, kDim> rule;
        for (int d = kDim - 1; d >= 0; --d) {
            rule[d] = lobattoPoint(kOrder, node % (kOrder + 1));
            node /= kOrder + 1;
        }
        return rule;
    }
};

TYPED_TEST_SUITE(DgLobatto, Shapes, ShapeName);

TYPED_TEST(DgLobatto, CoordinatesAndEveryColumn) {
    constexpr int kDim = TypeParam::kDim;
    constexpr int kOrder = TypeParam::kOrder;
    constexpr Degree kDegree = TypeParam::kDegree;
    auto const modes = referenceModes<kDim, kOrder, kDegree>();
    auto const projection = [](auto const& rule, auto const& powers, int const derivative = -1) {
        double value = 1;
        for (int d = 0; d < kDim; ++d) {
            int const n = powers[d] + int(d == derivative);
            value *= (n + 0.5) * rule[d].weight * legendre(n, rule[d].x, d == derivative);
        }
        return value;
    };
    for (int i = 0; i < TestFixture::kNodes; ++i) {
        auto const rule = TestFixture::point(i);
        auto const coordinates = getQuadraturePoint<double, kDim, kOrder, kLobatto>(i);
        for (int d = 0; d < kDim; ++d) {
            EXPECT_NEAR(coordinates[d], rule[d].x, kTolerance);
        }
        typename TestFixture::Nodes values{};
        values[i] = 1;
        auto const projected = dgAnalyze<double, kDim, kOrder, kLobatto, kDegree>(values);
        ASSERT_EQ(projected.size(), modes.size());
        for (size_t m = 0; m < modes.size(); ++m) {
            EXPECT_NEAR(projected[m], projection(rule, modes[m]), kTolerance)
                << "node " << i << " mode " << m;
        }
    }
    for (int d = 0; d < kDim; ++d) {
        auto const lower = referenceModes<kDim, kOrder, kDegree>(d);
        for (int i = 0; i < TestFixture::kNodes; ++i) {
            auto const rule = TestFixture::point(i);
            typename TestFixture::Nodes values{};
            values[i] = 1;
            auto const weak =
                dgAnalyzeDerivative<double, kDim, kOrder, kLobatto, kDegree>(d, values);
            ASSERT_EQ(weak.size(), lower.size());
            for (size_t m = 0; m < lower.size(); ++m) {
                EXPECT_NEAR(weak[m], projection(rule, lower[m], d), kTolerance)
                    << "axis " << d << " node " << i << " mode " << m;
            }
        }
    }
    for (size_t m = 0; m < modes.size(); ++m) {
        typename TestFixture::Modes input{};
        input[m] = 1;
        auto const volume = dgSynthesize<double, kDim, kOrder, kLobatto, kDegree>(input);
        for (int i = 0; i < TestFixture::kNodes; ++i) {
            auto const rule = TestFixture::point(i);
            double value = 1;
            for (int d = 0; d < kDim; ++d) {
                value *= legendre(modes[m][d], rule[d].x, false);
            }
            EXPECT_NEAR(volume[i], value, kTolerance) << "mode " << m << " node " << i;
        }
    }
}

TYPED_TEST(DgLobatto, VolumeContainsAllFaceValuesInTangentialOrder) {
    constexpr int kDim = TypeParam::kDim;
    constexpr int kOrder = TypeParam::kOrder;
    constexpr Degree kDegree = TypeParam::kDegree;
    typename TestFixture::Modes input;
    for (size_t m = 0; m < input.size(); ++m) {
        input[m] = std::sin(m + 1);
    }
    auto const volume = dgSynthesize<double, kDim, kOrder, kLobatto, kDegree>(input);
    for (int face = 0; face < 2 * kDim; ++face) {
        auto const trace = dgTrace<double, kDim, kOrder, kDegree>(face, input);
        auto const expected = dgSynthesize<double, kDim - 1, kOrder, kLobatto, kDegree>(trace);
        size_t j = 0;
        for (int i = 0; i < TestFixture::kNodes; ++i) {
            if (TestFixture::point(i)[face / 2].x == (face % 2 ? 1 : -1)) {
                ASSERT_LT(j, expected.size());
                auto const index = dgLobattoFaceIndex<kDim, kOrder>(face, j);
                ASSERT_EQ(index, i) << "face " << face << " node " << j;
                EXPECT_NEAR(volume[index], expected[j], kTolerance);
                ++j;
            }
        }
        EXPECT_EQ(j, expected.size());
    }
}

template <typename Scalar, int dim, int order, Degree degree>
void checkLobattoLanes() {
    constexpr size_t kNodes = kNodeSize<dim, order, kLobatto>;
    constexpr size_t kModes = kModeSize<dim, order, degree>;
    compareLanes<Scalar, kModes>([]<typename T>(std::array<T, kModes> const& input) {
        // Keep the always_inline synthesis call direct even at low optimization levels.
        return checkBuffer<kNodes>(
            input, [](auto const& x) { return dgSynthesize<T, dim, order, kLobatto, degree>(x); },
            dgSynthesizeInPlace<T, dim, order, kLobatto, degree>);
    });
    compareLanes<Scalar, kNodes>([]<typename T>(std::array<T, kNodes> const& input) {
        return checkBuffer<kNodes>(input, dgAnalyze<T, dim, order, kLobatto, degree>,
            dgAnalyzeInPlace<T, dim, order, kLobatto, degree>);
    });
    for (int d = 0; d < dim; ++d) {
        compareLanes<Scalar, kNodes>([d]<typename T>(std::array<T, kNodes> const& input) {
            return checkBuffer<kNodes>(
                input,
                [d](auto const& x) {
                    return dgAnalyzeDerivative<T, dim, order, kLobatto, degree>(d, x);
                },
                [d](auto& x) -> auto& {
                    return dgAnalyzeDerivativeInPlace<T, dim, order, kLobatto, degree>(d, x);
                });
        });
    }
}

TYPED_TEST(DgLobatto, ScalarAndPackedInPlaceResults) {
    checkLobattoLanes<float, TypeParam::kDim, TypeParam::kOrder, TypeParam::kDegree>();
    checkLobattoLanes<double, TypeParam::kDim, TypeParam::kOrder, TypeParam::kDegree>();
}

template <int order>
void checkMoments() {
    std::array<double, order + 1> samples;
    samples.fill(1);
    // The constant projected mode is the mean on [-1, 1].
    for (int degree = 0; degree <= 2 * order - 1; ++degree) {
        auto const modes = dgAnalyze<double, 1, order, kLobatto>(samples);
        double const mean = degree % 2 ? 0.0 : 1.0 / (degree + 1);
        EXPECT_NEAR(modes[0], mean, kTolerance) << "order " << order << " degree " << degree;
        for (int i = 0; i <= order; ++i) {
            samples[i] *= getQuadraturePoint<double, 1, order, kLobatto>(i)[0];
        }
    }
}

// The cell average is representable even when the sum of two nodes overflows.
template <typename T, int dim>
void checkConstantAverage() {
    using Scalar = typename ElementType<T>::type;
    std::array<T, kNodeSize<dim, 1, kLobatto>> nodes;
    T const high(std::numeric_limits<Scalar>::max());
    auto const check = [&](T const& expected) {
        auto const modes = dgAnalyze<T, dim, 1, kLobatto>(nodes);
        auto copy = nodes;
        dgAnalyzeInPlace<T, dim, 1, kLobatto>(copy);
        EXPECT_TRUE(stdx::all_of(modes[0] == expected));
        EXPECT_TRUE(stdx::all_of(copy[0] == expected));
    };
    nodes.fill(high);
    check(high);
    std::fill_n(nodes.begin(), nodes.size() / 2, -high);
    check(T(0));
}

TEST(DgLobattoQuadrature, LargeFiniteAverage) {
    checkConstantAverage<float, 3>();
    checkConstantAverage<double, 3>();
    checkConstantAverage<stdx::native_simd<float>, 4>();
    checkConstantAverage<stdx::native_simd<double>, 4>();
}

TEST(DgLobattoQuadrature, ExactPolynomialMoments) {
    checkMoments<1>();
    checkMoments<2>();
    checkMoments<3>();
    checkMoments<4>();
}

TEST(DgLobattoInPlace, PointFace) {
    checkPointFace<kLobatto, Degree::total>();
    checkPointFace<kLobatto, Degree::tensor>();
}

}    // namespace
