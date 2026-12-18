// Compare each column of the generated DG operators with the Legendre basis on [-1,1]^d.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <experimental/simd>
#include <limits>
#include <numeric>

#include <gtest/gtest.h>

#include "dg_reference.hpp"
#include "dg_transforms.hpp"

namespace {

template <typename Scalar>
void checkFusedSynthesis() {
    using Pack = std::experimental::native_simd<Scalar>;
    Scalar const c = dgSynthesize<Scalar, 1, 2>({0, 1})[1];
    Scalar const x = std::nextafter(Scalar(1), Scalar(2));
    Scalar const y = -std::nextafter(c, Scalar(1));
    Scalar const expected = std::fma(c, x, y);
    ASSERT_NE(expected, 0);
    auto const scalar = dgSynthesize<Scalar, 1, 2>({y, x});
    auto const packed = dgSynthesize<Pack, 1, 2>({Pack(y), Pack(x)});
    EXPECT_EQ(scalar[1], expected);
    EXPECT_EQ(scalar[0], std::fma(Scalar(2), y, -expected));
    for (size_t i = 0; i < Pack::size(); ++i) {
        EXPECT_EQ(packed[1][i], expected);
        EXPECT_EQ(packed[0][i], scalar[0]);
    }
}

TEST(DgFma, FusedSynthesisAndInPlaceReconstruction) {
    checkFusedSynthesis<float>();
    checkFusedSynthesis<double>();
}

TYPED_TEST_SUITE(Dg, Shapes, ShapeName);

template <typename T, int dimensions, int order>
void checkModeTable() {
    using Table = DgModeTable<T, dimensions, order>;
    auto const modes = referenceModes<dimensions, order>();
    auto const lower = referenceModes<dimensions, order - 1>();
    ASSERT_EQ(modes.size(), (kTriangleSize<dimensions, order>));
    ASSERT_EQ(Table::directionCount.size(), modes.size());
    for (size_t m = 0; m < modes.size(); ++m) {
        int const directions = std::count_if(
            modes[m].begin(), modes[m].end(), [](int power) { return power > 0; });
        EXPECT_EQ(Table::directionCount[m], directions) << "mode " << m;
    }
    ASSERT_EQ(Table::pairs.size(), dimensions);
    for (int d = 0; d < dimensions; ++d) {
        ASSERT_EQ(Table::pairs[d].size(), lower.size());
        for (size_t j = 0; j < lower.size(); ++j) {
            auto const [high, factor] = Table::pairs[d][j];
            auto expected = lower[j];
            ++expected[d];
            ASSERT_GE(high, 0);
            ASSERT_LT(size_t(high), modes.size());
            EXPECT_EQ(modes[high], expected) << "axis " << d << " low mode " << j;
            EXPECT_EQ(factor, T(1) / T(2 * lower[j][d] + 1));
        }
    }
}

TYPED_TEST(Dg, GeneratedModePairsAndDirectionCounts) {
    checkModeTable<float, TypeParam::kDim, TypeParam::kOrder>();
    checkModeTable<double, TypeParam::kDim, TypeParam::kOrder>();
}

TYPED_TEST(Dg, QuadratureCoordinates) {
    constexpr int kDim = TypeParam::kDim;
    constexpr int kOrder = TypeParam::kOrder;
    for (int i = 0; i < kSquareSize<kDim, kOrder>; ++i) {
        auto const actual = getQuadraturePoint<double, kDim, kOrder>(i);
        for (int d = 0; d < kDim; ++d) {
            EXPECT_NEAR(actual[d], TestFixture::point(i)[d].x, kTolerance);
        }
    }
}

TYPED_TEST(Dg, SynthesisOfEveryMode) {
    constexpr int kDim = TypeParam::kDim;
    constexpr int kOrder = TypeParam::kOrder;
    auto const modes = referenceModes<kDim, kOrder>();
    for (size_t m = 0; m < modes.size(); ++m) {
        typename TestFixture::Modes input{};
        input[m] = 1;
        auto const output = dgSynthesize<double, kDim, kOrder>(input);
        for (size_t i = 0; i < output.size(); ++i) {
            EXPECT_NEAR(output[i], TestFixture::basis(i, modes[m], false), kTolerance)
                << "mode " << m << " node " << i;
        }
    }
}

TYPED_TEST(Dg, ProjectionOfEveryNode) {
    constexpr int kDim = TypeParam::kDim;
    constexpr int kOrder = TypeParam::kOrder;
    auto const modes = referenceModes<kDim, kOrder>();
    for (int i = 0; i < kSquareSize<kDim, kOrder>; ++i) {
        typename TestFixture::Nodes input{};
        input[i] = 1;
        auto const output = dgAnalyze<double, kDim, kOrder>(input);
        for (size_t m = 0; m < modes.size(); ++m) {
            EXPECT_NEAR(output[m], TestFixture::basis(i, modes[m], true), kTolerance)
                << "mode " << m << " node " << i;
        }
    }
}

template <typename Scalar, int dim, int order>
void compareOperators() {
    constexpr size_t kNodes = kSquareSize<dim, order>;
    constexpr size_t kModes = kTriangleSize<dim, order>;
    constexpr size_t kSurface = kTriangleSize<dim - 1, order>;
    compareLanes<Scalar, kNodes>([]<typename T>(std::array<T, kNodes> const& x) {
        return dgAnalyze<T, dim, order>(x);
    });
    compareLanes<Scalar, kModes>([]<typename T>(std::array<T, kModes> const& x) {
        return dgSynthesize<T, dim, order>(x);
    });
    for (int d = 0; d < dim; ++d) {
        compareLanes<Scalar, kNodes>([d]<typename T>(std::array<T, kNodes> const& x) {
            return dgAnalyzeDerivative<T, dim, order>(d, x);
        });
    }
    for (int f = 0; f < 2 * dim; ++f) {
        compareLanes<Scalar, kModes>([f]<typename T>(std::array<T, kModes> const& x) {
            return dgTrace<T, dim, order>(f, x);
        });
        compareLanes<Scalar, kSurface>([f]<typename T>(std::array<T, kSurface> const& x) {
            return dgTraceInverse<T, dim, order>(f, x);
        });
    }
}

TYPED_TEST(Dg, SimdLanesMatchScalarOperators) {
    compareOperators<float, TypeParam::kDim, TypeParam::kOrder>();
    compareOperators<double, TypeParam::kDim, TypeParam::kOrder>();
}

template <typename T, int dim, int order>
void checkInPlace() {
    using Scalar = typename ElementType<T>::type;
    constexpr size_t kNodes = kSquareSize<dim, order>;
    constexpr size_t kModes = kTriangleSize<dim, order>;
    constexpr size_t kFace = kTriangleSize<dim - 1, order>;
    auto const check = [](auto const& actual, auto const& expected) {
        ASSERT_GE(actual.size(), expected.size());
        for (size_t i = 0; i < expected.size(); ++i) {
            if constexpr (std::experimental::is_simd_v<T>) {
                EXPECT_TRUE(std::experimental::all_of(actual[i] == expected[i])) << "index " << i;
            } else {
                EXPECT_EQ(actual[i], expected[i]) << "index " << i;
            }
        }
    };
    std::array<T, kModes> modes;
    for (size_t i = 0; i < kModes; ++i) {
        modes[i] = T(Scalar(std::sin(i + 1)));
    }
    T const poison(std::numeric_limits<Scalar>::quiet_NaN());
    std::array<T, kNodes> data;
    data.fill(poison);
    std::copy(modes.begin(), modes.end(), data.begin());
    auto& expanded = dgSynthesizeInPlace<T, dim, order>(data);
    EXPECT_EQ(&expanded, &data);
    auto const nodes = dgSynthesize<T, dim, order>(modes);
    check(data, nodes);
    auto& result = dgAnalyzeInPlace<T, dim, order>(data);
    EXPECT_EQ(&result, &data);
    check(result, dgAnalyze<T, dim, order>(nodes));
    for (int d = 0; d < dim; ++d) {
        data = nodes;
        auto& weak = dgAnalyzeDerivativeInPlace<T, dim, order>(d, data);
        EXPECT_EQ(&weak, &data);
        check(weak, dgAnalyzeDerivative<T, dim, order>(d, nodes));
    }
    for (int face = 0; face < 2 * dim; ++face) {
        auto volume = modes;
        auto& trace = dgTraceInPlace<T, dim, order>(face, volume);
        EXPECT_EQ(&trace, &volume);
        auto const boundary = dgTrace<T, dim, order>(face, modes);
        check(trace, boundary);
        std::fill(volume.begin() + kFace, volume.end(), poison);
        auto& lift = dgTraceInverseInPlace<T, dim, order>(face, volume);
        EXPECT_EQ(&lift, &volume);
        check(volume, dgTraceInverse<T, dim, order>(face, boundary));
    }
}

TYPED_TEST(Dg, InPlaceOperatorsReuseTheInputPrefix) {
    checkInPlace<float, TypeParam::kDim, TypeParam::kOrder>();
    checkInPlace<double, TypeParam::kDim, TypeParam::kOrder>();
    checkInPlace<std::experimental::native_simd<float>, TypeParam::kDim, TypeParam::kOrder>();
    checkInPlace<std::experimental::native_simd<double>, TypeParam::kDim, TypeParam::kOrder>();
}

TEST(DgInPlace, PointFace) {
    std::array<double, 1> data{3.25};
    auto& expanded = dgSynthesizeInPlace<double, 0, 4>(data);
    EXPECT_EQ(&expanded, &data);
    auto& result = dgAnalyzeInPlace<double, 0, 4>(data);
    ASSERT_EQ(result.size(), 1);
    EXPECT_EQ(&result, &data);
    EXPECT_EQ(result[0], 3.25);
}

TYPED_TEST(Dg, WeakDerivativeInEachDirection) {
    constexpr int kDim = TypeParam::kDim;
    constexpr int kOrder = TypeParam::kOrder;
    auto const lower = referenceModes<kDim, kOrder - 1>();
    for (int d = 0; d < kDim; ++d) {
        for (int i = 0; i < kSquareSize<kDim, kOrder>; ++i) {
            typename TestFixture::Nodes input{};
            input[i] = 1;
            auto const output = dgAnalyzeDerivative<double, kDim, kOrder>(d, input);
            ASSERT_EQ(output.size(), lower.size());
            for (size_t m = 0; m < lower.size(); ++m) {
                auto powers = lower[m];
                ++powers[d];
                EXPECT_NEAR(output[m], TestFixture::basis(i, powers, true, d), kTolerance)
                    << "direction " << d << " mode " << m << " node " << i;
            }
        }
    }
}

TYPED_TEST(Dg, TracesAndMassWeightedLiftsOnAllFaces) {
    constexpr int kDim = TypeParam::kDim;
    constexpr int kOrder = TypeParam::kOrder;
    auto const modes = referenceModes<kDim, kOrder>();
    auto const surface = referenceModes<kDim - 1, kOrder>();
    for (int face = 0; face < 2 * kDim; ++face) {
        int const normal = face / 2;
        for (size_t m = 0; m < modes.size(); ++m) {
            typename TestFixture::Modes volume{};
            volume[m] = 1;
            auto const trace = dgTrace<double, kDim, kOrder>(face, volume);
            int const n = modes[m][normal];
            auto tangential = modes[m];
            std::rotate(
                tangential.begin() + normal, tangential.begin() + normal + 1, tangential.end());
            for (size_t j = 0; j < surface.size(); ++j) {
                bool const match =
                    std::equal(surface[j].begin(), surface[j].end(), tangential.begin());
                double const expected = match ? legendre(n, face % 2 ? 1 : -1, false) : 0;
                EXPECT_NEAR(trace[j], expected, kTolerance);
                typename TestFixture::FaceModes boundary{};
                boundary[j] = 1;
                auto const lift = dgTraceInverse<double, kDim, kOrder>(face, boundary);
                EXPECT_NEAR(lift[m], (n + 0.5) * expected, kTolerance)
                    << "face " << face << " volume mode " << m << " boundary mode " << j;
            }
        }
    }
}

TYPED_TEST(Dg, ConstantFluxHasZeroResidual) {
    constexpr int kDim = TypeParam::kDim;
    constexpr int kOrder = TypeParam::kOrder;
    typename TestFixture::Nodes flux;
    flux.fill(1);
    typename TestFixture::FaceModes boundary{};
    boundary[0] = 1;
    for (int d = 0; d < kDim; ++d) {
        auto const lower = dgTraceInverse<double, kDim, kOrder>(2 * d, boundary);
        auto const upper = dgTraceInverse<double, kDim, kOrder>(2 * d + 1, boundary);
        auto const weak = dgAnalyzeDerivative<double, kDim, kOrder>(d, flux);
        typename TestFixture::Modes volume{};
        if constexpr (kOrder > 1) {
            for (size_t j = 0; j < weak.size(); ++j) {
                int const m = DgModeTable<double, kDim, kOrder>::pairs[d][j].high;
                ASSERT_GE(m, 0);
                ASSERT_LT(m, volume.size());
                volume[m] += weak[j];
            }
        }
        for (size_t m = 0; m < volume.size(); ++m) {
            EXPECT_NEAR(volume[m], upper[m] - lower[m], kTolerance)
                << "axis " << d << " mode " << m;
        }
    }
}

}    // namespace
