// Compare each column of the DG operators with the Legendre basis on [-1,1]^d.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <experimental/simd>
#include <limits>
#include <numeric>
#include <span>
#include <type_traits>

#include <gtest/gtest.h>

#include "dg_reference.hpp"
#include "dg/dg_transforms.hpp"

namespace {

constexpr auto kGauss = Quadrature::gaussLegendre;

static_assert(std::is_same_v<dg::Axis, std::int_fast8_t>);
static_assert(std::is_same_v<dg::Face, std::int_fast8_t>);
static_assert(std::is_same_v<dg::Sign, std::int8_t>);
static_assert([] {
    for (dg::Axis axis = 0; axis < 4; ++axis) {
        for (dg::Sign const sign : {-1, +1}) {
            dg::Face const face = dg::toFace(axis, sign);
            if (face != 2 * axis + (sign > 0) || dg::face2axis(face) != axis ||
                dg::face2sign(face) != sign) {
                return false;
            }
        }
    }
    return true;
}());

template <typename T>
void checkPrecision() {
    auto const nodes = dgSynthesize<T, 1, 2>({0, 1});
    EXPECT_EQ(nodes[1], (getQuadraturePoint<T, 1, 2>(1)[0]));
    auto const modes = dgAnalyze<T, 1, 2, Quadrature::gaussLobatto>({1, 0, 0});
    EXPECT_EQ(modes[0], T(1) / T(6));
}

TEST(DgPrecision, CoefficientsRoundTrip) {
    checkPrecision<float>();
    checkPrecision<double>();
}

template <typename Scalar>
void checkFusedSynthesis() {
    using Pack = stdx::native_simd<Scalar>;
    Scalar const c = dgSynthesize<Scalar, 1, 2>({0, 1})[1];
    Scalar const x = std::nextafter(Scalar(1), Scalar(2));
    Scalar const y = -std::nextafter(c, Scalar(1));
    Scalar const expected = std::fma(c, x, y);
    ASSERT_NE(expected, 0);
    auto const scalar = dgSynthesize<Scalar, 1, 2>({y, x});
    auto const packed = dgSynthesize<Pack, 1, 2>({Pack(y), Pack(x)});
    std::array<Scalar, 2> shared{y, x};
    std::array<Pack, 2> sharedPack{Pack(y), Pack(x)};
    dgSynthesizeInPlace<Scalar, 1, 2>(shared);
    dgSynthesizeInPlace<Pack, 1, 2>(sharedPack);
    EXPECT_EQ(shared, scalar);
    EXPECT_EQ(scalar[1], expected);
    EXPECT_EQ(scalar[0], std::fma(Scalar(2), y, -expected));
    for (size_t i = 0; i < Pack::size(); ++i) {
        EXPECT_EQ(packed[1][i], expected);
        EXPECT_EQ(packed[0][i], scalar[0]);
        EXPECT_EQ(sharedPack[1][i], expected);
        EXPECT_EQ(sharedPack[0][i], scalar[0]);
    }
}

TEST(DgFma, FusedSynthesisAndInPlaceReconstruction) {
    checkFusedSynthesis<float>();
    checkFusedSynthesis<double>();
}

TYPED_TEST_SUITE(Dg, Shapes, ShapeName);

template <typename T, int dimensions, int order, Degree degree>
void checkModeTable() {
    using Table = DgModeTable<T, dimensions, order, degree>;
    auto const modes = referenceModes<dimensions, order, degree>();
    ASSERT_EQ(modes.size(), (kModeSize<dimensions, order, degree>));
    ASSERT_EQ(Table::directionCount.size(), modes.size());
    for (size_t m = 0; m < modes.size(); ++m) {
        int const directions = std::count_if(
            modes[m].begin(), modes[m].end(), [](int power) { return power > 0; });
        EXPECT_EQ(Table::directionCount[m], directions) << "mode " << m;
    }
    ASSERT_EQ(Table::pairs.size(), dimensions);
    for (int d = 0; d < dimensions; ++d) {
        auto const lower = referenceModes<dimensions, order, degree>(d);
        ASSERT_EQ(lower.size(), (kDerivativeSize<dimensions, order, degree>));
        ASSERT_EQ(Table::pairs[d].size(), lower.size());
        for (size_t j = 0; j < lower.size(); ++j) {
            auto const [high, factor] = Table::pairs[d][j];
            auto const low = Table::lowIndex(d, j);
            ASSERT_LT(size_t(low), modes.size());
            EXPECT_EQ(modes[low], lower[j]) << "axis " << d << " low mode " << j;
            auto expected = lower[j];
            ++expected[d];
            ASSERT_GE(high, 0);
            ASSERT_LT(size_t(high), modes.size());
            EXPECT_EQ(modes[high], expected) << "axis " << d << " low mode " << j;
            EXPECT_EQ(factor, T(1) / T(2 * lower[j][d] + 1));
        }
    }
}

TYPED_TEST(Dg, ModePairsAndDirectionCounts) {
    checkModeTable<float, TypeParam::kDim, TypeParam::kOrder, TypeParam::kDegree>();
    checkModeTable<double, TypeParam::kDim, TypeParam::kOrder, TypeParam::kDegree>();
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
    constexpr Degree kDegree = TypeParam::kDegree;
    auto const modes = referenceModes<kDim, kOrder, kDegree>();
    for (size_t m = 0; m < modes.size(); ++m) {
        typename TestFixture::Modes input{};
        input[m] = 1;
        auto const output = dgSynthesize<double, kDim, kOrder, kGauss, kDegree>(input);
        for (size_t i = 0; i < output.size(); ++i) {
            EXPECT_NEAR(output[i], TestFixture::basis(i, modes[m], false), kTolerance)
                << "mode " << m << " node " << i;
        }
    }
}

TYPED_TEST(Dg, ProjectionOfEveryNode) {
    constexpr int kDim = TypeParam::kDim;
    constexpr int kOrder = TypeParam::kOrder;
    constexpr Degree kDegree = TypeParam::kDegree;
    auto const modes = referenceModes<kDim, kOrder, kDegree>();
    for (int i = 0; i < kSquareSize<kDim, kOrder>; ++i) {
        typename TestFixture::Nodes input{};
        input[i] = 1;
        auto const output = dgAnalyze<double, kDim, kOrder, kGauss, kDegree>(input);
        for (size_t m = 0; m < modes.size(); ++m) {
            EXPECT_NEAR(output[m], TestFixture::basis(i, modes[m], true), kTolerance)
                << "mode " << m << " node " << i;
        }
    }
}

template <typename Scalar, int dim, int order, Degree degree>
void compareOperators() {
    constexpr size_t kNodes = kSquareSize<dim, order>;
    constexpr size_t kModes = kModeSize<dim, order, degree>;
    constexpr size_t kSurface = kModeSize<dim - 1, order, degree>;
    compareLanes<Scalar, kNodes>([]<typename T>(std::array<T, kNodes> const& x) {
        return dgAnalyze<T, dim, order, kGauss, degree>(x);
    });
    compareLanes<Scalar, kModes>([]<typename T>(std::array<T, kModes> const& x) {
        return dgSynthesize<T, dim, order, kGauss, degree>(x);
    });
    for (int d = 0; d < dim; ++d) {
        compareLanes<Scalar, kNodes>([d]<typename T>(std::array<T, kNodes> const& x) {
            return dgAnalyzeDerivative<T, dim, order, kGauss, degree>(d, x);
        });
    }
    for (int f = 0; f < 2 * dim; ++f) {
        compareLanes<Scalar, kModes>([f]<typename T>(std::array<T, kModes> const& x) {
            return dgTrace<T, dim, order, degree>(f, x);
        });
        compareLanes<Scalar, kSurface>([f]<typename T>(std::array<T, kSurface> const& x) {
            return dgLift<T, dim, order, degree>(f, x);
        });
    }
}

TYPED_TEST(Dg, SimdLanesMatchScalarOperators) {
    compareOperators<float, TypeParam::kDim, TypeParam::kOrder, TypeParam::kDegree>();
    compareOperators<double, TypeParam::kDim, TypeParam::kOrder, TypeParam::kDegree>();
}

template <typename T, int dim, int order, Degree degree>
void checkInPlace() {
    using Scalar = typename ElementType<T>::type;
    constexpr size_t kNodes = kSquareSize<dim, order>;
    constexpr size_t kModes = kModeSize<dim, order, degree>;
    constexpr size_t kFace = kModeSize<dim - 1, order, degree>;
    auto const check = [](auto const& actual, auto const& expected) {
        ASSERT_GE(actual.size(), expected.size());
        for (size_t i = 0; i < expected.size(); ++i) {
            if constexpr (stdx::is_simd_v<T>) {
                EXPECT_TRUE(stdx::all_of(actual[i] == expected[i])) << "index " << i;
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
    auto& expanded = dgSynthesize<T, dim, order, kGauss, degree, Placement::inPlace>(data);
    EXPECT_EQ(&expanded, &data);
    auto const nodes = dgSynthesize<T, dim, order, kGauss, degree>(modes);
    check(data, nodes);
    auto& result = dgAnalyze<T, dim, order, kGauss, degree, Placement::inPlace>(data);
    EXPECT_EQ(&result, &data);
    check(result, dgAnalyze<T, dim, order, kGauss, degree>(nodes));
    for (int d = 0; d < dim; ++d) {
        data = nodes;
        auto& weak = dgAnalyzeDerivative<T, dim, order, kGauss, degree, Placement::inPlace>(d, data);
        EXPECT_EQ(&weak, &data);
        check(weak, dgAnalyzeDerivative<T, dim, order, kGauss, degree>(d, nodes));
    }
    for (int face = 0; face < 2 * dim; ++face) {
        auto volume = modes;
        auto& trace = dgTraceInPlace<T, dim, order, degree>(face, volume);
        EXPECT_EQ(&trace, &volume);
        auto const boundary = dgTrace<T, dim, order, degree>(face, modes);
        check(trace, boundary);
        std::fill(volume.begin() + kFace, volume.end(), poison);
        auto& lift = dgLiftInPlace<T, dim, order, degree>(face, volume);
        EXPECT_EQ(&lift, &volume);
        check(volume, dgLift<T, dim, order, degree>(face, boundary));
    }
}

TYPED_TEST(Dg, InPlaceOperatorsReuseTheInputPrefix) {
    constexpr int kDim = TypeParam::kDim;
    constexpr int kOrder = TypeParam::kOrder;
    constexpr Degree kDegree = TypeParam::kDegree;
    checkInPlace<float, kDim, kOrder, kDegree>();
    checkInPlace<double, kDim, kOrder, kDegree>();
    checkInPlace<stdx::native_simd<float>, kDim, kOrder, kDegree>();
    checkInPlace<stdx::native_simd<double>, kDim, kOrder, kDegree>();
}

TEST(DgInPlace, PointFace) {
    checkPointFace<kGauss, Degree::total>();
    checkPointFace<kGauss, Degree::tensor>();
}

TEST(DgPlacement, SeparateTracePreservesInputAndFaceBufferTail) {
    std::array<double, kModeSize<3, 3>> modes;
    std::iota(modes.begin(), modes.end(), 1.0);
    auto const original = modes;
    constexpr size_t kFace = kModeSize<2, 3>;
    std::array<double, kNodeSize<2, 3>> nodes;
    static_assert(std::is_same_v<decltype(dgTrace<double, 3, 3>(0, modes)),
        std::array<double, kFace>>);
    for (int face = 0; face < 6; ++face) {
        nodes.fill(-17.0);
        auto const expected = dgTrace<double, 3, 3>(face, modes);
        DgModalKernels<double, 3, 3, Degree::total>::trace(face, modes, std::span(nodes).first<kFace>());
        EXPECT_EQ(modes, original);
        EXPECT_TRUE(std::equal(expected.begin(), expected.end(), nodes.begin()));
        for (size_t i = kFace; i < nodes.size(); ++i) {
            EXPECT_EQ(nodes[i], -17.0);
        }
    }
}

TEST(DgPlacement, TraceAndLiftAcceptSeparateBuffersAndSharedPrefixes) {
    using Kernels = DgModalKernels<double, 3, 3, Degree::total>;
    constexpr size_t kFace = kModeSize<2, 3>;
    std::array<double, kModeSize<3, 3>> modes;
    std::iota(modes.begin(), modes.end(), 1.0);
    for (int face = 0; face < 6; ++face) {
        std::array<double, kFace> boundary;
        Kernels::trace(face, modes, boundary);
        auto data = modes;
        auto const prefix = std::span(data).first<kFace>();
        Kernels::trace(face, data, prefix);
        EXPECT_TRUE(std::equal(boundary.begin(), boundary.end(), data.begin()));
        std::array<double, kModeSize<3, 3>> lifted;
        Kernels::lift(face, boundary, lifted);
        Kernels::lift(face, prefix, data);
        EXPECT_EQ(data, lifted);
        EXPECT_EQ(data, (dgTraceInverse<double, 3, 3>(face, boundary)));
    }
}

TEST(DgPlacement, VolumeKernelsDefaultToSeparateBuffers) {
    using Kernels = DgKernels<double, 3, 3, Quadrature::gaussLobatto>;
    std::array<double, kModeSize<3, 3>> modes;
    std::iota(modes.begin(), modes.end(), 1.0);
    auto const original = modes;
    std::array<double, kNodeSize<3, 3, Quadrature::gaussLobatto>> nodes;
    Kernels::synthesize(modes, nodes);
    EXPECT_EQ(modes, original);
    decltype(nodes) data{};
    std::copy(modes.begin(), modes.end(), data.begin());
    Kernels::synthesize(std::span(data).first<modes.size()>(), data, Placement::inPlace);
    EXPECT_EQ(data, nodes);
    Kernels::analyze(nodes, modes);
    Kernels::analyze(data, data, Placement::inPlace);
    EXPECT_TRUE(std::equal(modes.begin(), modes.end(), data.begin()));
    for (dg::Axis axis = 0; axis < 3; ++axis) {
        std::array<double, kDerivativeSize<3, 3>> weak;
        Kernels::derivative(axis, nodes, weak);
        data = nodes;
        Kernels::derivative(axis, data, data, Placement::inPlace);
        EXPECT_TRUE(std::equal(weak.begin(), weak.end(), data.begin()));
    }
}

TEST(DgPlacement, RejectsPartialOverlapAndShortWorkspaces) {
    std::array<float, 6> values{};
    auto input = std::span(values).first<4>();
    auto shifted = std::span(values).subspan<2>();
    EXPECT_FALSE(dg_detail::validPlacement(Placement::inPlace, input, shifted, 3, 4));
    EXPECT_FALSE(dg_detail::validPlacement(Placement::outOfPlace, input, shifted, 3, 4));
    EXPECT_FALSE(dg_detail::validPlacement(Placement::inPlace, input, input.first<3>(), 3, 4));
    EXPECT_TRUE(dg_detail::validPlacement(Placement::outOfPlace, input, std::span(values).last<2>(), 2, 4));
}

// For a linear basis the weak derivative coefficient is three times
// the mean. Opposite half cells cancel even for very large nodal data.
template <typename T>
void checkLargeDerivative() {
    using Scalar = typename ElementType<T>::type;
    T const high(std::ldexp(Scalar(1), std::numeric_limits<Scalar>::max_exponent - 1));
    std::array<T, kSquareSize<3, 2>> nodes;
    auto const check = [&](T const& expected) {
        for (int axis = 0; axis < 3; ++axis) {
            auto const weak = dgAnalyzeDerivative<T, 3, 2>(axis, nodes);
            auto shared = nodes;
            dgAnalyzeDerivativeInPlace<T, 3, 2>(axis, shared);
            EXPECT_TRUE(stdx::all_of(weak[0] == expected)) << axis;
            EXPECT_TRUE(stdx::all_of(shared[0] == expected)) << axis;
        }
    };
    nodes.fill(high * Scalar(0.5));
    check(high * Scalar(1.5));
    nodes.fill(high);
    std::fill_n(nodes.begin(), nodes.size() / 2, -high);
    check(T(0));
}

TEST(DgQuadrature, LargeFiniteWeakDerivative) {
    checkLargeDerivative<float>();
    checkLargeDerivative<double>();
    checkLargeDerivative<stdx::native_simd<float>>();
    checkLargeDerivative<stdx::native_simd<double>>();
}

TYPED_TEST(Dg, WeakDerivativeInEachDirection) {
    constexpr int kDim = TypeParam::kDim;
    constexpr int kOrder = TypeParam::kOrder;
    constexpr Degree kDegree = TypeParam::kDegree;
    for (int d = 0; d < kDim; ++d) {
        auto const lower = referenceModes<kDim, kOrder, kDegree>(d);
        for (int i = 0; i < kSquareSize<kDim, kOrder>; ++i) {
            typename TestFixture::Nodes input{};
            input[i] = 1;
            auto const output =
                dgAnalyzeDerivative<double, kDim, kOrder, kGauss, kDegree>(d, input);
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
    constexpr Degree kDegree = TypeParam::kDegree;
    auto const modes = referenceModes<kDim, kOrder, kDegree>();
    auto const surface = referenceModes<kDim - 1, kOrder, kDegree>();
    for (int face = 0; face < 2 * kDim; ++face) {
        int const normal = face / 2;
        auto const entry = [&](size_t const m, size_t const j) {
            for (int d = 0; d < kDim; ++d) {
                if (d != normal && modes[m][d] != surface[j][d - int(d > normal)]) {
                    return 0.0;
                }
            }
            return legendre(modes[m][normal], face % 2 ? 1 : -1, false);
        };
        for (size_t m = 0; m < modes.size(); ++m) {
            typename TestFixture::Modes volume{};
            volume[m] = 1;
            auto const trace = dgTrace<double, kDim, kOrder, kDegree>(face, volume);
            for (size_t j = 0; j < surface.size(); ++j) {
                EXPECT_NEAR(trace[j], entry(m, j), kTolerance)
                    << "face " << face << " volume mode " << m << " boundary mode " << j;
            }
        }
        for (size_t j = 0; j < surface.size(); ++j) {
            typename TestFixture::FaceModes boundary{};
            boundary[j] = 1;
            auto const lift = dgLift<double, kDim, kOrder, kDegree>(face, boundary);
            for (size_t m = 0; m < modes.size(); ++m) {
                EXPECT_NEAR(lift[m], (modes[m][normal] + 0.5) * entry(m, j), kTolerance)
                    << "face " << face << " volume mode " << m << " boundary mode " << j;
            }
        }
    }
}

TYPED_TEST(Dg, ConstantFluxHasZeroResidual) {
    constexpr int kDim = TypeParam::kDim;
    constexpr int kOrder = TypeParam::kOrder;
    constexpr Degree kDegree = TypeParam::kDegree;
    typename TestFixture::Nodes flux;
    flux.fill(1);
    typename TestFixture::FaceModes boundary{};
    boundary[0] = 1;
    for (int d = 0; d < kDim; ++d) {
        auto const lower = dgLift<double, kDim, kOrder, kDegree>(2 * d, boundary);
        auto const upper = dgLift<double, kDim, kOrder, kDegree>(2 * d + 1, boundary);
        auto const weak = dgAnalyzeDerivative<double, kDim, kOrder, kGauss, kDegree>(d, flux);
        typename TestFixture::Modes volume{};
        if constexpr (kOrder > 1) {
            for (size_t j = 0; j < weak.size(); ++j) {
                int const m = DgModeTable<double, kDim, kOrder, kDegree>::pairs[d][j].high;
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
