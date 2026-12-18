// Compare each column of the generated DG operators with the Legendre basis on [-1,1]^d.
#include <algorithm>
#include <array>
#include <cmath>
#include <experimental/simd>
#include <numeric>
#include <string>
#include <valarray>
#include <vector>

#include <gtest/gtest.h>

#include "dg_transforms.hpp"

namespace {

constexpr double kTolerance = 3e-13;

struct AdlNumber {
    using value_type = double;
    double value;

    friend AdlNumber fma(double a, AdlNumber x, AdlNumber y) {
        return {std::fma(a, x.value, y.value)};
    }
};

TEST(DgFma, SynthesisUsesAdlAndRoundsOnce) {
    double const c = dgSynthesize<double, 1, 2>({0.0, 1.0})[1];
    double const x = std::nextafter(1.0, 2.0);
    double const y = -std::nextafter(c, 1.0);
    double const expected = std::fma(c, x, y);
    ASSERT_NE(expected, 0.0);
    auto const scalar = dgSynthesize<double, 1, 2>({y, x});
    auto const custom = dgSynthesize<AdlNumber, 1, 2>({AdlNumber{y}, AdlNumber{x}});
    auto const batch = dgSynthesize<std::valarray<double>, 1, 2>({{{y, -y}, {x, -x}}});
    EXPECT_EQ(scalar[1], expected);
    EXPECT_EQ(custom[1].value, expected);
    EXPECT_EQ(batch[1][0], expected);
    EXPECT_EQ(batch[1][1], -expected);
}

TEST(DgFma, NestedPackExpressionsRoundOnce) {
    constexpr size_t kCells = std::experimental::native_simd<double>::size() + 1;
    std::array<std::valarray<double>, 2> input;
    input[0].resize(kCells, 1.0 - 0x1p-27);
    input[1].resize(kCells, 1.0);
    input[0][1] = 1.0 + 0x1p-27;
    input[1][1] = 2.0;
    auto const result = dg_detail::transformBatch<1>(input, [](auto const& values) {
        using std::fma;
        auto const& [x, y] = values;
        return std::array{fma(1.0 + 0x1p-27, x + (y - y), fma(-2.0, y, y))};
    });
    ASSERT_EQ(result[0].size(), kCells);
    for (size_t i = 0; i < kCells; ++i) {
        EXPECT_EQ(result[0][i], std::fma(1.0 + 0x1p-27, input[0][i], -input[1][i]));
    }
}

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

// Enumerate weak compositions in increasing degree and lexicographic order.
// No production mode or tensor index conversions enter the reference.
template <int dimensions, int order>
auto referenceModes() {
    std::vector<std::array<int, dimensions>> modes;
    std::array<int, dimensions> powers{};
    auto visit = [&](auto const& self, int d, int remaining) -> void {
        if (d == dimensions) {
            if (remaining == 0) {
                modes.push_back(powers);
            }
            return;
        }
        for (int n = 0; n <= remaining; ++n) {
            powers[d] = n;
            self(self, d + 1, remaining - n);
        }
    };
    for (int degree = 0; degree < order; ++degree) {
        visit(visit, 0, degree);
    }
    return modes;
}

template <int dimensions, int order>
struct Shape {
    static constexpr int kDim = dimensions;
    static constexpr int kOrder = order;
};

template <typename Config>
class Dg : public testing::Test {
public:
    static constexpr int kDim = Config::kDim;
    static constexpr int kOrder = Config::kOrder;
    using Nodes = std::array<double, kSquareSize<kDim, kOrder>>;
    using Modes = std::array<double, kTriangleSize<kDim, kOrder>>;
    using FaceModes = std::array<double, kTriangleSize<kDim - 1, kOrder>>;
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
        return "D" + std::to_string(Config::kDim) + "Order" + std::to_string(Config::kOrder);
    }
};

using Shapes = testing::Types<Shape<1, 1>, Shape<1, 2>, Shape<1, 3>, Shape<1, 4>, Shape<2, 1>,
    Shape<2, 2>, Shape<2, 3>, Shape<2, 4>, Shape<3, 1>, Shape<3, 2>, Shape<3, 3>, Shape<3, 4>>;
TYPED_TEST_SUITE(Dg, Shapes, ShapeName);

TYPED_TEST(Dg, ModeEnumeration) {
    constexpr int kDim = TypeParam::kDim;
    constexpr int kOrder = TypeParam::kOrder;
    auto const modes = referenceModes<kDim, kOrder>();
    ASSERT_EQ(modes.size(), (kTriangleSize<kDim, kOrder>) );
    for (size_t m = 0; m < modes.size(); ++m) {
        EXPECT_EQ((flatToTriangular<kDim, kOrder>(m)), modes[m]);
        EXPECT_EQ((triangularToFlat<kDim, kOrder>(modes[m])), m);
    }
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

TYPED_TEST(Dg, BatchedSynthesisOfMixedModes) {
    constexpr int kDim = TypeParam::kDim;
    constexpr int kOrder = TypeParam::kOrder;
    constexpr size_t kCells = 11;
    using Batch = std::valarray<double>;
    auto const modes = referenceModes<kDim, kOrder>();
    std::array<Batch, kTriangleSize<kDim, kOrder>> input;
    for (size_t m = 0; m < input.size(); ++m) {
        input[m].resize(kCells);
        for (size_t cell = 0; cell < kCells; ++cell) {
            input[m][cell] = std::cos((m + 1) * (cell + 1));
        }
    }
    auto const original = input;
    auto const output = dgSynthesize<Batch, kDim, kOrder>(input);
    for (size_t i = 0; i < output.size(); ++i) {
        ASSERT_EQ(output[i].size(), kCells);
        for (size_t cell = 0; cell < kCells; ++cell) {
            double expected = 0;
            for (size_t m = 0; m < modes.size(); ++m) {
                expected += original[m][cell] * TestFixture::basis(i, modes[m], false);
            }
            EXPECT_NEAR(output[i][cell], expected, kTolerance)
                << "node " << i << " cell " << cell;
        }
    }
    for (size_t m = 0; m < input.size(); ++m) {
        EXPECT_TRUE(std::ranges::equal(input[m], original[m]));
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

TYPED_TEST(Dg, BatchedParityAndWeakDerivatives) {
    constexpr int kDim = TypeParam::kDim;
    constexpr int kOrder = TypeParam::kOrder;
    using Batch = std::valarray<double>;
    std::array<Batch, kSquareSize<kDim, kOrder>> input;
    // Exercise complete SIMD packs and the tail with even, odd and mixed data.
    constexpr size_t kCells = 11;
    for (size_t i = 0; i < input.size(); ++i) {
        auto const point = TestFixture::point(i);
        input[i].resize(kCells);
        for (size_t cell = 0; cell < kCells; ++cell) {
            double const x = point[cell % kDim].x;
            input[i][cell] = cell == 0 ? x * x : cell == 1 ? x : std::sin((cell + 1) * (i + 1));
        }
    }
    auto const original = input;
    auto const check = [&](auto const& result, auto const& modes, int axis) {
        ASSERT_EQ(result.size(), modes.size());
        for (size_t m = 0; m < result.size(); ++m) {
            auto powers = modes[m];
            if (axis >= 0) {
                ++powers[axis];
            }
            ASSERT_EQ(result[m].size(), kCells);
            for (size_t cell = 0; cell < kCells; ++cell) {
                double expected = 0;
                for (size_t i = 0; i < input.size(); ++i) {
                    expected += original[i][cell] * TestFixture::basis(i, powers, true, axis);
                }
                EXPECT_NEAR(result[m][cell], expected, kTolerance)
                    << "axis " << axis << " mode " << m << " cell " << cell;
            }
        }
    };
    check(dgAnalyze<Batch, kDim, kOrder>(input), referenceModes<kDim, kOrder>(), -1);
    for (int d = 0; d < kDim; ++d) {
        check(dgAnalyzeDerivative<Batch, kDim, kOrder>(d, input),
            referenceModes<kDim, kOrder - 1>(), d);
    }
    for (size_t i = 0; i < input.size(); ++i) {
        EXPECT_TRUE(std::ranges::equal(input[i], original[i]));
    }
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

TYPED_TEST(Dg, BatchedFloatTracesAndLifts) {
    constexpr int kDim = TypeParam::kDim;
    constexpr int kOrder = TypeParam::kOrder;
    constexpr size_t kCells = 2 * std::experimental::native_simd<float>::size() + 1;
    using Batch = std::valarray<float>;
    std::array<Batch, kTriangleSize<kDim, kOrder>> modes;
    for (size_t m = 0; m < modes.size(); ++m) {
        modes[m].resize(kCells);
        for (size_t cell = 0; cell < kCells; ++cell) {
            modes[m][cell] = std::sin(float((m + 1) * (cell + 1)));
        }
    }
    for (int face = 0; face < 2 * kDim; ++face) {
        auto const trace = dgTrace<Batch, kDim, kOrder>(face, modes);
        auto const lift = dgTraceInverse<Batch, kDim, kOrder>(face, trace);
        for (size_t cell = 0; cell < kCells; ++cell) {
            std::array<float, kTriangleSize<kDim, kOrder>> input;
            for (size_t m = 0; m < modes.size(); ++m) {
                input[m] = modes[m][cell];
            }
            auto const expectedTrace = dgTrace<float, kDim, kOrder>(face, input);
            auto const expectedLift = dgTraceInverse<float, kDim, kOrder>(face, expectedTrace);
            for (size_t m = 0; m < trace.size(); ++m) {
                EXPECT_EQ(trace[m][cell], expectedTrace[m]);
            }
            for (size_t m = 0; m < lift.size(); ++m) {
                EXPECT_EQ(lift[m][cell], expectedLift[m]);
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
                auto powers = flatToTriangular<kDim, kOrder - 1>(j);
                ++powers[d];
                int const m = triangularToFlat<kDim, kOrder>(powers);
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
