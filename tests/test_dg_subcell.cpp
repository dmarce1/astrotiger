#include <array>
#include <cmath>
#include <cstddef>
#include <numeric>

#include <gtest/gtest.h>

#include "dg/dg_transforms.hpp"
#include "dg_reference.hpp"

namespace {

template <typename Config>
class DgSubcell : public Dg<Config> {};

TYPED_TEST_SUITE(DgSubcell, Shapes, ShapeName);

// Two Gauss points integrate each basis polynomial through degree three.
// Integrate each tensor factor independently on its own subinterval.
template <int dim, int order, Degree degree>
void checkAverages(auto const basis, auto const average, auto const reconstruct) {
    static_assert(order <= 4);
    auto const powers = referenceModes<dim, order, degree>();
    auto const cells = referenceModes<dim, order, Degree::tensor>();
    std::array<std::array<double, order>, order> means{};
    for (int m = 0; m < order; ++m) {
        for (int j = 0; j < order; ++j) {
            for (int q = 0; q < 2; ++q) {
                double const x = (2 * j + 1 + gaussPoint(2, q).x) / order - 1;
                means[m][j] += 0.5 * basis(m, x);
            }
        }
    }
    for (size_t m = 0; m < powers.size(); ++m) {
        std::array<double, kModeSize<dim, order, degree>> unit{};
        unit[m] = 1;
        auto const actual = average(unit);
        for (size_t j = 0; j < cells.size(); ++j) {
            double expected = 1;
            for (int d = 0; d < dim; ++d) {
                expected *= means[powers[m][d]][cells[j][d]];
            }
            EXPECT_NEAR(actual[j], expected, kTolerance) << "basis " << m << " subcell " << j;
        }
        auto const recovered = reconstruct(actual);
        for (size_t j = 0; j < unit.size(); ++j) {
            EXPECT_NEAR(recovered[j], unit[j], kTolerance) << "basis " << m << " output " << j;
        }
    }
}

TYPED_TEST(DgSubcell, BasisAveragesAndReconstruction) {
    constexpr int kDim = TypeParam::kDim;
    constexpr int kOrder = TypeParam::kOrder;
    constexpr Degree kDegree = TypeParam::kDegree;
    checkAverages<kDim, kOrder, kDegree>([](int m, double x) { return legendre(m, x, false); },
        dgLegendre2Subcell<double, kDim, kOrder, kDegree>,
        dgSubcell2Legendre<double, kDim, kOrder, kDegree>);
    if constexpr (kDegree == Degree::tensor) {
        auto const bernstein = [](int m, double x) {
            return binco(kOrder - 1, m) * std::pow((1 + x) / 2, m) *
                std::pow((1 - x) / 2, kOrder - 1 - m);
        };
        checkAverages<kDim, kOrder, kDegree>(bernstein, dgBernstein2Subcell<double, kDim, kOrder>,
            dgSubcell2Bernstein<double, kDim, kOrder>);
    }
}

TYPED_TEST(DgSubcell, ArbitraryAveragesPreserveMeanAndRetainedModes) {
    constexpr int kDim = TypeParam::kDim;
    constexpr int kOrder = TypeParam::kOrder;
    constexpr Degree kDegree = TypeParam::kDegree;
    typename TestFixture::Nodes data;
    for (size_t i = 0; i < data.size(); ++i) {
        data[i] = std::sin(i + 1);
    }
    double const mean = std::accumulate(data.begin(), data.end(), 0.0) / data.size();
    auto const modes = dgSubcell2Legendre<double, kDim, kOrder, kDegree>(data);
    EXPECT_NEAR(modes[0], mean, kTolerance);
    if constexpr (kDegree == Degree::tensor) {
        auto const controls = dgSubcell2Bernstein<double, kDim, kOrder>(data);
        EXPECT_NEAR(std::accumulate(controls.begin(), controls.end(), 0.0) / controls.size(), mean,
            kTolerance);
        auto const a = dgLegendre2Subcell<double, kDim, kOrder, kDegree>(modes);
        auto const b = dgBernstein2Subcell<double, kDim, kOrder>(controls);
        for (size_t i = 0; i < data.size(); ++i) {
            EXPECT_NEAR(a[i], data[i], kTolerance);
            EXPECT_NEAR(b[i], data[i], kTolerance);
        }
    } else {
        auto const full = dgSubcell2Legendre<double, kDim, kOrder, Degree::tensor>(data);
        auto const powers = referenceModes<kDim, kOrder, kDegree>();
        for (size_t m = 0; m < powers.size(); ++m) {
            int index = 0;
            for (int const p : powers[m]) {
                index = index * kOrder + p;
            }
            EXPECT_NEAR(modes[m], full[index], kTolerance) << "mode " << m;
        }
    }
}

template <typename Scalar, int dim, int order, Degree degree>
void checkSubcellLanes() {
    constexpr size_t kCells = kSquareSize<dim, order>;
    constexpr size_t kModes = kModeSize<dim, order, degree>;
    compareLanes<Scalar, kModes>([]<typename T>(std::array<T, kModes> const& x) {
        return checkBuffer<kCells>(x, dgLegendre2Subcell<T, dim, order, degree>,
            dgLegendre2Subcell<T, dim, order, degree, Placement::inPlace>);
    });
    compareLanes<Scalar, kCells>([]<typename T>(std::array<T, kCells> const& x) {
        return checkBuffer<kCells>(x, dgSubcell2Legendre<T, dim, order, degree>,
            dgSubcell2Legendre<T, dim, order, degree, Placement::inPlace>);
    });
    if constexpr (degree == Degree::tensor) {
        compareLanes<Scalar, kCells>([]<typename T>(std::array<T, kCells> const& x) {
            return checkBuffer<kCells>(x, dgBernstein2Subcell<T, dim, order>,
                dgBernstein2Subcell<T, dim, order, Placement::inPlace>);
        });
        compareLanes<Scalar, kCells>([]<typename T>(std::array<T, kCells> const& x) {
            return checkBuffer<kCells>(x, dgSubcell2Bernstein<T, dim, order>,
                dgSubcell2Bernstein<T, dim, order, Placement::inPlace>);
        });
    }
}

TYPED_TEST(DgSubcell, InPlaceAndSimdMatchScalarOperators) {
    checkSubcellLanes<float, TypeParam::kDim, TypeParam::kOrder, TypeParam::kDegree>();
    checkSubcellLanes<double, TypeParam::kDim, TypeParam::kOrder, TypeParam::kDegree>();
}

TEST(DgSubcellIntervals, PointFace) {
    std::array<double, 1> const point{3.25};
    EXPECT_EQ((checkBuffer<1>(point, dgLegendre2Subcell<double, 0, 4>,
                  dgLegendre2SubcellInPlace<double, 0, 4>)),
        point);
    EXPECT_EQ((checkBuffer<1>(point, dgSubcell2Legendre<double, 0, 4>,
                  dgSubcell2LegendreInPlace<double, 0, 4>)),
        point);
    EXPECT_EQ((checkBuffer<1>(point, dgBernstein2Subcell<double, 0, 4>,
                  dgBernstein2SubcellInPlace<double, 0, 4>)),
        point);
    EXPECT_EQ((checkBuffer<1>(point, dgSubcell2Bernstein<double, 0, 4>,
                  dgSubcell2BernsteinInPlace<double, 0, 4>)),
        point);
}

}    // namespace
