#include <array>
#include <cstddef>

#include <gtest/gtest.h>

#include "amr_transfer.hpp"
#include "dg_reference.hpp"
#include "face.hpp"

namespace {

template <typename Config>
class AmrTransfer : public Dg<Config> {};

using TransferShapes =
    testing::Types<Shape<1, 1>, Shape<1, 2>, Shape<1, 3>, Shape<1, 4>, Shape<2, 1>, Shape<2, 2>,
        Shape<2, 3>, Shape<2, 4>, Shape<3, 1>, Shape<3, 2>, Shape<3, 3>, Shape<3, 4>>;
TYPED_TEST_SUITE(AmrTransfer, TransferShapes, ShapeName);

template <int D>
void checkSpatialProjection() {
    constexpr int N = 3;
    using Fixture = Dg<Shape<D, N>>;
    auto const powers = referenceModes<D, N, Degree::total>();
    for (size_t m = 0; m < powers.size(); ++m) {
        typename Fixture::Modes unit{};
        unit[m] = 1;
        for (int part = 0; part < (1 << (D - 1)); ++part) {
            auto const modes = amr::prolongSpatial<N, D>(unit, part);
            auto const nodes = dgSynthesize<double, D, N>(modes);
            for (size_t q = 0; q < nodes.size(); ++q) {
                auto const point = Fixture::point(q);
                double expected = legendre(powers[m][0], point[0].x, false);
                for (int d = 1; d < D; ++d) {
                    int const sign = (part & (1 << (d - 1))) ? 1 : -1;
                    expected *= legendre(powers[m][d], (point[d].x + sign) / 2, false);
                }
                EXPECT_NEAR(nodes[q], expected, kTolerance);
            }
        }
    }
}

TEST(AmrTransfer, HalfTimeFaceLeavesAllTangentialCoordinatesUnchanged) {
    auto const check = []<int D>() {
        using Fixture = Dg<Shape<D, 3>>;
        auto const powers = referenceModes<D, 3, Degree::total>();
        for (size_t m = 0; m < powers.size(); ++m) {
            typename Fixture::Modes unit{};
            unit[m] = 1;
            for (int half : {0, 1}) {
                auto const modes = amr::prolongTime<3, D>(unit, half);
                auto const nodes = dgSynthesize<double, D, 3>(modes);
                for (size_t q = 0; q < nodes.size(); ++q) {
                    auto const x = Fixture::point(q);
                    double expected = legendre(powers[m][0], .5 * (x[0].x + 2 * half - 1), false);
                    for (int d = 1; d < D; ++d)
                        expected *= legendre(powers[m][d], x[d].x, false);
                    EXPECT_NEAR(nodes[q], expected, kTolerance);
                }
            }
        }
    };
    check.template operator()<2>();
    check.template operator()<3>();
}

TEST(AmrTransfer, LargeFiniteConstantSurvivesRestriction) {
    auto const check = []<typename T>(T a) {
        for (int child : {0, 1}) {
            T const sign = child == 0 ? -1 : 1;
            auto const modes = amr::restrictChild<1, 4>(std::array{a, T(0), T(0), T(0)}, child);
            EXPECT_EQ(modes, (std::array{a / 2, sign * (.75f * a), T(0), -sign * (.4375f * a)}));
        }
    };
    check(0x1p127f);
    check(0x1p1023);
}

TEST(AmrTransfer, SynchronizedSpaceTimeFacePreservesTimeCoordinate) {
    checkSpatialProjection<2>();
    checkSpatialProjection<3>();
}

TYPED_TEST(AmrTransfer, LegendrePolynomialsAndProjection) {
    constexpr int D = TypeParam::kDim;
    constexpr int N = TypeParam::kOrder;
    auto const powers = referenceModes<D, N, Degree::total>();
    for (size_t m = 0; m < powers.size(); ++m) {
        SCOPED_TRACE(m);
        typename TestFixture::Modes unit{}, recovered{};
        unit[m] = 1;
        for (int child = 0; child < (1 << D); ++child) {
            SCOPED_TRACE(child);
            auto const fine = amr::prolong<D, N>(unit, child);
            auto const nodes = dgSynthesize<double, D, N>(fine);
            auto const contribution = amr::restrictChild<D, N>(fine, child);
            // Independently project a single fine basis mode onto the parent
            // using Gauss quadrature on just this child's physical domain.
            typename TestFixture::Modes expected{};
            for (size_t q = 0; q < nodes.size(); ++q) {
                auto const point = TestFixture::point(q);
                double const value = TestFixture::basis(q, powers[m], false);
                for (size_t j = 0; j < powers.size(); ++j) {
                    double basis = 1;
                    double weight = 1;
                    for (int d = 0; d < D; ++d) {
                        double const sign = (child & (1 << d)) ? 1 : -1;
                        double const x = 0.5 * (point[d].x + sign);
                        basis *= legendre(powers[j][d], x, false);
                        weight *= 0.5 * point[d].weight * (powers[j][d] + 0.5);
                    }
                    if (j == m) {
                        EXPECT_NEAR(nodes[q], basis, kTolerance) << "node " << q;
                    }
                    expected[j] += weight * value * basis;
                }
            }
            auto const projected = amr::restrictChild<D, N>(unit, child);
            for (size_t j = 0; j < powers.size(); ++j) {
                EXPECT_NEAR(projected[j], expected[j], kTolerance) << "mode " << j;
                recovered[j] += contribution[j];
            }
        }
        EXPECT_EQ(recovered, unit);
    }
}

TYPED_TEST(AmrTransfer, MortarTracesAndConservativeLifts) {
    constexpr int D = TypeParam::kDim;
    constexpr int N = TypeParam::kOrder;
    typename TestFixture::Modes cell;
    for (size_t j = 0; j < cell.size(); ++j) {
        cell[j] = j + 1;
    }
    for (auto face = Face<D>::begin(); face != Face<D>::end(); ++face) {
        SCOPED_TRACE(int(face));
        auto const trace = dgTrace<double, D, N>(face, cell);
        typename TestFixture::FaceModes coarseFlux{};
        double fineIntegral = 0;
        for (int subface = 0; subface < (1 << (D - 1)); ++subface) {
            Child<D> const child(Child<D - 1>(subface), face);
            auto const fine = amr::prolong<D, N>(cell, child);
            auto flux = amr::prolong<D - 1, N>(trace, subface);
            EXPECT_EQ(flux, (dgTrace<double, D, N>(face, fine)));
            // Give each subface a distinct flux, discontinuous across the seam.
            for (size_t j = 0; j < flux.size(); ++j) {
                flux[j] += (subface + 1) * (j + 1);
            }
            auto const part = amr::restrictChild<D - 1, N>(flux, subface);
            for (size_t j = 0; j < flux.size(); ++j) {
                coarseFlux[j] += part[j];
            }
            // The DG lift is scaled by 2/h and integrated over volume h^D.
            auto const lift = dgLift<double, D, N>(face.flip(), flux);
            fineIntegral += 4.0 * lift[0] / (1 << D);
        }
        auto const lift = dgLift<double, D, N>(face, coarseFlux);
        EXPECT_EQ(2 * lift[0], fineIntegral);
    }
}

}    // namespace
