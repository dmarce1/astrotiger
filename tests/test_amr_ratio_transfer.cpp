#include <array>
#include <cmath>
#include <cstddef>
#include <utility>

#include <gtest/gtest.h>

#include "amr_transfer.hpp"
#include "dg_reference.hpp"
#include "face.hpp"
#include "options.hpp"

namespace {

struct ScopedRatio {
    int const previous;
    explicit ScopedRatio(int ratio)
      : previous(std::exchange(globalOptions.amr.ratio, ratio)) {}
    ~ScopedRatio() {
        globalOptions.amr.ratio = previous;
    }
};

// Compile-time tables keep the original dyadic map.
static_assert(amr::prolong<1, 2>(std::array{1., 2.}, 0) == std::array{0., 1.});
static_assert(amr::restrictChild<1, 2>(std::array{1., 0.}, 1) == std::array{.5, .75});

// Independent Gauss integration of arbitrary child data. Check all projected
// modes, including mixed terms, without using the kernel's power/index tables.
template <int D, int N>
void checkProjection(int r) {
    using Ref = Dg<Shape<D, N>>;
    using Modes = typename Ref::Modes;
    auto const powers = referenceModes<D, N, Degree::total>();
    Modes input{}, roundTrip{};
    for (std::size_t m = 0; m < input.size(); ++m)
        input[m] = (int(m * 7 % 17) - 8) / 16.;

    int children = 1;
    for (int d = 0; d < D; ++d)
        children *= r;
    for (int child = 0; child < children; ++child) {
        SCOPED_TRACE(child);
        auto const fine = amr::prolong<D, N>(input, child);
        auto const back = amr::restrictChild<D, N>(fine, child);
        Modes local{}, projection{};
        for (std::size_t m = 0; m < local.size(); ++m) {
            roundTrip[m] += back[m];
            local[m] = (int((m * 5 + child) % 23) - 11) / 16.;
        }
        auto const parent = amr::restrictChild<D, N>(local, child);
        for (int q = 0; q < kSquareSize<D, N>; ++q) {
            auto const point = Ref::point(q);
            double weight = 1;
            std::array<double, D> x{};
            int part = child;
            for (int d = 0; d < D; ++d) {
                x[d] = (point[d].x + 1 + 2 * (part % r)) / r - 1;
                part /= r;
                weight *= point[d].weight / (2 * r);
            }
            double parentValue = 0, fineValue = 0, localValue = 0;
            Modes test{};
            for (std::size_t m = 0; m < input.size(); ++m) {
                double basis = 1, inverseMass = 1;
                for (int d = 0; d < D; ++d) {
                    basis *= legendre(powers[m][d], x[d], false);
                    inverseMass *= 2 * powers[m][d] + 1;
                }
                parentValue += input[m] * basis;
                double const phi = Ref::basis(q, powers[m], false);
                fineValue += fine[m] * phi;
                localValue += local[m] * phi;
                test[m] = weight * inverseMass * basis;
            }
            EXPECT_NEAR(fineValue, parentValue, kTolerance) << "node " << q;
            for (std::size_t m = 0; m < input.size(); ++m)
                projection[m] += localValue * test[m];
        }
        for (std::size_t m = 0; m < input.size(); ++m)
            EXPECT_NEAR(parent[m], projection[m], kTolerance) << "projection mode " << m;
        EXPECT_NEAR(parent[0], local[0] / children, kTolerance);
    }
    for (std::size_t m = 0; m < input.size(); ++m)
        EXPECT_NEAR(roundTrip[m], input[m], kTolerance) << "round-trip mode " << m;
}

TEST(AmrRatioTransfer, PolynomialValuesAndL2Projection) {
    for (int r : {2, 3, 4, 5}) {
        SCOPED_TRACE(r);
        ScopedRatio const ratio(r);
        checkProjection<1, 1>(r);
        checkProjection<1, 2>(r);
        checkProjection<1, 3>(r);
        checkProjection<1, 4>(r);
        checkProjection<2, 1>(r);
        checkProjection<2, 2>(r);
        checkProjection<2, 3>(r);
        checkProjection<2, 4>(r);
        checkProjection<3, 1>(r);
        checkProjection<3, 2>(r);
        checkProjection<3, 3>(r);
        checkProjection<3, 4>(r);
    }
}

template <int D, int N>
void checkFaces(int r) {
    using Ref = Dg<Shape<D, N>>;
    typename Ref::Modes cell{};
    for (std::size_t i = 0; i < cell.size(); ++i)
        cell[i] = double(i + 1) / 32;
    int count = 1;
    for (int d = 1; d < D; ++d)
        count *= r;
    for (auto face = Face<D>::begin(); face != Face<D>::end(); ++face) {
        SCOPED_TRACE(int(face));
        auto const trace = dgTrace<double, D, N>(face, cell);
        typename Ref::FaceModes sum{};
        double integral = 0;
        for (int subface = 0; subface < count; ++subface) {
            int child = 0, stride = 1, part = subface;
            for (int d = 0; d < D; ++d) {
                if (d == face.dimension()) {
                    child += (face.direction() > 0 ? r - 1 : 0) * stride;
                } else {
                    child += (part % r) * stride;
                    part /= r;
                }
                stride *= r;
            }
            auto const fine = amr::prolong<D, N>(cell, child);
            auto const edge = dgTrace<double, D, N>(face, fine);
            auto flux = amr::prolong<D - 1, N>(trace, subface);
            for (std::size_t m = 0; m < flux.size(); ++m) {
                EXPECT_NEAR(flux[m], edge[m], kTolerance);
                flux[m] += (subface + 1) * (m + 1) / 32.;
            }
            auto const coarse = amr::restrictChild<D - 1, N>(flux, subface);
            for (std::size_t m = 0; m < sum.size(); ++m)
                sum[m] += coarse[m];
            integral += dgLift<double, D, N>(face.flip(), flux)[0] / count;
        }
        auto const lift = dgLift<double, D, N>(face, sum);
        EXPECT_NEAR(lift[0], integral, kTolerance);
    }
}

// A synchronized mortar scales only tangential coordinates. In particular,
// all time modes are unchanged even on a point face in one space dimension.
template <int D>
void checkSpatial(int r) {
    constexpr int N = 4;
    using Ref = Dg<Shape<D, N>>;
    auto const powers = referenceModes<D, N, Degree::total>();
    int count = 1;
    for (int d = 1; d < D; ++d)
        count *= r;
    for (int subface = 0; subface < count; ++subface) {
        for (std::size_t m = 0; m < powers.size(); ++m) {
            typename Ref::Modes unit{};
            unit[m] = 1;
            auto const part = amr::prolongSpatial<N, D>(unit, subface);
            auto const points = dgSynthesize<double, D, N>(part);
            for (std::size_t q = 0; q < points.size(); ++q) {
                auto const node = Ref::point(q);
                double expected = legendre(powers[m][0], node[0].x, false);
                int digit = subface;
                for (int d = 1; d < D; ++d) {
                    double const x = (node[d].x + 1 + 2 * (digit % r)) / r - 1;
                    digit /= r;
                    expected *= legendre(powers[m][d], x, false);
                }
                EXPECT_NEAR(points[q], expected, kTolerance);
            }
        }
    }
}

TEST(AmrRatioTransfer, MortarsAndSpaceTimeFaces) {
    for (int r : {2, 3, 4, 5}) {
        SCOPED_TRACE(r);
        ScopedRatio const ratio(r);
        checkFaces<1, 4>(r);
        checkFaces<2, 3>(r);
        checkFaces<3, 4>(r);
        checkSpatial<1>(r);
        checkSpatial<2>(r);
        checkSpatial<3>(r);
    }
}

}    // namespace
