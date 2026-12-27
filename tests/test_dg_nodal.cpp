#include <array>
#include <cmath>
#include <cstddef>
#include <experimental/simd>
#include <limits>
#include <numeric>

#include <gtest/gtest.h>

#include "dg/dg_nodal.hpp"
#include "dg/dg_tables.hpp"

namespace {

TEST(DgNodal, RepresentableMeansAtExtremeScales) {
    using DG = DgNodal<double, 3, 2>;
    DG::Volume values;
    for (double const value :
        {std::numeric_limits<double>::denorm_min(), std::numeric_limits<double>::max()}) {
        values.fill(value);
        EXPECT_EQ(DG::mean(values), value);
    }
    values.fill(0x1p1022);
    values[0] = 0;
    EXPECT_EQ(DG::mean(values), 0.875 * 0x1p1022);
}

TEST(DgNodal, TwoPointSlopesAvoidOverflowWithoutLosingTinyDifferences) {
    using DG = DgNodal<double, 1, 2, Quadrature::gaussLobatto>;
    double const big = std::numeric_limits<double>::max();
    auto const slope = DG::strongDerivative(0, {-big, big});
    EXPECT_EQ(slope[0], big);
    EXPECT_EQ(slope[1], big);

    using Pack = std::experimental::fixed_size_simd<double, 3>;
    using Packed = DgNodal<Pack, 1, 2, Quadrature::gaussLobatto>;
    double const tiny = std::numeric_limits<double>::denorm_min();
    Packed::Volume data{Pack(big), Pack(big)};
    data[1][0] = -big;
    data[0][1] = -tiny;
    data[1][1] = tiny;
    Packed::strongDerivative<Placement::inPlace>(0, data);
    for (auto const& value : data) {
        EXPECT_EQ(value[0], -big);
        EXPECT_EQ(value[1], tiny);
        EXPECT_EQ(value[2], 0.);
    }
}

TEST(DgNodal, PointModeHasIndexZero) {
    constexpr auto& modes = dg_detail::gradedPowers<0, 3>;
    static_assert(modes.size() == 1);
    EXPECT_EQ(dg_detail::gradedIndex(modes.front()), 0);
}

TEST(DgNodal, LargeDerivativesPreserveOtherLanesAndTheVariation) {
    using Pack = std::experimental::fixed_size_simd<double, 3>;
    using DG = DgNodal<Pack, 1, 3, Quadrature::gaussLobatto>;
    double const big = .75 * std::numeric_limits<double>::max();
    double const tiny = std::numeric_limits<double>::denorm_min();
    DG::Volume data{Pack(big), Pack(big), Pack(big)};
    data[0][0] = -big;
    data[1][0] = 0;
    data[0][1] = -tiny;
    data[1][1] = 0;
    data[2][1] = tiny;
    DG::strongDerivative<Placement::inPlace>(0, data);
    for (auto const& slope : data) {
        EXPECT_DOUBLE_EQ(slope[0], big);
        EXPECT_EQ(slope[1], tiny);
        EXPECT_EQ(slope[2], 0.);
    }

    using Scalar = DgNodal<double, 1, 3, Quadrature::gaussLobatto>;
    double const full = std::numeric_limits<double>::max();
    double const variation = Scalar::variation(0, {-big, -.2 * full, -.1 * full});
    EXPECT_NEAR(variation / full, Scalar::variation(0, {-.75, -.2, -.1}), 2.e-15);

    using Gauss = DgNodal<double, 1, 3>;
    auto const slope = Gauss::strongDerivative(0, {-.55 * full, 0., .55 * full});
    for (double x : slope) {
        EXPECT_NEAR(x / full, .55 / Gauss::nodes[2], 2.e-15);
    }
}

TEST(DgNodal, SubnormalMeansRoundAfterSummingAndRescalingFixesConstants) {
    using DG = DgNodal<double, 2, 2>;
    double const tiny = std::numeric_limits<double>::denorm_min();
    DG::Volume data{tiny, 0., tiny, tiny};
    EXPECT_EQ(DG::mean(data), tiny);
    data.fill(tiny);
    DG::rescale(data, tiny, .5);
    for (double x : data) {
        EXPECT_EQ(x, tiny);
    }

    using Pack = std::experimental::fixed_size_simd<double, 2>;
    using Packed = DgNodal<Pack, 2, 2>;
    Packed::Volume lanes{Pack(-tiny), Pack(0.), Pack(-tiny), Pack(-tiny)};
    for (int i = 0; i < 4; ++i) {
        lanes[i][1] = (i % 2 ? -1. : 1.) * std::numeric_limits<double>::max();
    }
    auto const mean = Packed::mean(lanes);
    EXPECT_EQ(mean[0], -tiny);
    EXPECT_EQ(mean[1], 0.);
}

TEST(DgNodal, ConstantMeansAreIndependentOfOtherSimdLanes) {
    using Pack = std::experimental::fixed_size_simd<double, 2>;
    using DG = DgNodal<Pack, 1, 2>;
    double const tiny = std::numeric_limits<double>::denorm_min();
    DG::Volume values{Pack(tiny), Pack(tiny)};
    values[0][1] = 0;
    values[1][1] = 2;
    auto const mean = DG::mean(values);
    EXPECT_EQ(mean[0], tiny);
    EXPECT_EQ(mean[1], 1);
}

constexpr double kTolerance = 3e-13;

template <size_t count>
void checkValues(
    std::array<double, count> const& actual, std::array<double, count> const& expected) {
    for (size_t i = 0; i < count; ++i) {
        EXPECT_NEAR(actual[i], expected[i], kTolerance) << "entry " << i;
    }
}

template <int N, Quadrature rule>
void checkLine() {
    using DG = DgNodal<double, 1, N, rule>;
    SCOPED_TRACE(N);
    if constexpr (N == 1) {
        EXPECT_EQ(DG::nodes[0], 0);
    } else if constexpr (rule == Quadrature::gaussLobatto) {
        EXPECT_EQ(DG::nodes.front(), -1);
        EXPECT_EQ(DG::nodes.back(), 1);
    }
    constexpr int exact = rule == Quadrature::gaussLegendre || N == 1 ? 2 * N - 1 : 2 * N - 3;
    for (int p = 0; p <= exact; ++p) {
        double integral = 0;
        for (int i = 0; i < N; ++i) {
            integral += DG::weights[i] * std::pow(DG::nodes[i], p);
        }
        EXPECT_NEAR(integral, p % 2 ? 0.0 : 2.0 / (p + 1), kTolerance) << "power " << p;
    }

    typename DG::Volume constant;
    constant.fill(1.0e20);
    for (double slope : DG::strongDerivative(0, constant)) {
        EXPECT_EQ(slope, 0.0);
    }
    EXPECT_EQ(DG::variation(0, constant), 0.0);

    // Row p expands t^p in P_k(x), with t = (1+x)/2. The highest Lobatto
    // mode must interpolate exactly even though its square is underintegrated.
    constexpr double coefficients[4][4] = {
        {1}, {0.5, 0.5}, {1.0 / 3, 0.5, 1.0 / 6}, {0.25, 0.45, 0.25, 0.05}};
    for (int p = 0; p < N; ++p) {
        SCOPED_TRACE(p);
        typename DG::Volume u, slope, modes, controls, cells;
        for (int i = 0; i < N; ++i) {
            double const t = (1 + DG::nodes[i]) / 2;
            u[i] = std::pow(t, p);
            slope[i] = p == 0 ? 0 : 0.5 * p * std::pow(t, p - 1);
            modes[i] = coefficients[p][i];
            controls[i] = i < p ? 0 : double(binco(i, p)) / binco(N - 1, p);
            cells[i] =
                N * (std::pow((i + 1.0) / N, p + 1) - std::pow(double(i) / N, p + 1)) / (p + 1);
        }
        EXPECT_NEAR(DG::mean(u), 1.0 / (p + 1), kTolerance);
        checkValues(DG::toLegendre(u), modes);
        checkValues(DG::fromLegendre(modes), u);
        checkValues(DG::toBernstein(u), controls);
        checkValues(DG::fromBernstein(controls), u);
        checkValues(DG::toSubcell(u), cells);
        checkValues(DG::fromSubcell(cells), u);
        checkValues(DG::strongDerivative(0, u), slope);
        auto const left = DG::lift(0, {double(p == 0)});
        auto const right = DG::lift(1, {1.0});
        auto const weak = DG::weakDerivative(0, u);
        for (int i = 0; i < N; ++i) {
            EXPECT_NEAR(weak[i] + left[i] - right[i], -slope[i], kTolerance);
        }
    }
}

template <int D, int N, Quadrature rule>
void checkTensor() {
    using DG = DgNodal<double, D, N, rule>;
    using Surface = DgNodal<double, D - 1, N, rule>;
    typename DG::Volume u, v, weighted;
    for (size_t i = 0; i < u.size(); ++i) {
        u[i] = std::sin(i + 1);
        v[i] = std::cos(2 * i + 1);
        weighted[i] = u[i];
        for (int d = 0; d < D; ++d) {
            weighted[i] *= DG::weights[i / ipow(N, d) % N];
        }
    }
    checkValues(DG::mass(u), weighted);
    checkValues(DG::inverseMass(weighted), u);
    EXPECT_NEAR(DG::mean(u), std::accumulate(weighted.begin(), weighted.end(), 0.0) / ipow(2, D),
        kTolerance);
    checkValues(DG::fromLegendre(DG::toLegendre(u)), u);
    checkValues(DG::fromBernstein(DG::toBernstein(u)), u);
    checkValues(DG::fromSubcell(DG::toSubcell(u)), u);

    auto const dot = [](auto const& a, auto const& b) {
        return std::inner_product(a.begin(), a.end(), b.begin(), 0.0);
    };
    for (int d = 0; d < D; ++d) {
        SCOPED_TRACE(d);
        auto const strong = DG::strongDerivative(d, u);
        auto const weak = DG::weakDerivative(d, u);
        EXPECT_NEAR(dot(strong, DG::mass(v)), dot(weighted, DG::weakDerivative(d, v)), kTolerance);
        typename DG::Volume boundary{};
        for (dg::Sign const sign : {-1, 1}) {
            auto const face = dg::toFace(d, sign);
            auto const trace = DG::trace(face, u);
            auto const lift = DG::lift(face, trace);
            EXPECT_NEAR(
                dot(lift, DG::mass(v)), dot(trace, Surface::mass(DG::trace(face, v))), kTolerance);
            for (size_t i = 0; i < u.size(); ++i) {
                boundary[i] += sign * lift[i];
            }
            // Insert the endpoint in the normal axis, leaving tangential digits in order.
            int const stride = ipow(N, D - 1 - d);
            for (int j = 0; j < int(trace.size()); ++j) {
                int const base = j / stride * stride * N + j % stride;
                double expected = 0;
                for (int k = 0; k < N; ++k) {
                    double term = u[base + k * stride];
                    for (int m = 0; m < N; ++m) {
                        if (k != m) {
                            term *= (sign - DG::nodes[m]) / (DG::nodes[k] - DG::nodes[m]);
                        }
                    }
                    expected += term;
                }
                EXPECT_NEAR(trace[j], expected, kTolerance);
            }
        }
        for (size_t i = 0; i < u.size(); ++i) {
            EXPECT_NEAR(strong[i] + weak[i], boundary[i], kTolerance);
        }
    }
}

template <typename Scalar, Quadrature rule>
void checkPacked() {
    using Pack = std::experimental::native_simd<Scalar>;
    using DG = DgNodal<Pack, 2, 3, rule>;
    using Single = DgNodal<Scalar, 2, 3, rule>;
    typename DG::Volume u;
    for (size_t i = 0; i < u.size(); ++i) {
        u[i] = Pack([i](auto lane) { return Scalar(std::sin((i + 1) * (lane + 1))); });
    }
    auto const compare = [&](auto const& packed, auto op) {
        for (size_t lane = 0; lane < Pack::size(); ++lane) {
            typename Single::Volume data;
            for (size_t i = 0; i < data.size(); ++i) {
                data[i] = u[i][lane];
            }
            auto const expected = op(data);
            for (size_t i = 0; i < expected.size(); ++i) {
                EXPECT_EQ(packed[i][lane], expected[i]) << "lane " << lane << " entry " << i;
            }
        }
    };
    constexpr auto inPlace = Placement::inPlace;
    auto data = u;
    EXPECT_EQ(&DG::template toSubcell<inPlace>(data), &data);
    compare(data, Single::template toSubcell<>);
    data = u;
    EXPECT_EQ(&DG::template inverseMass<inPlace>(data), &data);
    compare(data, Single::template inverseMass<>);
    data = u;
    EXPECT_EQ(&DG::template strongDerivative<inPlace>(0, data), &data);
    compare(data, [](auto const& x) { return Single::strongDerivative(0, x); });
    data = u;
    EXPECT_EQ(&DG::template weakDerivative<inPlace>(1, data), &data);
    compare(data, [](auto const& x) { return Single::weakDerivative(1, x); });
}

TEST(DgNodal, GaussLegendre) {
    constexpr auto rule = Quadrature::gaussLegendre;
    checkLine<1, rule>();
    checkLine<2, rule>();
    checkLine<3, rule>();
    checkLine<4, rule>();
    checkTensor<2, 4, rule>();
    checkTensor<3, 3, rule>();
    checkPacked<float, rule>();
}

TEST(DgNodal, GaussLobatto) {
    constexpr auto rule = Quadrature::gaussLobatto;
    checkLine<1, rule>();
    checkLine<2, rule>();
    checkLine<3, rule>();
    checkLine<4, rule>();
    checkTensor<2, 4, rule>();
    checkTensor<3, 3, rule>();
    checkPacked<double, rule>();
}

}    // namespace
