#include <array>
#include <cmath>
#include <cstddef>
#include <experimental/simd>

#include <gtest/gtest.h>

#include "dg/dg_nodal.hpp"

namespace {

template <int D, int N, Quadrature rule>
void checkBalance() {
    using DG = DgNodal<double, D, N, rule>;
    constexpr int area = ipow(N, D - 1);
    std::array<double, N * area> volume;
    std::array<double, (N + 1) * area> flux;
    for (size_t i = 0; i < volume.size(); ++i) {
        volume[i] = std::sin(i + 1);
    }
    for (size_t i = 0; i < flux.size(); ++i) {
        flux[i] = std::cos(i + 2);
    }
    for (int d = D - 1, stride = 1; d >= 0; --d, stride *= N) {
        auto const weak = DG::projectedDerivative(d, volume);
        auto const reference = DG::toSubcell(DG::weakDerivative(d, volume));
        auto const jump = DG::fluxDifference(d, flux);
        std::array<double, area> low, high;
        for (int t = 0; t < area; ++t) {
            int const j = (t / stride) * (N + 1) * stride + t % stride;
            low[t] = flux[j];
            high[t] = flux[j + N * stride];
        }
        auto const lift = [&](dg::Face face, auto averages) {
            auto const actual = DG::projectedLift(face, averages);
            if constexpr (D > 1) {
                averages = DgNodal<double, D - 1, N, rule>::fromSubcell(averages);
            }
            auto const expected = DG::toSubcell(DG::lift(face, averages));
            for (size_t i = 0; i < actual.size(); ++i) {
                EXPECT_NEAR(actual[i], expected[i], 2e-13);
            }
            return actual;
        };
        auto const left = lift(dg::toFace(d, -1), low);
        auto const right = lift(dg::toFace(d, 1), high);
        for (int t = 0; t < area; ++t) {
            double sum = 0;
            for (int i = 0; i < N; ++i) {
                int const k = (t / stride * N + i) * stride + t % stride;
                int const j = k + t / stride * stride;
                EXPECT_NEAR(weak[k], reference[k], 2e-13);
                EXPECT_NEAR(jump[k], flux[j + stride] - flux[j], 2e-14);
                double const dgRate = weak[k] + left[k] - right[k];
                double const fvRate = -0.5 * N * jump[k];
                sum += 0.375 * dgRate + 0.625 * fvRate;
            }
            // Internal fluxes cancel on each line independently of the volume flux.
            EXPECT_NEAR(sum / N, 0.5 * (low[t] - high[t]), 2e-13);
        }
    }
}

template <Quadrature rule>
void checkCubic() {
    constexpr int N = 4;
    using DG = DgNodal<double, 3, N, rule>;
    auto const& x = DG::nodes;
    std::array<double, N * N * N> u;
    for (int i = 0; i < N * N * N; ++i) {
        double const a = x[i / (N * N)], b = x[i / N % N], c = x[i % N];
        u[i] = a * a * (2 + b) + b * b * b - 3 * c;
    }
    for (int d = 0; d < 3; ++d) {
        auto const faces = DG::subcellTraces(d, u);
        ASSERT_EQ(faces.size(), (N + 1) * N * N);
        for (int i = 0; i < int(faces.size()); ++i) {
            std::array<double, 3> center{};
            int index = i;
            for (int axis = 2; axis >= 0; --axis) {
                int const width = N + int(d == axis);
                center[axis] = (2.0 * (index % width) + int(d != axis)) / N - 1;
                index /= width;
            }
            // A tangential subinterval adds its variance to the second moment.
            auto const [a, b, c] = center;
            double const a2 = a * a + (d == 0 ? 0 : 1.0 / (3 * N * N));
            double const b3 = b * b * b + (d == 1 ? 0 : b / (N * N));
            EXPECT_NEAR(faces[i], a2 * (2 + b) + b3 - 3 * c, 2e-13);
        }
    }
    double variation = 0;
    for (int i = 0; i < N; ++i) {
        variation += 16 * DG::weights[i] * std::abs(x[i]);
    }
    EXPECT_NEAR(DG::variation(0, u), variation, 2e-12);
    EXPECT_NEAR(DG::variation(1, u), 32.0 / 3, 2e-12);
    EXPECT_NEAR(DG::variation(2, u), 24, 2e-12);
    auto const original = u;
    DG::rescale(u, DG::mean(u), 0.25);
    EXPECT_NEAR(DG::mean(u), 2.0 / 3, 2e-13);
    for (size_t i = 0; i < u.size(); ++i) {
        EXPECT_NEAR(u[i], 0.5 + original[i] * 0.25, 2e-13);
    }
}

template <typename Scalar, Quadrature rule>
void checkPackedCancellation() {
    using T = std::experimental::native_simd<Scalar>;
    using DG = DgNodal<T, 2, 3, rule>;
    T const value([](auto lane) { return Scalar(lane + 1) / Scalar(T::size()); });
    std::array<T, 9> u;
    std::array<T, 3> f;
    u.fill(value);
    f.fill(value);
    auto const weak = DG::projectedDerivative(0, u);
    auto const left = DG::projectedLift(0, f);
    auto const right = DG::projectedLift(1, f);
    auto const jump = DG::fluxDifference(0, DG::subcellTraces(0, u));
    for (size_t i = 0; i < u.size(); ++i) {
        for (size_t j = 0; j < T::size(); ++j) {
            double const tol = sizeof(Scalar) == 4 ? 2e-6 : 2e-14;
            EXPECT_NEAR(weak[i][j] + left[i][j] - right[i][j], 0, tol);
            EXPECT_NEAR(jump[i][j], 0, tol);
        }
    }
}

template <Quadrature rule>
void checkProjected() {
    checkBalance<1, 1, rule>();
    checkBalance<2, 2, rule>();
    checkBalance<2, 3, rule>();
    checkBalance<3, 4, rule>();
    checkCubic<rule>();
    checkPackedCancellation<float, rule>();
    checkPackedCancellation<double, rule>();
}

TEST(DgProjected, RescaleEndpointsPreserveTinyValues) {
    using V = std::experimental::native_simd<double>;
    using DG = DgNodal<V, 1, 2>;
    V const beta([](auto i) { return double(i % 2); });
    DG::Volume data{V(1.e-24), V(2)};
    auto const before = data;
    DG::rescale(data, V(1), beta);
    for (size_t j = 0; j < data.size(); ++j) {
        for (size_t i = 0; i < V::size(); ++i) {
            EXPECT_EQ(data[j][i], beta[i] == 1 ? before[j][i] : 1);
        }
    }
    std::array<double, 2> scalar{1.e-24, 2};
    DgNodal<double, 1, 2>::rescale(scalar, 1, 1);
    EXPECT_EQ(scalar[0], 1.e-24);
}

TEST(DgProjected, GaussLegendre) {
    checkProjected<Quadrature::gaussLegendre>();
}

TEST(DgProjected, GaussLobatto) {
    checkProjected<Quadrature::gaussLobatto>();
}

}    // namespace
