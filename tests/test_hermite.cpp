#include <array>
#include <cmath>

#include <gtest/gtest.h>

#include "gravity_hermite.hpp"

namespace {

double monomial(int degree, int derivative, double x) {
    if (derivative > degree)
        return 0;
    double result = 1;
    for (int i = 0; i < derivative; ++i)
        result *= degree - i;
    for (int i = derivative; i < degree; ++i)
        result *= x;
    return result;
}

template <int N>
void checkRows() {
    using H = gravity::Hermite<N>;
    for (double h : {0.75, 1.5})
        for (double t : {0., 0.17, 0.5, 0.81, 1.})
            for (int d = 0; d < H::width; ++d) {
                SCOPED_TRACE(::testing::Message()
                    << "N=" << N << " h=" << h << " t=" << t << " derivative=" << d);
                auto const row = H::weights(t, h, d);
                for (int degree = 0; degree < H::width; ++degree) {
                    double value = 0, scale = 0;
                    for (int end = 0; end < 2; ++end)
                        for (int r = 0; r <= N; ++r) {
                            double const term =
                                row[end * (N + 1) + r] * monomial(degree, r, end * h);
                            value += term;
                            scale += std::abs(term);
                        }
                    // Derivatives above the degree vanish by cancellation.
                    EXPECT_NEAR(value, monomial(degree, d, t * h), 1.e-13 * (1 + scale))
                        << "degree=" << degree;
                }
            }
}

TEST(Gravity, HermiteWideCellsRetainRepresentableDerivativeWeights) {
    // The left third-derivative basis is t^3 (1-t)^4 / 6. Its seventh
    // physical derivative scales as h^-4, even when h^-7 rounds to zero.
    auto const row = gravity::Hermite<3>::weights(.5, 0x1p160, 7);
    EXPECT_EQ(row[3], std::ldexp(840., -640));
    EXPECT_EQ(row[7], row[3]);
}

TEST(Gravity, HermiteTinyFractionsRetainBothEndpointWeights) {
    // H_3L = t^3 (1-t)^4 / 6, H_3R = -t^4 (1-t)^3 / 6 before h^3.
    // In both cases 1-t rounds to one and the small power rounds to zero.
    using H = gravity::Hermite<3>;
    EXPECT_DOUBLE_EQ(H::weights(0x1p-400, 0x1p400, 0)[3], 1. / 6);
    EXPECT_DOUBLE_EQ(H::weights(0x1p-300, 0x1p400, 0)[7], -1. / 6);
    EXPECT_DOUBLE_EQ(H::weights(0x1p-600, 0x1p600, 1)[3], .5);
}

TEST(Gravity, HermitePhysicalBasis) {
    checkRows<1>();
    checkRows<2>();
    checkRows<3>();
}

template <int N>
void checkTensor() {
    using H = gravity::Hermite<N>;
    constexpr int w = H::width, p = w - 1;
    static_assert(w == 2 * N + 2 && 8 * H::components == w * w * w);
    // x^p (h-y)^p z^p has degree p in every axis. Only corner (1,0,1)
    // supplies nonzero data, including every mixed derivative through N.
    for (double h : {0.5, 2.}) {
        auto const exact = [&](int a, int b, int c, double x, double y, double z) {
            return monomial(p, a, x) * (b % 2 ? -1 : 1) * monomial(p, b, h - y) * monomial(p, c, z);
        };
        std::array<double, H::components> corner;
        int component = 0;
        for (int a = 0; a <= N; ++a)
            for (int b = 0; b <= N; ++b)
                for (int c = 0; c <= N; ++c) {
                    ASSERT_EQ(H::index(a, b, c), component);
                    corner[component++] = exact(a, b, c, h, 0, h);
                }
        int reads = 0;
        auto const read = [&](int i, int j, int k, int q) {
            ++reads;
            return i == 1 && j == 0 && k == 1 ? corner[q] : 0.;
        };
        std::array<double, 3> const t{0.875, 0.25, 0.625};
        auto const jet = H::jet(t, h, read);
        EXPECT_EQ(reads, w * w * w);
        for (int a = 0; a < w; ++a)
            for (int b = 0; b < w; ++b)
                for (int c = 0; c < w; ++c) {
                    SCOPED_TRACE(::testing::Message()
                        << "N=" << N << " h=" << h << " orders=" << a << ',' << b << ',' << c);
                    double const reference = exact(a, b, c, t[0] * h, t[1] * h, t[2] * h);
                    double const tolerance = 5.e-10 * std::abs(reference);
                    EXPECT_NEAR(jet[(a * w + b) * w + c], reference, tolerance);
                    EXPECT_NEAR(H::evaluate(t, h, {a, b, c}, read), reference, tolerance);
                }
    }
}

TEST(Gravity, HermiteMixedDerivativesAndJet) {
    checkTensor<1>();
    checkTensor<2>();
    checkTensor<3>();
}

}    // namespace
