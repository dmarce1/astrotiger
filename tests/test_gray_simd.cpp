#include <array>
#include <cmath>
#include <cstddef>
#include <experimental/simd>

#include <gtest/gtest.h>

#include "../src/gray_boundary.hpp"
#include "../src/gray_simd.hpp"
#include "../src/gray_slab_correction.hpp"
#include "dg/dg_matrices.hpp"

namespace {

namespace angular = radiation::gray::angular;
using Scalar = std::experimental::simd<double, std::experimental::simd_abi::scalar>;

template <int n, typename V, std::size_t N>
auto integrate(std::array<double, N> const& alpha) {
    using Rule = dg_detail::Rule<n, Quadrature::gaussLegendre>;
    std::array<V, 2 * N> sum{};
    bool const valid = angular::sphere<Rule, V>(alpha, [&](auto const& m, auto const& p) {
        for (std::size_t i = 0; i < N; ++i) {
            bool const odd = N == 9 ? i >= 6 : (i >= 1 && i <= 3) || (i >= 9 && i < 16);
            sum[i] += m[i] * (odd ? p.odd : p.even);
            sum[i + N] += m[i] * (odd ? p.hOdd : p.hEven);
        }
    });
    EXPECT_TRUE(valid);
    std::array<double, 2 * N> result;
    for (std::size_t i = 0; i < result.size(); ++i) {
        result[i] = std::experimental::reduce(sum[i]);
    }
    return result;
}

template <int n, std::size_t N>
void compareSphere(std::array<double, N> const& alpha) {
    auto const reference = integrate<n, Scalar>(alpha);
    auto const packed = integrate<n, angular::Pack<2 * n>>(alpha);
    for (std::size_t i = 0; i < packed.size(); ++i) {
        EXPECT_NEAR(packed[i], reference[i], 2e-14 * (1 + std::abs(reference[i]))) << i;
    }
}

TEST(GraySimd, SphereMatchesScalarMomentsAndDerivativeWeights) {
    std::array<double, 9> const m2{1, .17, -.03, .08, -.13, -.04, .08, -.2, .11};
    std::array<double, 16> const m3{
        1, .08, -.2, .11, .17, -.03, .08, -.13, -.04, .12, .02, -.04, .07, -.1, .09, .06};
    std::array<double, 25> const m4{1, .08, -.2, .11, .17, -.03, .08, -.13, -.04, .12,
        .02, -.04, .07, -.1, .09, .06, -.07, .12, .05, .13, .02, -.08, .07, .1, .06};
    compareSphere<16>(m4);
    compareSphere<10>(m4);
    compareSphere<16>(m2);
    compareSphere<16>(m3);
    compareSphere<10>(m2);
    compareSphere<10>(m3);
}

template <int n, std::size_t N, std::size_t H = 2 * N - 1>
void compareSlab(std::array<double, N> const& alpha) {
    using Rule = dg_detail::Rule<n, Quadrature::gaussLegendre>;
    std::array<double, N + 1> moments;
    std::array<double, H> gram;
    ASSERT_TRUE(angular::slab<Rule>(alpha, moments, gram));

    // Independent scalar sum over the full polar rule without pairing.
    std::array<long double, N + 1> reference{};
    std::array<long double, H> derivative{};
    for (int i = 0; i < n; ++i) {
        auto const x = Rule::nodes[i];
        long double a = 0;
        for (std::size_t k = N; k-- > 0;) {
            a = a * x + alpha[k];
        }
        long double w = 0.5L * Rule::weights[i] / (a * a * a * a);
        for (std::size_t k = 0; k < gram.size(); ++k) {
            if (k < moments.size()) {
                reference[k] += w;
            }
            derivative[k] += 4 * w / a;
            w *= x;
        }
    }
    for (std::size_t i = 0; i < moments.size(); ++i) {
        EXPECT_NEAR(moments[i], double(reference[i]), 2e-14) << i;
    }
    for (std::size_t i = 0; i < gram.size(); ++i) {
        EXPECT_NEAR(gram[i], double(derivative[i]), 2e-14) << i;
    }
}

TEST(GraySimd, SlabMatchesFullPolarRuleIncludingOddHalfRule) {
    std::array<double, 3> const m2{1.2, .17, -.11};
    std::array<double, 4> const m3{1.2, -.12, .07, .08};
    std::array<double, 5> const m4{1.2, -.12, .07, .08, -.2};
    compareSlab<16>(m4);
    compareSlab<10>(m4);
    compareSlab<16>(m2);
    compareSlab<16, 3, 6>(m2);
    compareSlab<16>(m3);
    compareSlab<16, 4, 8>(m3);
    compareSlab<16, 5, 10>(m4);
    compareSlab<10>(m2);
    compareSlab<10>(m3);
}

template <std::size_t N>
void checkCorrection(std::array<double, N> const& alpha) {
    using Rule = dg_detail::Rule<64, Quadrature::gaussLegendre>;
    // Forward moments of a prescribed positive angular polynomial.
    std::array<long double, N + 1> sum{};
    for (std::size_t j = 0; j < Rule::nodes.size(); ++j) {
        long double const mu = Rule::nodes[j];
        long double z = 0;
        for (std::size_t i = N; i-- > 0;) {
            z = z * mu + alpha[i];
        }
        long double mass = Rule::weights[j] / (z * z * z * z);
        for (auto& u : sum) {
            u += mass;
            mass *= mu;
        }
    }
    std::array<double, N> target;
    for (std::size_t i = 0; i < N; ++i) {
        target[i] = double(sum[i] / sum[0]);
    }
    double value, reflected;
    ASSERT_TRUE(radiation::gray::predict::corrected<Rule>(target, value));
    EXPECT_NEAR(value, double(sum.back() / sum[0]), 3.e-13);
    target[1] *= -1;
    target[3] *= -1;
    ASSERT_TRUE(radiation::gray::predict::corrected<Rule>(target, reflected));
    EXPECT_EQ(reflected, N == 4 ? value : -value);
}

TEST(GraySimd, CorrectedSlabRecoversForwardMomentsAndParity) {
    for (double const s : {1.e-5, .1, .5, 1.}) {
        checkCorrection(std::array{1., -.19 * s, .08 * s, .11 * s});
        checkCorrection(std::array{1., .12 * s, -.11 * s, .06 * s, .04 * s});
    }
}

TEST(GraySimd, IndependentSkewAndPredictorLimits) {
    using Rule = dg_detail::Rule<64, Quadrature::gaussLegendre>;
    using radiation::gray::predict::corrected;
    double value;
    for (double const q : {-1.e-18, 1.e-18}) {
        ASSERT_TRUE(corrected<Rule>(std::array{1., 0., 1. / 3, q, .2}, value));
        // First variation has no Legendre degree five at isotropy.
        EXPECT_NEAR(value, (70. / 63) * q, 1.e-30);
    }
    EXPECT_FALSE(corrected<Rule>(std::array{1., .9, .85, .81}, value));
    EXPECT_FALSE(corrected<Rule>(std::array{1., 0., .05, 0.}, value));
    EXPECT_FALSE(corrected<Rule>(std::array{1., 0., .3, .11}, value));
    EXPECT_FALSE(corrected<Rule>(std::array{1., 0., .3, 0., .27}, value));
}

TEST(GraySimd, OutgoingHemispheresUseMappedAndUnmappedRules) {
    using Rule = dg_detail::Rule<16, Quadrature::gaussLegendre>;
    using Slab = std::array<double, 4>;
    Slab const isotropic{1., 0., 0., 0.};
    for (int side : {-1, 1}) {
        auto const mapped = radiation::gray::outgoing<Rule>(1., side, isotropic, {0., 1. / 3, 0., .2});
        // A mismatched full flux requests the original discrete polar grid.
        auto const discrete = radiation::gray::outgoing<Rule>(1., side, isotropic, {});
        for (int k = 0; k < 4; ++k) {
            double const sign = k % 2 == 0 ? side : 1;
            EXPECT_NEAR(mapped[k], sign * .5 / (k + 2), 1e-15);
            long double sum = 0;
            for (int i = 8; i < 16; ++i)
                sum += .5L * Rule::weights[i] * std::pow(side * Rule::nodes[i], k + 1);
            EXPECT_NEAR(discrete[k], double(sum), 1e-15);
        }
    }
}

TEST(GraySimd, OneNonpositiveDenominatorRejectsWholeTrial) {
    using Rule = dg_detail::Rule<16, Quadrature::gaussLegendre>;
    // Only the last positive latitude violates a > |b|.
    std::array<double, 3> const alpha{.98, 1., 0.};
    std::array<double, 4> moments;
    std::array<double, 5> gram;
    EXPECT_FALSE(angular::slab<Rule>(alpha, moments, gram));

    // Center a narrow negative cap on the last azimuth of the first ring.
    auto const [c, s] = angular::ring<16>[31];
    double const z = Rule::nodes[8], d = std::sqrt(1 - z * z);
    std::array<double, 9> const trial{.999, 0, 0, 0, 0, 0, d * c, d * s, z};
    bool const valid = angular::sphere<Rule, angular::Pack<32>>(
        trial, [](auto const&, auto const&) {});
    EXPECT_FALSE(valid);
}

}    // namespace
