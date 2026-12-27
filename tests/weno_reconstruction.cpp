#include <array>
#include <cfenv>
#include <cmath>
#include <cstddef>
#include <limits>

#include <gtest/gtest.h>

#include "weno.hpp"

namespace {

static_assert(weno::radius<1> == 0 && weno::radius<2> == 1 && weno::radius<3> == 1 &&
    weno::radius<4> == 2 && weno::radius<5> == 2);

TEST(WenoReconstruction, MeanAndSingleReadPerCell) {
    int reads = 0;
    auto const constant = weno::reconstruct<double, 3, 1>([&](auto const& offset) {
        ++reads;
        EXPECT_EQ(offset, (std::array<int, 3>{}));
        return -4.0;
    });
    EXPECT_EQ(reads, 1);
    EXPECT_EQ(constant[0], -4);
    std::array<int, 125> visits{};
    auto const modes = weno::reconstruct<float, 3, 5>([&](auto const& offset) {
        int index = 0;
        for (int const j : offset) {
            EXPECT_LE(std::abs(j), 2);
            index = 5 * index + j + 2;
        }
        ++visits.at(index);
        return 1.75e-30f;
    });
    for (int const count : visits) {
        EXPECT_EQ(count, 1);
    }
    EXPECT_EQ(modes[0], 1.75e-30f);
    for (size_t i = 1; i < modes.size(); ++i) {
        EXPECT_EQ(modes[i], 0);
    }
}

// Products of linear functions equal their own cell averages. Check actual
// graded and tensor indices independently of the solver's modal index map.
TEST(WenoReconstruction, MixedModesInThreeDimensions) {
    auto const sample = [](auto const& offset) {
        double const x = 2 * offset[0], y = 2 * offset[1], z = 2 * offset[2];
        return 2 + 3 * x - 4 * y + 5 * z + 7 * x * y - 11 * x * z + 13 * y * z - 17 * x * y * z;
    };
    auto const total = weno::reconstruct<double, 3, 4>(sample);
    double const expected[] = {2, 5, -4, 3, 0, 13, 0, -11, 7, 0, 0, 0, 0, 0, 0, -17, 0, 0, 0, 0};
    for (size_t i = 0; i < total.size(); ++i) {
        EXPECT_NEAR(total[i], expected[i], 2e-12) << i;
    }
    auto const compact = weno::reconstruct<double, 3, 3>(sample);
    for (size_t i = 0; i < compact.size(); ++i) {
        EXPECT_NEAR(compact[i], expected[i], 2e-12) << i;
    }
    auto const tensor = weno::reconstruct<double, 3, 2, Degree::tensor>(sample);
    double const product[] = {2, 5, -4, 13, 3, -11, 7, -17};
    for (size_t i = 0; i < tensor.size(); ++i) {
        EXPECT_NEAR(tensor[i], product[i], 2e-12) << i;
    }
}

TEST(WenoReconstruction, FitsAveragesOfLegendrePolynomials) {
    // Averages of P1, P2 and P3 on [2j-1, 2j+1] are 2j, 6j^2 and 20j^3+2j.
    auto const quadratic = [](auto const& offset) {
        double const j = offset[0];
        return 4 + j + 1.5 * j * j;
    };
    auto const cubic = [&](auto const& offset) {
        double const j = offset[0];
        return quadratic(offset) - 0.125 * (20 * j * j * j + 2 * j);
    };
    auto const fifth = weno::reconstruct<double, 1, 5>(quadratic);
    auto const seventh = weno::reconstruct<double, 1, 7>(cubic);
    double const expected[] = {4, 0.5, 0.25, -0.125, 0, 0, 0};
    for (size_t k = 0; k < fifth.size(); ++k) {
        EXPECT_NEAR(fifth[k], k < 3 ? expected[k] : 0, 1e-13);
    }
    for (size_t k = 0; k < seventh.size(); ++k) {
        EXPECT_NEAR(seventh[k], expected[k], 1e-13);
    }
}

template <int N>
void checkAccuracy() {
    auto const error = [](double h) {
        double const average = std::sinh(0.5 * h) / (0.5 * h);
        auto const modes = weno::reconstruct<double, 1, N>(
            [&](auto const& p) { return average * std::exp(h * p[0]); }, h);
        EXPECT_EQ(modes[0], average);
        double right = 0;
        for (double const m : modes) {
            right += m;
        }
        return std::abs(right - std::exp(0.5 * h));
    };
    EXPECT_GT(error(0.125), std::exp2(N - 0.35) * error(0.0625)) << N;
}

TEST(WenoReconstruction, SmoothFaceConvergence) {
    checkAccuracy<1>();
    checkAccuracy<2>();
    checkAccuracy<3>();
    checkAccuracy<4>();
    checkAccuracy<5>();
}

TEST(WenoReconstruction, MirroredStencilHasExactlyZeroSlope) {
    for (double const center : {-0.17, 0., 0.29, 1.}) {
        auto const sample = [=](auto const &p) { return p[0] ? 0.37 : center; };
        auto const modes = weno::reconstruct<double, 1, 3>(sample, 0.013);
        EXPECT_EQ(modes[0], center);
        EXPECT_EQ(modes[1], 0.);
        EXPECT_EQ(modes, (weno::reconstruct<double, 1, 3>(sample, 0.013)));
    }
}

TEST(WenoReconstruction, SmoothExtremum) {
    auto const error = [](double h) {
        double const average = std::sin(0.5 * h) / (0.5 * h);
        auto const modes = weno::reconstruct<double, 1, 3>(
            [&](auto const& p) { return average * std::cos(h * (p[0] + 0.3)); }, h);
        return std::abs(modes[0] + modes[1] + modes[2] - std::cos(0.8 * h));
    };
    EXPECT_GT(error(0.125), 7 * error(0.0625));
}

template <int N>
void checkJump() {
    for (int const sign : {-1, 1}) {
        auto const modes = weno::reconstruct<double, 1, N>(
            [=](auto const& p) { return sign * p[0] > 0 ? 1.0 : 0.125; }, 1.0 / 64);
        EXPECT_EQ(modes[0], 0.125);
        double variation = 0;
        for (int k = 1; k < N; ++k) {
            variation += std::abs(modes[k]);
        }
        EXPECT_LT(variation, 1e-5) << N;
    }
}

TEST(WenoReconstruction, AvoidsDiscontinuousSubstencils) {
    checkJump<2>();
    checkJump<3>();
    checkJump<4>();
    checkJump<5>();
    checkJump<7>();
}

template <typename T, int N>
void checkScaling(T small, T large) {
    auto const evaluate = [](T factor) {
        return weno::reconstruct<T, 1, N>([=](auto const& p) {
            T const i = T(p[0]);
            return factor * (T(2) + T(0.25) * i + T(0.125) * i * i);
        }, T(0.01));
    };
    auto const reference = evaluate(T(1));
    for (T const scale : {small, large}) {
        std::feclearexcept(FE_ALL_EXCEPT);
        auto const modes = evaluate(scale);
        EXPECT_EQ(std::fetestexcept(FE_DIVBYZERO | FE_INVALID | FE_OVERFLOW), 0);
        for (int k = 0; k < N; ++k) {
            EXPECT_NEAR(modes[k] / scale, reference[k], 32 * std::numeric_limits<T>::epsilon());
        }
    }
}

TEST(WenoReconstruction, ScaleInvariantWeights) {
    checkScaling<float, 3>(1e-30f, 1e30f);
    checkScaling<double, 3>(1e-275, 1e275);
    checkScaling<double, 5>(1e-275, 1e275);
}

}    // namespace
