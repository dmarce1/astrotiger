#include <array>
#include <cmath>
#include <limits>
#include <numbers>
#include <stdexcept>
#include <string>

#include <gtest/gtest.h>

#include "m3_closure.hpp"
#include "periodic_radiation.hpp"
#include "problems.hpp"

namespace {
using namespace problems::periodic;

TEST(PeriodicRadiation, BeamCellAveragesTranslateAndWrap) {
    constexpr double cold = 1e-10;
    EXPECT_DOUBLE_EQ(front(4, 8, 0)[0], cold);
    EXPECT_DOUBLE_EQ(front(4, 8, .125)[0], .5 * (1 + cold));
    EXPECT_DOUBLE_EQ(front(0, 8, 2.125)[0], .5 * (1 + cold));
    for (int n : {7, 32}) {
        long double total = 0;
        for (int i = 0; i < n; ++i) {
            total += front(i, n, .157)[0];
            auto const value = wave(i, n, .125);
            EXPECT_NEAR(std::hypot(value[1], value[2], value[3]), value[0], 1e-15);
            EXPECT_NEAR(wave(i + 1, n, .125 + 2 / (n * std::sqrt(14.)))[0], value[0], 2e-15);
        }
        EXPECT_NEAR(total / n, .5 * (1 + cold), 5e-16);
    }
}

TEST(PeriodicRadiation, ProfilesWrapFarAndNegativeCellIndices) {
    constexpr int n = 8;
    for (int i : {20, -12, std::numeric_limits<int>::min(), std::numeric_limits<int>::max()}) {
        int const cell = (i % n + n) % n;
        EXPECT_EQ(gaussianAverage(i, n), gaussianAverage(cell, n));
        EXPECT_EQ(front(i, n, .125), front(cell, n, .125));
        EXPECT_EQ(wave(i, n, .125), wave(cell, n, .125));
    }
    EXPECT_THROW(front(0, 0, 0.), std::invalid_argument);
    EXPECT_THROW(wave(0, 0, 0.), std::invalid_argument);
    EXPECT_THROW(gaussianAverage(0, -1), std::invalid_argument);
}

TEST(PeriodicRadiation, ObliqueNeighborsWrapWhenTheShiftExceedsTheWidth) {
    std::string const restart;
    EXPECT_NO_THROW(problems::runPeriodicRadiation(
        {"streaming_wave_m1", .2, 2, 1, false, 0, restart, 0}));
}

TEST(PeriodicRadiation, RejectsUnrepresentableCubeExtentsBeforeAllocation) {
    EXPECT_THROW(Telegraph(0, 0.), std::invalid_argument);
    EXPECT_THROW(Telegraph(std::numeric_limits<int>::max(), 0.), std::length_error);
    std::string const restart;
    EXPECT_THROW(problems::runPeriodicRadiation(
        {"gaussian_diffusion_m1", .2, 1291, 1, false, 0, restart, 0}), std::length_error);
}

TEST(PeriodicRadiation, TelegraphRejectsIndicesOutsideStoredOctant) {
    Telegraph const ref(7, 0.);
    EXPECT_NO_THROW(ref(3, 3, 3));
    EXPECT_THROW(ref(0, -1, 0), std::out_of_range);
    EXPECT_THROW(ref(4, 0, 0), std::out_of_range);
    EXPECT_THROW(ref(0, 0, 4), std::out_of_range);
}

TEST(PeriodicRadiation, TelegraphMatchesInitialGaussianAveragesAndFluxSymmetry) {
    for (int n : {7, 16}) {
        Telegraph const initial(n, 0), evolved(n, .2);
        double total = 0;
        for (int i = 0; i < n; ++i)
            total += gaussianAverage(i, n);
        EXPECT_NEAR(total / n, .1 * std::sqrt(std::numbers::pi), 2e-16);
        for (int i = 0; i < (n + 1) / 2; ++i) {
            for (int j = 0; j < (n + 1) / 2; ++j) {
                for (int k = 0; k < (n + 1) / 2; ++k) {
                    auto const a = initial(i, j, k);
                    double const e = 1 +
                        .01 * gaussianAverage(i + n / 2, n) * gaussianAverage(j + n / 2, n) *
                            gaussianAverage(k + n / 2, n);
                    EXPECT_NEAR(a[0], e, 4e-16);
                    EXPECT_EQ(a[1], 0);
                }
            }
        }
        EXPECT_GT(evolved(1, 0, 0)[1], 0);
        EXPECT_DOUBLE_EQ(evolved(1, 0, 0)[1], evolved(0, 1, 0)[2]);
        EXPECT_LT(evolved(0, 0, 0)[0], initial(0, 0, 0)[0]);
    }
}

TEST(PeriodicRadiation, ReflectionRespectsCubicParityAndTraces) {
    radiation::M3 const state{8, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15};
    auto const q = radiation::thirdMoment(state);
    for (int d = 0; d < 3; ++d) {
        auto mirrored = state;
        reflectTensor(mirrored, d);
        auto const image = radiation::thirdMoment(mirrored);
        for (int i = 0; i < 3; ++i) {
            for (int j = i; j < 3; ++j) {
                for (int k = j; k < 3; ++k) {
                    int const parity = ((i == d) + (j == d) + (k == d)) % 2 ? -1 : 1;
                    EXPECT_EQ(image(i, j, k), parity * q(i, j, k));
                }
            }
        }
        reflectTensor(mirrored, d);
        EXPECT_EQ(mirrored, state);
    }
}

TEST(PeriodicRadiation, SingleCellDiffusionIsStationary) {
    std::string const restart;
    for (auto name : {"gaussian_diffusion_m1", "gaussian_diffusion_m2", "gaussian_diffusion_m3"}) {
        SCOPED_TRACE(name);
        EXPECT_NO_THROW(problems::runPeriodicRadiation({name, .2, 1, 1, false, 0, restart, 0}));
    }
}

TEST(PeriodicRadiation, EvenAndOddCubesConserveEnergyAndNetFlux) {
    std::string const restart;
    for (int n : {5, 8}) {
        for (auto name : {"streaming_wave_m1", "streaming_wave_m2", "streaming_wave_m3",
                 "streaming_front_m1", "streaming_front_m2", "streaming_front_m3",
                 "gaussian_diffusion_m1", "gaussian_diffusion_m2", "gaussian_diffusion_m3"}) {
            SCOPED_TRACE(name);
            EXPECT_NO_THROW(problems::runPeriodicRadiation({name, .2, n, 1, false, 0, restart, 0}));
        }
    }
}
}    // namespace
