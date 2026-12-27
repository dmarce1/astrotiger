#include <algorithm>
#include <array>
#include <cfenv>
#include <cmath>
#include <cstddef>
#include <experimental/simd>
#include <limits>
#include <numeric>
#include <vector>

#include <gtest/gtest.h>

#include "../src/moment_exchange.hpp"
#include "../src/transport_simd.hpp"
#include "m2_closure.hpp"
#include "m3_closure.hpp"

namespace {

template <std::size_t N>
void checkExchange() {
    using namespace radiation::moment_detail;
    constexpr double unit = 3.7, dt = .15;
    std::array<double, N> input, initial;
    for (std::size_t i = 0; i < N; ++i)
        input[i] = 1. / (i + 1);
    input[1] = -0.;
    input.back() = 1.e-100;
    normalize(initial, input, unit);
    for (std::size_t i = 0; i < N; ++i)
        EXPECT_EQ(initial[i], input[i] / unit);
    auto next = initial;
    EXPECT_TRUE(compareMoments(next, initial, true).within);
    next.back() *= .5;
    EXPECT_FALSE(compareMoments(next, initial, true).within);
    EXPECT_TRUE(compareMoments(next, initial, false).within);
    next[2] += .25;
    auto const change = compareMoments(next, initial, false);
    EXPECT_EQ(change.maximum, next[2] - initial[2]);
    EXPECT_FALSE(change.within);

    // Gray exchange overwrites input. Multigroup exchange overwrites next.
    auto gray = input, group = next, rate = next;
    std::array<double, N> grayRate;
    finishExchange(gray, gray, initial, next, unit, dt, false);
    finishExchange(group, input, initial, group, unit, dt, false);
    finishExchange(grayRate, input, initial, next, unit, dt, true);
    finishExchange(rate, input, initial, rate, unit, dt, true);
    for (std::size_t i = 0; i < N; ++i) {
        double const expected = next[i] == initial[i] ? input[i] : next[i] * unit;
        EXPECT_EQ(gray[i], expected);
        EXPECT_EQ(group[i], expected);
        EXPECT_EQ(rate[i], (next[i] - initial[i]) * unit / dt);
        EXPECT_EQ(grayRate[i], rate[i]);
    }
    EXPECT_TRUE(std::signbit(group[1]));
    EXPECT_TRUE(std::signbit(gray[1]));
}

TEST(TransportSimd, ExchangePreservesStationaryFieldsAndResolvesSmallChanges) {
    checkExchange<4>();
    checkExchange<9>();
    checkExchange<16>();
}

TEST(TransportSimd, M1ConvergenceUsesInclusiveFieldAndEnergyTolerances) {
    using radiation::moment_detail::compareMoments;
    using State = std::array<double, 4>;
    constexpr double relative = 8 * std::numeric_limits<double>::epsilon();
    for (std::size_t f = 0; f < State{}.size(); ++f) {
        State const old{1., -.5, .25, -.125};
        auto next = old;
        next[f] *= 1 + relative;
        auto const limit = compareMoments(next, old, true);
        EXPECT_TRUE(limit.within) << f;
        EXPECT_EQ(limit.maximum, relative * std::abs(old[f])) << f;
        next[f] = std::nextafter(next[f], 2 * old[f]);
        EXPECT_FALSE(compareMoments(next, old, true).within) << f;
        EXPECT_TRUE(compareMoments(next, old, false).within) << f;

        State current{}, trial{1.};
        current[0] = 1.;
        // For E itself the nearest representable difference is just below
        // the limit. The other three fields can hit the limit exactly.
        current[f] -= 2e-14;
        auto const later = compareMoments(trial, current, false);
        EXPECT_TRUE(later.within) << f;
        EXPECT_EQ(later.maximum, trial[f] - current[f]) << f;
        current[f] = std::nextafter(current[f], -1.);
        EXPECT_FALSE(compareMoments(trial, current, false).within) << f;
        current[f] = std::numeric_limits<double>::quiet_NaN();
        EXPECT_FALSE(compareMoments(trial, current, false).within) << f;
        EXPECT_FALSE(compareMoments(trial, current, true).within) << f;
    }
    State const zero{};
    State tiny{};
    tiny[3] = std::numeric_limits<double>::denorm_min();
    EXPECT_TRUE(compareMoments(zero, zero, false).within);
    EXPECT_FALSE(compareMoments(tiny, zero, false).within);
}

TEST(TransportSimd, M1UnorderedLaneFailsWithoutHidingFiniteChanges) {
    using radiation::moment_detail::compareMoments;
    using State = std::array<double, 4>;
    State const old{1., -3., 6., -10.};
    for (std::size_t f = 0; f < old.size(); ++f) {
        State trial{1., 0., 0., 0.};
        trial[f] = std::numeric_limits<double>::quiet_NaN();
        for (bool first : {true, false}) {
            auto const change = compareMoments(trial, old, first);
            EXPECT_FALSE(change.within) << f;
            EXPECT_EQ(change.maximum, f == 3 ? 6. : 10.) << f;
        }
    }
}

TEST(TransportSimd, M2StiffRatePreservesAllFieldsInPlace) {
    // The ratio unit / dt would overflow. Each individual rate is finite
    // when the normalized difference is converted before division.
    constexpr double unit = 0x1p1000, dt = 0x1p-32;
    radiation::M2 input{}, initial{}, next{}, rate{};
    for (std::size_t f = 0; f < next.size(); ++f) {
        initial[f] = (f + 1) * 0x1p-140;
        next[f] = initial[f] + (f % 2 ? -1. : 1.) * (f + 1) * 0x1p-180;
    }
    using radiation::moment_detail::finishExchange;
    finishExchange(rate, input, initial, next, unit, dt, true);
    finishExchange(next, input, initial, next, unit, dt, true);
    for (std::size_t f = 0; f < next.size(); ++f) {
        double const expected = (f % 2 ? -1. : 1.) * (f + 1) * 0x1p852;
        EXPECT_EQ(rate[f], expected) << f;
        EXPECT_EQ(next[f], expected) << f;
    }
}

TEST(TransportSimd, M2UpdatePreservesStationaryFieldsForEveryMask) {
    constexpr double unit = 4.;
    // The signs of stationary zeros must come from input. Scaling the
    // stationary large fields before applying the mask would overflow.
    radiation::M2 const input{-0., 11., 12., -0., -0., 15., 16., -0., 18.};
    constexpr double large = std::numeric_limits<double>::max();
    radiation::M2 const initial{0., large, -large, 0., 0., -large, large, 0., large};
    for (unsigned mask = 0; mask < (1u << input.size()); ++mask) {
        auto next = initial;
        auto expected = input;
        for (std::size_t f = 0; f < next.size(); ++f) {
            if (mask & (1u << f)) {
                next[f] = (f % 2 ? -1. : 1.) * (f + 1);
                expected[f] = next[f] * unit;
            }
        }
        using radiation::moment_detail::finishExchange;
        auto gray = input;
        // Only gray starts with the original bits in the destination.
        // An out-of-place update must still copy each stationary field.
        radiation::M2 separate;
        separate.fill(42.);
        auto runtime = input;
        bool volatile rate = false;
        std::feclearexcept(FE_ALL_EXCEPT);
        finishExchange(gray, gray, initial, next, unit, 1., false);
        finishExchange(separate, input, initial, next, unit, 1., false);
        finishExchange(runtime, runtime, initial, next, unit, 1., rate);
        finishExchange(next, input, initial, next, unit, 1., false);
        ASSERT_EQ(std::fetestexcept(FE_OVERFLOW | FE_INVALID), 0) << mask;
        for (std::size_t f = 0; f < next.size(); ++f) {
            for (auto const* result : {&gray, &separate, &runtime, &next}) {
                ASSERT_EQ((*result)[f], expected[f]) << mask << " field " << f;
                ASSERT_EQ(std::signbit((*result)[f]), std::signbit(expected[f]))
                    << mask << " field " << f;
            }
        }
    }
}

TEST(TransportSimd, OverlappingFacesMatchOrderedScalarFluxes) {
    using radiation::detail::M1Cell;
    constexpr int width = std::experimental::native_simd<double>::size();
    constexpr double courant = .125;
    for (int n : {1, width - 1, width, width + 1, 2 * width + 3}) {
        if (n < 1)
            continue;
        std::vector<M1Cell> input(n);
        for (int i = 0; i < n; ++i) {
            double const e = 1. + .03 * i;
            input[i] = M1Cell({i % 3 == 0 ? .95 * e : -.6 * e, .1 * e, -.2 * e, e});
        }
        for (int d = 0; d < 3; ++d) {
            for (int shift : {0, 1 % n, n / 2, n - 1}) {
                for (double tau : {0., 8.}) {
                    auto actual = input, expected = input;
                    radiation::detail::m1Faces(input.data(), actual.data(), 0, shift, n - shift, d, courant, tau);
                    radiation::detail::m1Faces(input.data(), actual.data(), n - shift, 0, shift, d, courant, tau);
                    for (int i = 0; i < n; ++i) {
                        int const j = (i + shift) % n;
                        auto const flux = solveRiemannProblem(input[i], input[j], d, tau);
                        for (int f = 0; f < 4; ++f) {
                            expected[i][f] -= courant * flux[f];
                            expected[j][f] += courant * flux[f];
                        }
                    }
                    for (int i = 0; i < n; ++i)
                        for (int f = 0; f < 4; ++f)
                            EXPECT_NEAR(expected[i][f], actual[i][f], 3.e-15) << n << " " << shift;
                }
            }
        }
    }
}

template <typename State>
void checkSplit() {
    State u, flux;
    for (std::size_t i = 0; i < u.size(); ++i) {
        u[i] = 1. + .125 * i;
        flux[i] = i % 2 ? -u[i] : .5 * u[i];
    }
    for (bool extreme : {false, true}) {
        if (extreme) {
            u[0] = flux[0] = std::numeric_limits<double>::max();
            u[1] = -std::numeric_limits<double>::denorm_min();
            flux[1] = -u[1];
            u[2] = flux[3] = u[0];
            flux[2] = u[3] = u[1];
            u.back() = std::numeric_limits<double>::max();
            flux.back() = -u.back();
        }
        State minus{}, plus{}, both{};
        std::feclearexcept(FE_ALL_EXCEPT);
        radiation::detail::addSplit(minus, plus, u, flux, .25);
        radiation::detail::addSplit(both, both, u, flux, .25);
        EXPECT_EQ(std::fetestexcept(FE_OVERFLOW | FE_INVALID), 0);
        for (std::size_t i = 0; i < u.size(); ++i) {
            EXPECT_EQ(minus[i], .25 * std::midpoint(u[i], -flux[i]));
            EXPECT_EQ(plus[i], .25 * std::midpoint(u[i], flux[i]));
            EXPECT_EQ(both[i], minus[i] + plus[i]);
        }
    }
}

TEST(TransportSimd, GraySplitHandlesTwoCellAxesAndExtremeBeams) {
    checkSplit<radiation::M2>();
    checkSplit<radiation::M3>();
}

}    // namespace
