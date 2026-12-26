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

#include "../src/transport_simd.hpp"
#include "m2_closure.hpp"
#include "m3_closure.hpp"

namespace {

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
