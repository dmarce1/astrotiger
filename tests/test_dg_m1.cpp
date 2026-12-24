#include <array>
#include <cmath>
#include <cstddef>
#include <experimental/simd>
#include <limits>

#include <gtest/gtest.h>

#include "dg/dg_m1.hpp"
#include "dg/dg_transforms.hpp"
#include "dg_m1_reference.hpp"
#include "dg_reference.hpp"
#include "radiation_state.hpp"

namespace {

enum class Profile { smooth, vacuum, beam, tangent, margin, nearBeam, joint, highest, dense, mixed };

template <typename Scalar>
Scalar coefficient(Profile profile, int dim, int last, int field, int mode, int lane) {
    if (profile == Profile::mixed) {
        profile = Profile(lane % int(Profile::mixed));
    }
    bool const energy = field == dim;
    bool const beam = profile == Profile::beam || profile == Profile::tangent;
    if (mode == 0) {
        if (!energy && (profile == Profile::smooth || profile == Profile::dense)) {
            return Scalar(field % 2 ? -0.125 : 0.25);
        }
        return Scalar(energy || (beam && field == 0));
    }
    switch (profile) {
    case Profile::beam: return mode == 1 && (energy || field == 0) ? Scalar(0.25) : 0;
    case Profile::tangent: return mode == 1 && field == dim - 1 ? Scalar(0.25) : 0;
    case Profile::vacuum: return mode == 1 && energy ? -1 : 0;
    case Profile::margin:
    case Profile::nearBeam: {
        Scalar const margin = std::sqrt(std::numeric_limits<Scalar>::epsilon());
        return mode == 1 && field == 0 ?
            1 - (profile == Profile::margin ? margin : margin / 2) : 0;
    }
    case Profile::joint: return mode == 1 ? (energy ? Scalar(0.25) : Scalar(0.8125)) : 0;
    case Profile::highest: return mode == last && field == 0 ? Scalar(0.75) : 0;
    default:
        return Scalar(std::sin((field + 1) * (mode + 3) * (lane + 1))) *
            (profile == Profile::smooth ? Scalar(0x1p-16) : Scalar(1.25));
    }
}

template <typename T>
void checkResult(DgM1Limit<T> const &actual, DgM1Limit<T> const &expected, Profile profile,
    int order) {
    SCOPED_TRACE(testing::Message() << "profile " << int(profile) << ", scalar bytes "
                                   << sizeof(typename ElementType<T>::type) << ", SIMD "
                                   << stdx::is_simd_v<T>);
    EXPECT_EQ(actual.interior, expected.interior);
    EXPECT_TRUE(stdx::all_of(actual.theta == expected.theta));
    if (order == 1 || profile == Profile::smooth || profile == Profile::margin) {
        EXPECT_TRUE(actual.interior);
        EXPECT_TRUE(stdx::all_of(actual.theta == T(1)));
    } else if (profile == Profile::beam || profile == Profile::nearBeam) {
        EXPECT_FALSE(actual.interior);
        EXPECT_TRUE(stdx::all_of(actual.theta == T(1)));
    } else if (profile == Profile::tangent) {
        EXPECT_TRUE(stdx::all_of(actual.theta == T(0)));
    } else if (profile == Profile::vacuum || profile == Profile::joint ||
        (profile == Profile::highest && order > 2)) {
        EXPECT_TRUE(stdx::all_of(actual.theta > T(0) && actual.theta < T(1)));
    }
}

template <typename T, typename Shape>
void checkMinimumTheta() {
    using Scalar = typename ElementType<T>::type;
    constexpr int dim = Shape::kDim;
    constexpr int order = Shape::kOrder;
    constexpr Degree degree = Shape::kDegree;
    constexpr int count = kModeSize<dim, order, degree>;
    std::array<std::array<T, count>, dim + 1> modes;
    auto const read = [&](int field, int mode) { return modes[field][mode]; };
    for (auto profile : {Profile::smooth, Profile::vacuum, Profile::beam, Profile::tangent,
             Profile::margin, Profile::nearBeam, Profile::joint, Profile::highest, Profile::dense,
             Profile::mixed}) {
        for (int f = 0; f <= dim; ++f) {
            for (int m = 0; m < count; ++m) {
                auto const value = [&](int lane) {
                    // Vary energy to distinguish a relative margin from an absolute one.
                    Scalar const scale = lane % 2 ? Scalar(0x1p16) : Scalar(0x1p-16);
                    return scale * coefficient<Scalar>(profile, dim, count - 1, f, m, lane);
                };
                if constexpr (stdx::is_simd_v<T>) {
                    modes[f][m] = T(value);
                } else {
                    modes[f][m] = value(0);
                }
            }
        }
        auto const expected = dgM1Reference<T, dim, order, degree>(read);
        auto const actual = dgM1MinimumTheta<T, dim, order, degree>(read);
        checkResult(actual, expected, profile, order);
    }
}

template <typename Config>
class DgM1 : public testing::Test {};

TYPED_TEST_SUITE(DgM1, Shapes, ShapeName);

TYPED_TEST(DgM1, MinimumThetaMatchesFullBernsteinNet) {
    checkMinimumTheta<float, TypeParam>();
    checkMinimumTheta<double, TypeParam>();
    checkMinimumTheta<stdx::native_simd<float>, TypeParam>();
    checkMinimumTheta<stdx::native_simd<double>, TypeParam>();
}

}    // namespace
