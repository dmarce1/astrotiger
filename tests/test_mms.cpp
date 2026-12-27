#include <algorithm>
#include <array>
#include <cfenv>
#include <cmath>
#include <cstddef>
#include <experimental/simd>
#include <limits>
#include <numbers>
#include <stdexcept>
#include <valarray>

#include <gtest/gtest.h>

#include "euler_state.hpp"
#include "mms_norms.hpp"
#include "mms_problem.hpp"
#include "mms_study.hpp"
#include "options.hpp"
#include "radiation_state.hpp"

namespace {

using Point = std::array<double, 4>;    // t, x, y, z
constexpr double kStep = 1e-5;

mms::Sample sampleAt(mms::Profile const& profile, Point point, int const d, double const shift) {
    point[d] += shift;
    return profile({point[1], point[2], point[3]}, point[0]);
}

TEST(Mms, MeasurementRetainsFiniteNormsAndRejectsNonfiniteSamples) {
    mms::Profile const profile;
    using Field = std::array<std::valarray<double>, 1>;
    Field constant{std::valarray<double>(1.e200, 1)};
    std::array<Field const*, 9> state{};
    state[0] = &constant;
    std::feclearexcept(FE_OVERFLOW | FE_INVALID);
    auto const norms = mms::measure<1>(profile, 0., 1, state);
    EXPECT_EQ(std::fetestexcept(FE_OVERFLOW | FE_INVALID), 0);
    EXPECT_NEAR(norms.l1[0] / 1.e200, 1., 1.e-14);
    EXPECT_NEAR(norms.l2[0] / 1.e200, 1., 1.e-14);
    EXPECT_EQ(norms.linf[0], 1.e200);
    constant[0][0] = std::numeric_limits<double>::quiet_NaN();
    EXPECT_THROW(mms::measure<1>(profile, 0., 1, state), std::domain_error);
}

TEST(Mms, RejectsInvalidEndTimesBeforeMeasuringUnboundFields) {
    mms::Profile const profile;
    for (double time : {0., -1., std::numeric_limits<double>::quiet_NaN(),
             std::numeric_limits<double>::infinity()}) {
        EXPECT_THROW(mms::run<1>(profile, mms::Mode::radiation, 8, time), std::invalid_argument);
    }
}

TEST(Mms, RejectsInvalidCflAndUnsupportedAderModes) {
    mms::Profile const profile;
    for (double const cfl : {0., -1., 1.1, std::numeric_limits<double>::quiet_NaN()}) {
        EXPECT_THROW(mms::run<1>(profile, mms::Mode::hydro, 8, 0.05, mms::Integrator::rk, cfl),
            std::invalid_argument);
    }
    for (auto const mode : {mms::Mode::radiation, mms::Mode::coupled}) {
        EXPECT_THROW(mms::run<1>(profile, mode, 8, 0.05, mms::Integrator::ader),
            std::invalid_argument);
    }
}

void checkDerivatives(mms::Profile const& profile) {
    Point const point{0.13, 0.27, 0.45, 0.93};
    auto const center = sampleAt(profile, point, 0, 0);
    for (int d = 0; d < 4; ++d) {
        SCOPED_TRACE(d);
        auto const periodic = sampleAt(profile, point, d, 1);
        auto const plus = sampleAt(profile, point, d, kStep);
        auto const minus = sampleAt(profile, point, d, -kStep);
        double variation = 0;
        for (size_t f = 0; f < center.value.size(); ++f) {
            SCOPED_TRACE(f);
            EXPECT_NEAR(periodic.value[f], center.value[f], 1e-14);
            double const slope = (plus.value[f] - minus.value[f]) / (2 * kStep);
            EXPECT_NEAR(center.derivative[d][f], slope, 1e-9);
            variation += std::abs(slope);
        }
        EXPECT_GT(variation, 1e-4);
    }
}

TEST(Mms, ValuesOnlyPreservesTheFullProfile) {
    for (auto filter : {mms::Filter::original, mms::Filter::wide}) {
        mms::Profile const profile(filter);
        for (double t : {0., 0.17, 0.83}) {
            std::array const x{t, 0.31, 0.69};
            auto const sample = profile(x, t);
            auto const values = profile.valuesAt(x, t);
            EXPECT_EQ(values, sample.value);
            EXPECT_EQ(mms::conservedValues(values), mms::conserved(sample));
        }
    }
}

TEST(Mms, PeriodicProfileHasAnalyticSpaceTimeDerivatives) {
    checkDerivatives(mms::Profile{});
    checkDerivatives(mms::Profile{mms::Filter::wide});
}

TEST(Mms, WiderFilterAddsShortWavesAtFixedSpaceTimeVariance) {
    struct Statistics {
        mms::Fields mean{}, power{}, cosine{}, sine{};
    };
    auto const measure = [](mms::Profile const& profile) {
        Statistics stats;
        // This grid integrates products of any two retained harmonics exactly.
        constexpr int count = 3 * 5 * 5 * 5;
        for (int i = 0; i < count; ++i) {
            double const x = (i % 5) / 5.;
            double const y = (i / 5 % 5) / 5.;
            double const z = (i / 25 % 5) / 5.;
            double const t = (i / 125) / 3.;
            auto const u = profile({x, y, z}, t).value;
            for (size_t f = 0; f < u.size(); ++f) {
                stats.mean[f] += u[f] / count;
                stats.power[f] += u[f] * u[f] / count;
                stats.cosine[f] += u[f] * std::cos(4 * std::numbers::pi * x) / count;
                stats.sine[f] += u[f] * std::sin(4 * std::numbers::pi * x) / count;
            }
        }
        return stats;
    };
    auto const original = measure(mms::Profile{});
    auto const wide = measure(mms::Profile{mms::Filter::wide});
    for (size_t f = 0; f < wide.mean.size(); ++f) {
        SCOPED_TRACE(f);
        EXPECT_NEAR(wide.mean[f], original.mean[f], 5e-15);
        EXPECT_NEAR(wide.power[f], original.power[f], 5e-15);
        EXPECT_LT(std::hypot(original.cosine[f], original.sine[f]), 1e-15);
        EXPECT_GT(std::hypot(wide.cosine[f], wide.sine[f]), 1e-6);
    }
}

// In the time direction the conserved state itself is the flux.
mms::Fields spaceTimeFlux(mms::Sample const& sample, int const d, double& tauFlux) {
    auto const u = mms::conserved(sample);
    tauFlux = std::pow(sample.value[4], 1 / mms::kGamma);
    if (d == 0) {
        return u;
    }
    EulerState<double, 3> const gas({u[0], u[1], u[2], u[3], u[4], tauFlux});
    RadiationState<double, 3> const radiation({u[5], u[6], u[7], u[8]});
    auto const g = gas.flux(d - 1);
    auto const r = radiation.flux(d - 1);
    tauFlux = g.getTau();
    return {g[0], g[1], g[2], g[3], g[4], r[0], r[1], r[2], r[3]};
}

void checkForcing(mms::Profile const& profile) {
    for (Point const point : {Point{0, 0, 0, 0}, Point{0.13, 0.27, 0.45, 0.93},
             Point{0.64, 0.75, 0.51, 0.09}}) {
        SCOPED_TRACE(point[0]);
        mms::Fields residual{};
        double tauResidual = 0;
        for (int d = 0; d < 4; ++d) {
            double tauPlus, tauMinus;
            auto const plus = spaceTimeFlux(sampleAt(profile, point, d, kStep), d, tauPlus);
            auto const minus = spaceTimeFlux(sampleAt(profile, point, d, -kStep), d, tauMinus);
            tauResidual += (tauPlus - tauMinus) / (2 * kStep);
            for (size_t f = 0; f < residual.size(); ++f) {
                residual[f] += (plus[f] - minus[f]) / (2 * kStep);
            }
        }
        auto const sample = sampleAt(profile, point, 0, 0);
        double tauForcing, tauCoupled, tauRate;
        double const tau = std::pow(sample.value[4], 1 / mms::kGamma);
        auto const forcing = mms::forcing(sample, false, &tauForcing);
        auto const coupled = mms::forcing(sample, true, &tauCoupled);
        auto const source = mms::exchange(mms::conserved(sample), &tau, &tauRate);
        auto const gas = mms::hydroForcing(sample);
        for (int f = 0; f < 5; ++f) {
            EXPECT_DOUBLE_EQ(gas[f], forcing[f]);
        }
        EXPECT_DOUBLE_EQ(gas[5], tauForcing);
        EXPECT_NEAR(tauForcing, tauResidual, 2e-9);
        EXPECT_NEAR(tauCoupled + tauRate, tauForcing, 1e-14);
        for (size_t f = 0; f < residual.size(); ++f) {
            SCOPED_TRACE(f);
            EXPECT_NEAR(forcing[f], residual[f], 2e-9);
            EXPECT_NEAR(coupled[f] + source[f], forcing[f], 1e-14);
        }
    }
}

TEST(Mms, ForcingMatchesEulerAndM1FluxDifferencesWithAndWithoutExchange) {
    checkForcing(mms::Profile{});
    checkForcing(mms::Profile{mms::Filter::wide});
}

TEST(Mms, ImplicitStageSolvesTheManufacturedExchangeEquations) {
    mms::Profile const profile;
    mms::ImplicitExchange const solve;
    auto const initial = mms::conserved(profile({0.27, 0.45, 0.93}, 0.13));
    for (double const dt : {0.002, 0.25, 2.0}) {
        auto stage = initial;
        solve(stage, dt);
        auto const rate = mms::exchange(stage);
        EXPECT_EQ(stage[3], initial[3]);
        EXPECT_NE(stage[8], initial[8]);
        for (size_t f = 0; f < stage.size(); ++f) {
            EXPECT_NEAR(stage[f] - initial[f], dt * rate[f], 2e-9);
        }
    }
}

TEST(Mms, ReducedSpeedScalesRadiationTransportAndExchangeOnly) {
    mms::Profile const profile;
    auto const sample = profile({0.27, 0.45, 0.93}, 0.13);
    double tauFull;
    auto const full = mms::forcing(sample, true, &tauFull);
    struct RestoreSpeed {
        double const previous = getOptions().radiation.clightRsla;
        ~RestoreSpeed() {
            globalOptions.radiation.clightRsla = previous;
        }
    } const restore;
    constexpr double ratio = 3.5;
    globalOptions.radiation.clightRsla = ratio;
    double tauReduced;
    auto const reduced = mms::forcing(sample, true, &tauReduced);
    EXPECT_EQ(tauReduced, tauFull);
    for (int f = 0; f < 5; ++f) {
        EXPECT_EQ(reduced[f], full[f]);
    }
    for (int f = 5; f < 9; ++f) {
        double const time = sample.derivative[0][f];
        EXPECT_NEAR(ratio * (reduced[f] - time), full[f] - time, 1e-14);
    }

    mms::ImplicitExchange const solve;
    auto const initial = mms::conserved(sample);
    auto stage = initial;
    constexpr double dt = 0.25;
    double const tau = std::pow(sample.value[4], 1 / mms::kGamma);
    double tauRate;
    auto const rate = solve.stageRate(initial, dt, tau, tauRate);
    solve(stage, dt);
    double expectedTauRate;
    auto const expected = mms::exchange(stage, &tau, &expectedTauRate);
    EXPECT_NEAR(tauRate, expectedTauRate, 1e-14);
    for (int f = 0; f < 9; ++f) {
        EXPECT_NEAR(rate[f], expected[f], 1e-14);
        EXPECT_NEAR(stage[f] - initial[f], dt * rate[f], 2e-9);
    }
    for (int f = 0; f < 4; ++f) {
        int const gas = f == 3 ? 4 : f;
        EXPECT_NEAR(rate[gas] + ratio * rate[5 + f], 0, 1e-14);
        EXPECT_NEAR(stage[gas] - initial[gas] + ratio * (stage[5 + f] - initial[5 + f]), 0, 1e-14);
    }
}

TEST(Mms, StationaryGasAbsorbsRadiationAndConservesMomentumAndEnergy) {
    mms::Fields const u{0, 0, 0, 1, 1, 0.25, -0.5, 0.125, 2};
    auto const source = mms::exchange(u);
    EXPECT_EQ(source[3], 0);
    EXPECT_DOUBLE_EQ(source[4], mms::kKappa);
    EXPECT_EQ(source[8], -source[4]);
    for (int d = 0; d < 3; ++d) {
        EXPECT_DOUBLE_EQ(source[d], mms::kChi * u[5 + d]);
        EXPECT_EQ(source[5 + d], -source[d]);
    }
}

template <typename T>
void checkPackedHll() {
    using V = std::experimental::native_simd<T>;
    using State = RadiationState<T, 3>;
    // The first pair consists of opposing beams tangent to the x face.
    std::array<State, 2> const left{State({0, 1, 0, 1}), State({0, 0, 0, 1})};
    std::array<State, 2> const right{State({0, -1, 0, 1}), State({0.25, -0.5, 0.125, 2})};
    T const tolerance = 64 * std::numeric_limits<T>::epsilon();
    for (size_t first = 0; first < left.size(); first += V::size()) {
        RadiationState<V, 3> l, r;
        for (int f = 0; f < State::fieldCount(); ++f) {
            l[f] = V([&](auto lane) { return left[(first + lane) % left.size()][f]; });
            r[f] = V([&](auto lane) { return right[(first + lane) % right.size()][f]; });
        }
        for (int d = 0; d < 3; ++d) {
            SCOPED_TRACE(d);
            std::feclearexcept(FE_DIVBYZERO | FE_INVALID | FE_OVERFLOW);
            auto const packed = solveRiemannProblem(l, r, d);
            EXPECT_EQ(std::fetestexcept(FE_DIVBYZERO | FE_INVALID | FE_OVERFLOW), 0);
            for (size_t lane = 0; lane < V::size(); ++lane) {
                SCOPED_TRACE(lane);
                size_t const i = (first + lane) % left.size();
                auto const scalar = solveRiemannProblem(left[i], right[i], d);
                for (int f = 0; f < State::fieldCount(); ++f) {
                    EXPECT_NEAR(packed[f][lane], scalar[f], tolerance);
                    if (i == 0 && d == 0) {
                        EXPECT_EQ(packed[f][lane], T(0));
                    }
                }
            }
        }
    }
}

TEST(Radiation, NativeHllMatchesScalarIncludingZeroWidthLanes) {
    checkPackedHll<float>();
    checkPackedHll<double>();
}

template <typename T>
void checkHllDepth(T const& tau) {
    using Scalar = typename ElementType<T>::type;
    using std::abs;
    using std::max;
    using std::experimental::all_of;
    // Equal normal fluxes isolate the dissipative energy jump in the control.
    RadiationState<T, 3> const l({T(0.125f), T(0.25f), T(-0.5f), T(1)});
    RadiationState<T, 3> const r({T(-0.5f), T(0.25f), T(0.125f), T(2)});
    auto const control = solveRiemannProblem(l, r, 1);
    auto const limited = solveRiemannProblem(l, r, 1, tau);
    for (int d = 0; d < 3; ++d) {
        EXPECT_TRUE(all_of(limited[d] == control[d]));
    }
    EXPECT_TRUE(all_of((tau > T(1)) || (limited.getEnergy() == control.getEnergy())));
    T const flux = l.getFlux(1);
    T const expected = flux + (control.getEnergy() - flux) / max(T(1), tau * tau);
    T const tolerance(8 * std::numeric_limits<Scalar>::epsilon());
    EXPECT_TRUE(all_of(abs(limited.getEnergy() - expected) <= tolerance));
}

template <typename T>
void checkHllDepths() {
    using V = std::experimental::native_simd<T>;
    std::array<T, 6> const depths{0, 2, 1, 5, 0.5, 3};
    for (T const tau : depths) {
        checkHllDepth(tau);
    }
    for (size_t i = 0; i < depths.size(); i += V::size()) {
        checkHllDepth(V([&](auto lane) { return depths[(i + lane) % depths.size()]; }));
    }
}

TEST(Radiation, OpticalDepthOnlyScalesTheHllEnergyJumpAboveUnity) {
    checkHllDepths<float>();
    checkHllDepths<double>();
}

}    // namespace
