#include <array>
#include <cfenv>
#include <cmath>
#include <cstddef>
#include <limits>
#include <numbers>
#include <stdexcept>
#include <utility>
#include <valarray>

#include <gtest/gtest.h>

#include "amr_hydro.hpp"
#include "cosmology.hpp"

namespace {

using cosmology::Clock;
using cosmology::ScaleFactor;
using Gas = amr::Hydro3D::State;

TEST(Friedmann, StepFrequencyRejectsInvalidScaleBeforeDivision) {
    ScaleFactor const model;
    std::feclearexcept(FE_ALL_EXCEPT);
    EXPECT_THROW(model.stepFrequency(0.), std::domain_error);
    EXPECT_THROW(model.stepFrequency(-1.), std::domain_error);
    EXPECT_EQ(std::fetestexcept(FE_INVALID | FE_DIVBYZERO), 0);
}

TEST(Friedmann, StepValidatesBothClocksBeforeLimiting) {
    ScaleFactor const model{.rate = 1.};
    auto const start = model.at(0.);
    constexpr double inf = std::numeric_limits<double>::infinity();
    for (double invalid : {-1., -inf, std::numeric_limits<double>::quiet_NaN()}) {
        EXPECT_THROW(model.step(start, invalid, .1), std::invalid_argument);
        EXPECT_THROW(model.step(start, 1., invalid), std::invalid_argument);
    }
    EXPECT_THROW(model.step(start, inf, .1), std::invalid_argument);
    EXPECT_EQ(model.step(start, 1., inf).physical, model.maxStepFraction);
    EXPECT_EQ(model.step(start, 0., inf).physical, 0.);
    EXPECT_EQ(model.advance(start, -.25).end.a, .75);
    ScaleFactor const invalid{.hubbleConstant = -1.};
    EXPECT_THROW(invalid.stepFrequency(1.), std::invalid_argument);
}

TEST(Friedmann, CurvatureClockRetainsItsSignedRateAcrossConversions) {
    for (bool const contracting : {false, true}) {
        ScaleFactor const model{0x1p-64, 0., 0x1p-1020, 0., 0., 1., 0., contracting};
        auto const start = model.at(0.);
        double const rate = contracting ? -model.hubbleConstant : model.hubbleConstant;
        EXPECT_EQ(start.adot, rate);
        auto const end = model.advance(start, 0.).end;
        EXPECT_EQ(end.a, start.a);
        EXPECT_EQ(end.adot, rate);
    }
}

TEST(Friedmann, CurvatureOnlyClocksAgreeWithLinearExpansionAcrossUnitScales) {
    for (bool const contracting : {false, true}) {
        for (auto const& [a, h0] : {std::pair{0x1p-32, 0x1p-1022},
                 std::pair{0x1p-32, 0x1p1000}, std::pair{0x1p-600, 1.}, std::pair{0x1p600, 1.}}) {
            ScaleFactor const model{a, 0., h0, 0., 0., 1., 0., contracting};
            double const rate = contracting ? -h0 : h0;
            ScaleFactor const linear{.initial = a, .rate = rate};
            auto const start = model.at(0.);
            EXPECT_EQ(start.adot, rate);
            EXPECT_EQ(model.stepFrequency(a), linear.stepFrequency(a));
            auto const reference = linear.advance(start, h0 < 1 ? 0x1p958 : (a / 16) / h0);
            for (auto const clock : {Clock::physical, Clock::conformal, Clock::supercomoving}) {
                double const dt = clock == Clock::physical ? reference.physical :
                    clock == Clock::conformal ? reference.conformal : reference.supercomoving;
                auto const expected = linear.advance(start, dt, clock);
                auto const result = model.advance(start, dt, clock);
                EXPECT_DOUBLE_EQ(result.end.a, expected.end.a);
                EXPECT_DOUBLE_EQ(result.end.adot, rate);
                EXPECT_DOUBLE_EQ(result.physical, expected.physical);
                EXPECT_DOUBLE_EQ(result.conformal, expected.conformal);
                EXPECT_DOUBLE_EQ(result.supercomoving, expected.supercomoving);
            }
            EXPECT_THROW(model.advance({a, 0.}, 0.), std::domain_error);
        }
    }
}

TEST(Friedmann, RadiationAccelerationRetainsFiniteProducts) {
    // Pure radiation has acceleration -H0^2 / a^3.
    ScaleFactor const small{0x1p-200, 0., 0x1p-600, 1., 0., 0., 0.};
    EXPECT_EQ(small.acceleration(small.initial), -0x1p-600);
    ScaleFactor const large{0x1p200, 0., 0x1p600, 1., 0., 0., 0.};
    EXPECT_EQ(large.acceleration(large.initial), -0x1p600);
}

TEST(Friedmann, LargeExpansionFrequencyStillAllowsAPhysicalStep) {
    ScaleFactor const model{.initial = 0x1p-256, .rate = 0x1p768};
    auto const step = model.step(model.at(0.), 1., std::numeric_limits<double>::infinity());
    EXPECT_EQ(step.physical, std::ldexp(model.maxStepFraction, -1024));
    EXPECT_NEAR(step.end.a / model.initial, 1.1, 1.e-14);
}

TEST(Friedmann, LinearDriftHorizonRejectsBeforeDivision) {
    ScaleFactor const scale{.rate = 1};
    auto const start = scale.at(0);
    std::feclearexcept(FE_ALL_EXCEPT);
    EXPECT_THROW(scale.advance(start, 1, Clock::supercomoving), std::domain_error);
    EXPECT_EQ(std::fetestexcept(FE_DIVBYZERO | FE_INVALID), 0);
    EXPECT_DOUBLE_EQ(scale.advance(start, 0.5, Clock::supercomoving).end.a, 2);
}

TEST(Friedmann, LinearClocksRetainRepresentableIntervals) {
    // The exact product of the two binary inputs is 1 - 2^-54.
    ScaleFactor const near{.initial = .75, .rate = 4. / 3};
    auto const step = near.advance(near.at(0), 1., Clock::supercomoving);
    EXPECT_EQ(step.end.a, .75 * 0x1p54);
    EXPECT_EQ(step.physical, .5625 * 0x1p54);
    EXPECT_THROW(near.advance(near.at(0), std::nextafter(1., 2.), Clock::supercomoving),
        std::domain_error);
}

TEST(Friedmann, LinearClocksAvoidIntermediateRangeLoss) {
    for (int exponent : {-600, 600}) {
        ScaleFactor const fixed{.initial = std::ldexp(1., exponent)};
        auto const step = fixed.advance(fixed.at(0), std::ldexp(1., -exponent), Clock::supercomoving);
        EXPECT_EQ(step.physical, fixed.initial);
        EXPECT_EQ(step.conformal, 1.);
    }
    ScaleFactor const slow{.rate = 0x1p-600};
    auto const step = slow.advance(slow.at(0), 0x1p-600, Clock::conformal);
    EXPECT_EQ(step.physical, 0x1p-600);
    EXPECT_EQ(step.supercomoving, 0x1p-600);
}

TEST(Friedmann, LinearClockConversionsAndFixedDefault) {
    ScaleFactor scale;
    EXPECT_FALSE(scale.enabled());
    auto const fixed = scale.advance(scale.at(0), 0.125);
    EXPECT_EQ(fixed.end.a, 1);
    EXPECT_EQ(fixed.end.adot, 0);
    EXPECT_EQ(fixed.physical, fixed.supercomoving);
    EXPECT_EQ(fixed.physical, fixed.conformal);
    ScaleFactor const shrinking{.rate = -1};
    auto const tiny = shrinking.advance(shrinking.at(0), 40, Clock::conformal);
    EXPECT_DOUBLE_EQ(tiny.end.a, std::exp(-40.));
    EXPECT_DOUBLE_EQ(tiny.conformal, 40.);
    EXPECT_NEAR(
        shrinking.advance(shrinking.at(0), tiny.supercomoving, Clock::supercomoving).conformal, 40.,
        1e-13);
    for (double rate : {0., 0.25, -0.25}) {
        scale = {.initial = 0.75, .rate = rate};
        auto const start = scale.at(0);
        auto const step = scale.advance(start, 0.5);
        EXPECT_EQ(step.end.a, 0.75 + rate * 0.5);
        EXPECT_EQ(step.end.adot, rate);
        EXPECT_DOUBLE_EQ(step.supercomoving, 0.5 / (start.a * step.end.a));
        EXPECT_DOUBLE_EQ(scale.advance(start, step.conformal, Clock::conformal).physical, 0.5);
        EXPECT_DOUBLE_EQ(
            scale.advance(start, step.supercomoving, Clock::supercomoving).physical, 0.5);
    }
}

TEST(Friedmann, PureComponentsAndSignedTimeIntervals) {
    // H0=1 and a(0)=1. At physical t, compare a, conformal and supercomoving time.
    double constexpr t = 0.375;
    auto const verify = [&](ScaleFactor const& model, double a, double eta, double drift) {
        auto const start = model.at(0);
        for (auto const clock : {Clock::physical, Clock::conformal, Clock::supercomoving}) {
            double const elapsed = clock == Clock::physical ? t :
                clock == Clock::conformal                   ? eta :
                                                              drift;
            auto const result = model.advance(start, elapsed, clock);
            EXPECT_NEAR(result.end.a, a, 2e-12);
            EXPECT_NEAR(result.end.adot, model.state(a).adot, 2e-12);
            EXPECT_NEAR(result.physical, t, 2e-12);
            EXPECT_NEAR(result.conformal, eta, 2e-12);
            EXPECT_NEAR(result.supercomoving, drift, 2e-12);
            auto const back = model.advance(result.end, -elapsed, clock);
            EXPECT_NEAR(back.end.a, 1, 3e-12);
            EXPECT_NEAR(back.physical, -t, 3e-12);
        }
    };
    double const r = std::sqrt(1 + 2 * t);
    verify({1, 0, 1, 1, 0, 0, 0}, r, r - 1, std::log(r));
    double const m = std::cbrt(1 + 1.5 * t);
    verify({1, 0, 1, 0, 1, 0, 0}, m * m, 2 * (m - 1), 2 * (1 - 1 / m));
    verify({1, 0, 1, 0, 0, 1, 0}, 1 + t, std::log1p(t), t / (1 + t));
    verify({1, 0, 1, 0, 0, 0, 1}, std::exp(t), -std::expm1(-t), -std::expm1(-2 * t) / 2);
}

TEST(Friedmann, RadiationAndVacuumClocksRetainFiniteIntervals) {
    auto const verify = [](ScaleFactor const& model, double ratio, double speed, double dt,
                            double eta, double drift) {
        double const a = model.initial;
        auto const start = model.at(0.);
        for (auto const clock : {Clock::physical, Clock::conformal, Clock::supercomoving}) {
            double const elapsed = clock == Clock::physical ? dt :
                clock == Clock::conformal ? eta : drift;
            auto const forward = model.advance(start, elapsed, clock);
            EXPECT_NEAR(forward.end.a / a, ratio, 3e-12);
            EXPECT_NEAR(forward.end.adot / speed, 1., 3e-12);
            EXPECT_NEAR(forward.physical / dt, 1., 3e-12);
            EXPECT_NEAR(forward.conformal / eta, 1., 3e-12);
            EXPECT_NEAR(forward.supercomoving / drift, 1., 3e-12);
            auto const back = model.advance(forward.end, -elapsed, clock);
            EXPECT_NEAR(back.end.a / a, 1., 3e-12);
            EXPECT_NEAR(back.end.adot / start.adot, 1., 3e-12);
            EXPECT_NEAR(back.physical / dt, -1., 3e-12);
            EXPECT_NEAR(back.conformal / eta, -1., 3e-12);
            EXPECT_NEAR(back.supercomoving / drift, -1., 3e-12);
        }
    };

    // Pure radiation with H0 = a(0). Neither a^2 nor its reciprocal needs to fit.
    double const r = std::sqrt(9. / 8);
    for (double const a : {0x1p-540, 0x1p540}) {
        ScaleFactor const model{a, 0., a, 1., 0., 0., 0.};
        EXPECT_EQ(model.state(a).adot, 1.);
        EXPECT_EQ(model.stepFrequency(a), 1. / a);
        verify(model, r, 1. / r, a / 16, r - 1, std::log(r) / a);
    }
    // Pure vacuum doubles in log(2) even when a^4 is outside double range.
    for (double const a : {0x1p-300, 0x1p300}) {
        ScaleFactor const model{a, 0., 1., 0., 0., 0., 1.};
        EXPECT_EQ(model.state(a).adot, a);
        EXPECT_EQ(model.stepFrequency(a), 1.);
        verify(model, 2., 2 * a, std::log(2.), .5 / a, .375 / a / a);
    }
}

TEST(Friedmann, RejectsOutOfRangeDriftAndInconsistentRateWithoutOverflow) {
    ScaleFactor const model{0x1p-540, 0., 1., 0., 0., 0., 1.};
    auto const start = model.at(0.);
    std::feclearexcept(FE_ALL_EXCEPT);
    EXPECT_THROW(model.advance(start, std::log(2.)), std::overflow_error);
    EXPECT_THROW(model.advance({1., 0x1p900}, 0.), std::domain_error);
    EXPECT_EQ(std::fetestexcept(FE_OVERFLOW | FE_DIVBYZERO | FE_INVALID), 0);
}

TEST(Friedmann, MatterLambdaFromHighRedshiftAndMixedDerivatives) {
    ScaleFactor const model{.initial = 1. / 101, .hubbleConstant = 0.8};
    double const ratio = std::sqrt(model.omegaLambda / model.omegaMatter);
    auto const age = [&](double a) {
        return std::asinh(ratio * a * std::sqrt(a)) /
            (1.5 * model.hubbleConstant * std::sqrt(model.omegaLambda));
    };
    auto const today = model.at(age(1) - age(model.initial));
    EXPECT_NEAR(today.a, 1, 3e-12);
    EXPECT_NEAR(today.hubble(), model.hubbleConstant, 3e-12);

    ScaleFactor const mixed{0.5, 0, 2, 0.02, 0.3, -0.04, 0.72};
    auto const state = mixed.at(0);
    double const h = 2 * std::sqrt(16 * 0.02 + 8 * 0.3 - 4 * 0.04 + 0.72);
    EXPECT_DOUBLE_EQ(state.hubble(), h);
    EXPECT_DOUBLE_EQ(state.conformalDerivative(), 0.25 * h);
    EXPECT_DOUBLE_EQ(mixed.acceleration(0.5), 2 * (-16 * 0.02 - 4 * 0.3 + 0.72));
    double const dt = 1.e-6;
    EXPECT_NEAR((mixed.at(dt).adot - mixed.at(-dt).adot) / (2 * dt), mixed.acceleration(0.5), 1e-8);
}

TEST(Friedmann, ClosedMatterUniverseTurnsAroundAndRecollapses) {
    ScaleFactor model{1, 0, 1, 0, 2, -1, 0};
    double const turn = 1 + std::numbers::pi / 2;
    auto const peak = model.at(turn);
    EXPECT_NEAR(peak.a, 2, 4e-12);
    EXPECT_NEAR(peak.adot, 0, 4e-12);
    auto const end = model.advance(peak, turn).end;
    EXPECT_NEAR(end.a, 1, 2e-11);
    EXPECT_NEAR(end.adot, -1, 2e-11);
    model.contracting = true;
    EXPECT_EQ(model.at(0).adot, -1);
    EXPECT_NEAR(model.at(-turn).a, 2, 4e-12);
}

TEST(Friedmann, RejectsUnphysicalInputs) {
    ScaleFactor model;
    model.initial = 0;
    EXPECT_THROW(model.at(0), std::domain_error);
    model = {.rate = -2};
    EXPECT_THROW(model.at(0.5), std::domain_error);
    model = {.rate = 1, .hubbleConstant = 2};
    EXPECT_THROW(model.at(0), std::invalid_argument);
    model = {.hubbleConstant = 1, .omegaMatter = 0.4};
    EXPECT_THROW(model.at(0), std::invalid_argument);
    model = {.hubbleConstant = 1, .omegaRadiation = -0.1, .omegaMatter = 0.4};
    EXPECT_THROW(model.at(0), std::invalid_argument);
    model = {.hubbleConstant = std::numeric_limits<double>::infinity()};
    EXPECT_THROW(model.at(0), std::invalid_argument);
    model = {1, 0, 1, 0, 2, -1, 0};
    EXPECT_THROW(model.state(3), std::domain_error);
    EXPECT_THROW(model.advance({1, 0}, 1), std::domain_error);
}

TEST(AmrScale, FrameCombinesExpansionAndRotationAboutCenter) {
    Options::Grid const grid{.omega = {-1, 2, 1}, .scale = {.initial = 0.5, .rate = 0.25}};
    std::feclearexcept(FE_OVERFLOW);
    AmrFrame const frame(1, grid);
    EXPECT_THROW(AmrFrame::supercomovingFactors(1e100), std::overflow_error);
    EXPECT_THROW(AmrFrame::supercomovingFactors(1e-100), std::overflow_error);
    EXPECT_EQ(std::fetestexcept(FE_OVERFLOW), 0);
    EXPECT_EQ(frame.boxLength(), 0.75);
    AmrFrame::Vector const q{0.75, 0.625, 0.125};
    AmrFrame::Vector const v{0.25, -0.1, 0.5};
    auto const x = frame.toInertialPosition(q);
    auto const mesh = frame.meshVelocity(x);
    auto const dq = frame.toGridVelocity(x, frame.toInertialVelocity(q, v));
    double const dt = 1e-6;
    auto const before = AmrFrame(1 - dt, grid).toInertialPosition(q);
    auto const after = AmrFrame(1 + dt, grid).toInertialPosition(q);
    for (int d = 0; d < 3; ++d) {
        EXPECT_NEAR(frame.toGridPosition(x)[d], q[d], 2e-15);
        EXPECT_NEAR(dq[d], v[d], 2e-15);
        EXPECT_NEAR(mesh[d], (after[d] - before[d]) / (2 * dt), 1e-9);
    }
}

TEST(AmrScale, RotationClockDeterminesAngleAndInstantaneousVelocity) {
    for (auto clock : {RotationClock::physical, RotationClock::supercomoving}) {
        Options::Grid const grid{.omega = {0, 0, 1, clock}, .scale = {.initial = 0.5, .rate = 0.25}};
        AmrFrame const frame(1, grid);
        // With a(t) = 1/2 + t/4 the integrated drift is t / (a(0) a(t)).
        double const angle = clock == RotationClock::physical ? 1 : 1 / (0.5 * 0.75);
        auto const normal = frame.normal(Face<3>(0, 1));
        EXPECT_NEAR(normal[0], std::cos(angle), 1e-15);
        EXPECT_NEAR(normal[1], std::sin(angle), 1e-15);
        AmrFrame::Vector const q{0.75, 0.125, 0.5};
        auto const velocity = frame.meshVelocity(frame.toInertialPosition(q));
        double const dt = 1e-6;
        auto const before = AmrFrame(1 - dt, grid).toInertialPosition(q);
        auto const after = AmrFrame(1 + dt, grid).toInertialPosition(q);
        for (int d = 0; d < 3; ++d) {
            EXPECT_NEAR(velocity[d], (after[d] - before[d]) / (2 * dt), 2e-9);
        }
    }
}

Gas uniform(double rho) {
    Gas gas;
    gas.setDensity(rho);
    gas.setMomentum(0, 0.5 * rho);
    gas.setEnergy(1.5 + 0.125 * rho);
    gas.setTau(Gas::entropyTracer(1.5));
    return gas;
}

TEST(AmrScale, AdiabaticExpansionOfUniformGas) {
    amr::Hydro3D mesh(4, 1, amr::LayoutMode::octree, 2, {}, {.initial = 0.5, .rate = 20});
    mesh.initialize([](auto const&) { return uniform(1.); });
    auto const before = mesh.totals();
    EXPECT_NEAR(before[3], 0.125, 1e-14);
    double t = 0;
    while (t < 0.025) {
        double const dt = mesh.advance(t, 0.025);
        ASSERT_GT(dt, 0);
        t = amr::Hydro3D::Grid::stepEndTime(t, dt, 0.025);
    }
    // a has doubled to unity, where stored and physical fields coincide.
    auto const& fields = mesh.state(0);
    Gas final;
    for (size_t f = 0; f < final.size(); ++f) {
        final[f] = fields[f][0][0];
    }
    EXPECT_NEAR(final.getDensity(), 1. / 8, 1e-13);
    EXPECT_NEAR(final[0] / final.getDensity(), 0.25, 1e-13);
    EXPECT_NEAR(final.getPressure(), 1. / 32, 1e-13);
    EXPECT_NEAR(final.getTau(), uniform(1.).getTau() / 8, 1e-13);
    EXPECT_NEAR(mesh.totals()[3], before[3], 1e-13);
}

template <typename Mesh>
void checkClock(amr::TimeStepping stepping) {
    // A de Sitter background has an exact drift s=(1-exp(-2 H0 t))/(2 H0).
    constexpr double h0 = 2;
    Mesh scaled(4, 1, amr::LayoutMode::patch, 4, {}, {1, 0, h0, 0, 0, 0, 1});
    Mesh fixed(4, 1);
    for (auto* mesh : {&scaled, &fixed}) {
        mesh->reset({{0, {{0, 0, 0}, {2, 4, 4}}}, {1, {{4, 0, 0}, {8, 8, 8}}}});
        mesh->initialize([](auto const& q) { return uniform(q[0] < 0.5 ? 1. : 2.); });
    }
    auto const initial = scaled.totals();
    // One CFL-limited step and a shorter step clipped to the requested physical endpoint.
    double const ds = fixed.advance(0, 1, stepping);
    double const dt = scaled.advance(0, 1, stepping);
    EXPECT_NEAR(dt, -std::log1p(-2 * h0 * ds) / (2 * h0), 1e-14);
    double const end = dt + 0.125 * dt;
    double const remainder = -std::exp(-2 * h0 * dt) * std::expm1(-2 * h0 * (end - dt)) / (2 * h0);
    EXPECT_EQ(scaled.advance(dt, end, stepping), end - dt);
    EXPECT_EQ(fixed.advance(0, remainder, stepping), remainder);
    EXPECT_EQ(scaled.lastFineSteps(), stepping == amr::TimeStepping::subcycle ? 2 : 1);
    for (size_t p = 0; p < fixed.size(); ++p) {
        auto const& fields = fixed.state(p);
        for (size_t f = 0; f < fields.size(); ++f) {
            for (size_t m = 0; m < fields[f].size(); ++m) {
                EXPECT_LT(std::abs(fields[f][m] - scaled.state(p)[f][m]).max(), 2e-12);
            }
        }
    }
    scaled.regrid({{0, amr::Region<3>(4)}});
    auto const final = scaled.totals();
    for (size_t f = 0; f < initial.size(); ++f) {
        EXPECT_NEAR(final[f], initial[f], 2e-12);
    }
}

TEST(AmrScale, PhysicalTimeAndConservativeMixedLevelDrift) {
    for (auto stepping : {amr::TimeStepping::synchronized, amr::TimeStepping::subcycle}) {
        checkClock<amr::Hydro3D>(stepping);
        checkClock<amr::AderHydro3D>(stepping);
    }
}

}    // namespace
