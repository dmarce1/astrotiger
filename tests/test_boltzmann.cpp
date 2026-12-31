// Transfer and convergence checks adapted from CosmicTiger's tests/boltzmann.cpp.
#include <array>
#include <cmath>
#include <limits>
#include <stdexcept>

#include <gtest/gtest.h>

#include "../src/eb/solve.hpp"
#include "boltzmann.hpp"

namespace cosmology {
namespace {

    TEST(Boltzmann, EliminationRetainsSmallResidual) {
        // (1 - u)(1 + u) rounds to one before a separate subtraction.
        // The exact second solution u^2/(1 + u^2) rounds to u^2.
        constexpr double u = 0x1p-27;
        eb_detail::Matrix<2> a{{{1., 1. + u}, {1. - u, 2.}}};
        std::array<double, 2> rhs{1. + u, 1.};
        ASSERT_TRUE(eb_detail::solvePivoted(a, rhs, 0.));
        EXPECT_EQ(rhs[1], u * u);

        a = {{{1., 3.}, {1., 3.}}};
        EXPECT_FALSE(eb_detail::solvePivoted(a, rhs, 0.));
    }

    TEST(Boltzmann, AdiabaticInitialMode) {
        BoltzmannBackground const bg;
        auto const initial = solveBoltzmannTransfers(bg, 0.1, {bg.minScaleFactor()}).front();
        double const fraction = bg.omegaNeutrino() / (bg.omegaPhoton() + bg.omegaNeutrino());
        EXPECT_NEAR(initial.deltaBaryon / initial.deltaCdm, 1.0, 1.e-13);
        EXPECT_NEAR(initial.deltaNeutrino / initial.deltaCdm, 4.0 / 3.0, 1.e-13);
        // Ma & Bertschinger (96), with F_nu2 = 2 sigma_nu.
        EXPECT_NEAR(initial.neutrinoShear / initial.deltaCdm,
            -8.0 / (3.0 * (15.0 + 4.0 * fraction)), 1.e-13);
        EXPECT_LT(std::abs(initial.constraintResidual), 1.e-14);
        EXPECT_EQ(initial.acceptedSteps, 0u);
    }

    void checkTransfer(double actual, double expected, double tolerance) {
        EXPECT_NEAR(actual, expected, tolerance * std::abs(expected));
    }

    TEST(Boltzmann, SignedTransfers) {
        // Native recombination as in CosmicTiger 62522bf3d, k=0.1 Mpc^-1.
        // OctoII regression values use the current CGS and ASD constants.
        // The independent CAMB references below retain their source values.
        BoltzmannBackground const bg;
        auto const modes = solveBoltzmannTransfers(bg, 0.1, {0.02, 0.02, 1.0});
        ASSERT_EQ(modes.size(), 3u);
        auto const& early = modes.front();
        auto const& today = modes.back();
        EXPECT_EQ(early.scaleFactor, 0.02);
        EXPECT_EQ(early.acceptedSteps, modes[1].acceptedSteps);
        EXPECT_EQ(early.deltaCdm, modes[1].deltaCdm);
        EXPECT_GT(today.acceptedSteps, early.acceptedSteps);
        EXPECT_EQ(today.scaleFactor, 1.0);
        checkTransfer(early.deltaCdm, -428.42546651511503, 1.e-8);
        checkTransfer(early.deltaBaryon, -363.63499097698809, 1.e-8);
        checkTransfer(early.deltaNeutrino, -0.071485389382498113, 1.e-5);
        checkTransfer(early.photonShear, 0.0035168496146775101, 1.e-5);
        checkTransfer(early.neutrinoShear, 0.0032082845466529721, 1.e-5);
        checkTransfer(today.deltaCdm, -16325.972240286674, 1.e-8);
        checkTransfer(today.deltaBaryon, -16251.536277468795, 1.e-8);
        checkTransfer(today.eta, 0.082114197720902088, 1.e-8);
        checkTransfer(today.hPrime, 17180.217642095773, 1.e-8);
        checkTransfer(today.etaPrime, -8.1681957843555302e-6, 1.e-5);
        checkTransfer(today.thetaBaryonOverK, -0.0010262586491475816, 1.e-5);
        checkTransfer(today.conformalTime, 14171.230800579824, 1.e-8);

        // Independent CAMB 1.6.5 reference from the same upstream test.
        // No reionization. Reverse the sign to select initial eta=+1.
        checkTransfer(early.deltaCdm, -428.45904541015625, 0.002);
        checkTransfer(early.deltaBaryon, -363.6638488769531, 0.002);
        checkTransfer(today.deltaCdm, -16327.255859375, 0.002);
        checkTransfer(today.deltaBaryon, -16252.814453125, 0.002);
    }

    TEST(Boltzmann, HierarchyAndTimeConvergence) {
        BoltzmannBackground const bg;
        BoltzmannSolverOptions const fine{.relativeTolerance = 1.e-8, .maxMultipole = 128};
        for (double k : {1.e-6, 1.e-4, 0.01, 0.1, 1.0, 10.0}) {
            SCOPED_TRACE(k);
            auto const modes = solveBoltzmannTransfers(bg, k, {0.02, 1.0});
            auto const refined = solveBoltzmannTransfers(bg, k, {0.02, 1.0}, fine);
            ASSERT_EQ(modes.size(), 2u);
            ASSERT_EQ(refined.size(), 2u);
            for (std::size_t i = 0; i < modes.size(); ++i) {
                SCOPED_TRACE(modes[i].scaleFactor);
                checkTransfer(modes[i].deltaCdm, refined[i].deltaCdm, 5.e-4);
                checkTransfer(modes[i].deltaBaryon, refined[i].deltaBaryon, 5.e-4);
                checkTransfer(modes[i].eta, refined[i].eta, 5.e-4);
                EXPECT_LT(std::abs(modes[i].constraintResidual), 2.e-5);
                EXPECT_GT(refined[i].acceptedSteps, modes[i].acceptedSteps);
            }
        }
    }

    TEST(Boltzmann, NoNeutrinos) {
        BoltzmannBackground const bg({.nEff = 0.0});
        EXPECT_EQ(bg.omegaNeutrino(), 0.0);
        auto const mode = solveBoltzmannTransfers(bg, 0.1, {0.02, 1.0}).back();
        EXPECT_EQ(mode.deltaNeutrino, 0.0);
        EXPECT_EQ(mode.neutrinoShear, 0.0);
        EXPECT_LT(std::abs(mode.constraintResidual), 2.e-5);
        checkTransfer(mode.deltaCdm, -21659.138216114057, 1.e-8);
        checkTransfer(mode.deltaBaryon, -21540.761586737215, 1.e-8);
    }

    TEST(Boltzmann, MinimalHierarchyAndFinalEndpoint) {
        BoltzmannBackground const bg({.heliumMassFraction = 0.0}, 0.02);
        auto const mode =
            solveBoltzmannTransfers(bg, 1.e-4, {bg.maxScaleFactor()}, {.maxMultipole = 3}).front();
        EXPECT_LT(mode.deltaCdm, 0.0);
        EXPECT_GT(mode.conformalTime, 0.0);
        EXPECT_LT(std::abs(mode.constraintResidual), 2.e-5);
    }

    TEST(Boltzmann, InvalidInputsAndStepBudget) {
        double const nan = std::numeric_limits<double>::quiet_NaN();
        EXPECT_THROW(BoltzmannBackground({.omegaB = 0.0}), std::invalid_argument);
        EXPECT_THROW(BoltzmannBackground({.nEff = -1.0}), std::invalid_argument);
        EXPECT_THROW(BoltzmannBackground({.hubble = nan}), std::invalid_argument);
        EXPECT_THROW(BoltzmannBackground({.heliumMassFraction = 1.0}), std::invalid_argument);
        EXPECT_THROW(BoltzmannBackground({}, 0.0), std::invalid_argument);

        BoltzmannBackground const bg;
        for (double k : {0.0, -1.0, 1.e-200, 1.e6, nan, std::numeric_limits<double>::infinity()}) {
            EXPECT_THROW(solveBoltzmannTransfers(bg, k, {1.0}), std::invalid_argument);
        }
        EXPECT_THROW(solveBoltzmannTransfers(bg, 0.1, {1.0, 0.5}), std::invalid_argument);
        EXPECT_THROW(solveBoltzmannTransfers(bg, 0.1, {nan}), std::invalid_argument);
        EXPECT_THROW(solveBoltzmannTransfers(bg, 0.1, {2.0}), std::invalid_argument);
        EXPECT_THROW(
            solveBoltzmannTransfers(bg, 0.1, {0.5 * bg.minScaleFactor()}), std::invalid_argument);
        EXPECT_THROW(
            solveBoltzmannTransfers(bg, 0.1, {1.0}, {.maxMultipole = 2}), std::invalid_argument);
        EXPECT_THROW(solveBoltzmannTransfers(bg, 0.1, {1.0}, {.relativeTolerance = nan}),
            std::invalid_argument);
        EXPECT_THROW(solveBoltzmannTransfers(bg, 0.1, {1.0}, {.maxSteps = 1}), std::runtime_error);
    }

}    // namespace
}    // namespace cosmology
