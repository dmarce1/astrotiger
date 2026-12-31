#include <cmath>
#include <numbers>

#include <gtest/gtest.h>

#include "physical_constants.hpp"
#include "constants.hpp"
#include "ensman.hpp"

namespace {

using problems::ensman::Case;
using problems::ensman::initial;
using problems::ensman::length;
using std::numbers::pi;

double shellVolume(int i, double dr) {
    return 4 * pi * dr * dr * dr * (i * (i + 1.0) + 1.0 / 3);
}

TEST(Ensman, ShockRampAndReservoir) {
    auto const cgs = getCgsConstants();
    double const cv = 3 * cgs.kB / PhysicalConstants::hydrogenMass<double>();
    constexpr int n = 32;
    for (auto problem : {Case::subcritical, Case::supercritical}) {
        EXPECT_EQ(length(problem), 7e10);
        double meanEnergy = 0;
        for (int i = 0; i <= n; ++i) {
            auto const u = initial(problem, i, n);
            EXPECT_EQ(u.rho, 7.78e-10);
            EXPECT_EQ(u.velocity, problem == Case::subcritical ? -6e5 : -2e6);
            EXPECT_NEAR(u.heat / (cv * u.rho), i == n ? 10 : 85 - 75 * (i + 0.5) / n, 1e-13);
            EXPECT_NEAR(u.flux / (u.energy * u.velocity), 4.0 / 3, 1e-15);
            EXPECT_EQ(u.source, 0);
            if (i == n) {
                EXPECT_DOUBLE_EQ(u.energy, cgs.aR * 1e4);
            } else {
                meanEnergy += u.energy / n;
            }
        }
        double const reference = cgs.aR * (std::pow(85., 5) - 1e5) / (5 * 75);
        EXPECT_NEAR(meanEnergy / reference, 1, 2e-15);
    }
}

TEST(Ensman, ThermalSpheresPreserveMassAndLuminosityAcrossTheSurface) {
    auto const cgs = getCgsConstants();
    double const cv = 3 * cgs.kB / PhysicalConstants::hydrogenMass<double>();
    for (auto problem : {Case::heating, Case::cooling}) {
        EXPECT_EQ(length(problem), 2.5e14);
        bool const heating = problem == Case::heating;
        double const luminosity = heating ? 3.16e36 : 1e38;
        // Include a surface cutting through a cell and one exactly on a face.
        for (int n : {32, 40}) {
            double const dx = length(problem) / n;
            double mass = 0, injected = 0;
            for (int i = 0; i < n; ++i) {
                auto const u = initial(problem, i, n);
                double const volume = shellVolume(i, dx);
                double const temperature = u.heat / (cv * u.rho);
                EXPECT_NEAR(u.energy / (cgs.aR * std::pow(temperature, 4)), 1, 4e-15);
                EXPECT_LT(u.flux, cgs.c * u.energy);
                EXPECT_NEAR(u.flux * volume / (luminosity * dx), i == 0 ? 0.25 : 1, 5e-15);
                if (i != 0 || !heating) {
                    EXPECT_EQ(u.source, 0);
                }
                mass += volume * u.rho;
                injected += volume * u.source;
            }
            double const interior = std::pow(2e14, 3);
            double const exterior = std::pow(2.5e14, 3) - interior;
            double const expected = (4 * pi / 3) * 3e-11 * (interior + 1e-10 * exterior);
            EXPECT_NEAR(mass / expected, 1, 4e-15);
            EXPECT_NEAR(injected / 1e38, heating ? 1 : 0, 1e-15);
        }
    }
}

TEST(Ensman, BlastDepositsGasEnergyOnceAndPreservesTheOutwardFlux) {
    auto const cgs = getCgsConstants();
    double const cv = 3 * cgs.kB / PhysicalConstants::hydrogenMass<double>();
    EXPECT_EQ(length(Case::blast), 1e13);
    for (int n : {7, 64}) {
        double const dx = 1e13 / n;
        double deposit = 0;
        for (int i = 0; i < n; ++i) {
            auto const u = initial(Case::blast, i, n);
            auto const background = problems::ensman::detail::average(i * dx, (i + 1) * dx, 1e12,
                [&](double r) { return problems::ensman::detail::blast(r, cgs, cv); });
            double const volume = shellVolume(i, dx);
            deposit += (u.heat - background.heat) * volume;
            EXPECT_EQ(u.source, 0);
            EXPECT_GT(u.rho, 0);
            EXPECT_GT(u.flux, 0);
            EXPECT_LT(u.flux, cgs.c * u.energy);
            if (i * dx >= 1e12) {
                EXPECT_NEAR(u.flux * volume / (1e34 * dx), 1, 4e-15);
            } else if ((i + 1) * dx <= 1e12) {
                EXPECT_NEAR(u.rho / 1e-6, 1, 2e-15);
            }
        }
        EXPECT_NEAR(deposit / 1e47, 1, 3e-15);
    }
}

TEST(Ensman, GaussianBulbUsesTheEnclosedLuminosityAndContinuesOutsideTheBox) {
    constexpr int n = 32;
    double const dx = length(Case::equilibrium) / n;
    double power = 0;
    for (int i = 0; i <= n; ++i) {
        auto const u = initial(Case::equilibrium, i, n);
        EXPECT_NEAR(u.rho, 1, 2e-15);
        EXPECT_NEAR(u.heat, 1, 2e-15);
        EXPECT_GT(u.energy, 1);
        EXPECT_GT(u.source, 0);
        EXPECT_GT(u.flux, 0);
        EXPECT_LT(u.flux, u.energy);
        power += u.source * shellVolume(i, dx);
        double const s = (i + 1) * dx / 0.2;
        double const enclosed = std::erf(s) - 2 * s * std::exp(-s * s) / std::sqrt(pi);
        EXPECT_NEAR(power / 0.01, enclosed, 2e-15);
    }
}

}    // namespace
