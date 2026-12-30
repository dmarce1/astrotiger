#include <array>
#include <cmath>
#include <limits>
#include <stdexcept>

#include <gtest/gtest.h>

#include "magnetic_pair_production.hpp"

namespace {

using grrad::Vec;
using radiation::MagneticPairOpacity;
using radiation::MagneticPairProduction;

constexpr double critical = MagneticPairOpacity::criticalGauss;
constexpr Vec x{1, 0, 0}, y{0, 1, 0};

TEST(MagneticPairs, KinematicAndAngularLimits) {
    MagneticPairOpacity const field({0, .1 * critical, 0});
    EXPECT_EQ(MagneticPairOpacity(Vec{})(200., x), 0.);
    EXPECT_EQ(field(200., y), 0.);
    MagneticPairOpacity const tilted({.06 * critical, .08 * critical, 0});
    EXPECT_NEAR(tilted(5., y), .6 * field(3., x), 1.e-13 * field(3., x));
    EXPECT_EQ(field(200., {0, -1, 0}), 0.);
    EXPECT_EQ(field(std::nextafter(2., 0.), x), 0.);
    EXPECT_EQ(field(3., {.6, .8, 0}), 0.);
    EXPECT_GT(field(2., x), 0.);
    EXPECT_NEAR(field(5., {.6, .8, 0}), .6 * field(3., x), 1.e-13 * field(3., x));
    // 1 - cos² rounds to zero for this ray.
    EXPECT_NEAR(field(3.e10, {1.e-10, 1., 0}), 1.e-10 * field(3., x), 1.e-23 * field(3., x));
    EXPECT_EQ(MagneticPairOpacity({0, 1., 0})(100., x), 0.);
    EXPECT_THROW(field(1., {0., 0., 0.}), std::invalid_argument);
    EXPECT_THROW(field(21., x), std::domain_error);
    EXPECT_THROW((void)MagneticPairOpacity({0., 0., critical}), std::invalid_argument);
}

TEST(MagneticPairs, ThresholdCorrectedRate) {
    // Timokhin & Harding (2019), Eqs. 2-5. Evaluate the independent
    // factored form with the paper's rounded 4 * prefactor in inverse cm.
    for (double b : {.01, .05, .1, .2}) {
        MagneticPairOpacity const field({0, 0, b * critical});
        for (double ratio : {1., 1.1, 1.5, 3.}) {
            double const chi = ratio * b;
            double const erber = 1.74e8 / 4 * b * std::exp(-4 / (3 * chi));
            double const reference =
                erber * std::exp(-.56 * std::pow(b, 2.6962) / std::pow(chi, 3.7));
            EXPECT_NEAR(field(2 * ratio, x), reference, .002 * reference);
        }
    }
}

// Curved field line in the small-angle, constant-B model of Timokhin &
// Harding (2019), Eqs. 6, 15-18. Integrate only above threshold to avoid
// a moving discontinuity at the first quadrature node.
double depth(double energy, double gauss) {
    constexpr double radius = 1.e7, length = 5.e5;
    constexpr int steps = 512;
    double const start = 2 * radius / energy;
    if (start >= length) {
        return 0;
    }
    double const dx = (length - start) / steps;
    MagneticPairOpacity const field({0., gauss, 0.});
    double tau = 0.;
    for (int i = 0; i < steps; ++i) {
        double const s = (start + (i + .5) * dx) / radius;
        tau += field(energy, {s, std::sqrt(1 - s * s), 0.});
    }
    return dx * tau;
}

TEST(MagneticPairs, PublishedEscapeEnergies) {
    EXPECT_LT(depth(96, 1.e12), 1.);
    EXPECT_GT(depth(144, 1.e12), 1.);
    EXPECT_LT(depth(40, 1.e13), 1.);
    EXPECT_GT(depth(41, 1.e13), 1.);
    double const predicted = 40 * (critical / 1.e12) / 15.7;
    EXPECT_LT(depth(.95 * predicted, 1.e12), 1.);
    EXPECT_GT(depth(1.05 * predicted, 1.e12), 1.);
}

template <int rank>
void checkBeam() {
    using Solver = radiation::MultigroupExchange<rank>;
    using Group = radiation::FrequencyGroup;
    auto const c = getCodeConstants();
    double const rest = radiation::electronMass() * c.c * c.c / c.kB;
    std::array const groups{Group{2 * rest, 0, 1}, Group{4 * rest, 0, 1},
        Group{std::numeric_limits<double>::infinity(), 0, 1}};
    Solver solver(groups, radiation::Redistribution::none, radiation::Compton::full);
    MagneticPairProduction source(solver);
    grrad::Angles const grid(rank, false);
    MagneticPairOpacity const field({0, -.05 * critical, 0});
    Vec const n{.6, .8, 0};
    constexpr double mu = .5, density = 2.;
    double const unit = density * radiation::pairMassUnit(mu, c) * c.c * c.c;
    double const dt = std::log(2.) / (field(5, n) * getUnits().code2cm() * c.c);
    std::array<typename Solver::Moments, 3> u{};
    grid.basis(x, u[0]);    // Sub-threshold at every angle.
    grid.basis(n, u[1]);    // 3 * .6 < 2
    grid.basis(n, u[2]);    // Open tail has representative energy 5.
    auto const initial = u;
    typename Solver::Gas gas{};
    std::array z{.25};
    EXPECT_EQ(source.advance(u, gas, density, mu, z, field, 0), Vec{});
    EXPECT_EQ(source.advance(u, gas, density, mu, z, MagneticPairOpacity(Vec{}), dt), Vec{});
    EXPECT_EQ(u, initial);
    EXPECT_EQ(gas, typename Solver::Gas{});
    EXPECT_EQ(z[0], .25);

    auto const recoil = source.advance(u, gas, density, mu, z, field, dt);
    EXPECT_EQ(u[0], initial[0]);
    EXPECT_EQ(u[1], initial[1]);
    for (std::size_t j = 0; j < u[2].size(); ++j) {
        EXPECT_NEAR(u[2][j], .5 * initial[2][j], 3.e-14);
    }
    EXPECT_NEAR((z[0] - .25) * unit, .5 / 5, 2.e-14);
    EXPECT_NEAR(gas[3], .5, 2.e-14);
    EXPECT_NEAR(gas[1] * c.c, .4, 2.e-14);
    EXPECT_EQ(gas[0], 0.);
    EXPECT_EQ(recoil[1], 0.);
    for (int d = 0; d < 3; ++d) {
        EXPECT_NEAR((gas[d] + recoil[d]) * c.c + u[2][d + 1], initial[2][d + 1], 3.e-14);
    }
    // A failure in the last band must roll back the valid middle band.
    grid.basis(x, u[1]);
    grid.basis(x, u[2]);
    auto const before = u;
    auto const material = gas;
    auto const abundance = z;
    MagneticPairOpacity const strong({0., 0., .45 * critical});
    EXPECT_THROW((void)source.advance(u, gas, density, mu, z, strong, dt), std::domain_error);
    EXPECT_EQ(u, before);
    EXPECT_EQ(gas, material);
    EXPECT_EQ(z, abundance);
}

TEST(MagneticPairs, ObliqueBeamConservesEnergyChargeAndMomentum) {
    checkBeam<1>();
    checkBeam<2>();
    checkBeam<3>();
    checkBeam<4>();
}

struct MagneticCell : testing::Test {
    using Solver = radiation::MultigroupExchange<2>;
    using Group = radiation::FrequencyGroup;
    Constants const c = getCodeConstants();
    double const rest = radiation::electronMass() * c.c * c.c / c.kB;
    std::array<Group, 2> const groups{Group{2 * rest, 0, 1},
        Group{std::numeric_limits<double>::infinity(), 0, 1}};
    Solver solver{groups, radiation::Redistribution::none, radiation::Compton::full};
    MagneticPairProduction<2> source{solver};
    MagneticPairOpacity const field{{0, 0, .05 * critical}};
    double const unit = radiation::pairMassUnit(.5, c) * c.c * c.c;
    double const dt = 1 / (field(3., x) * getUnits().code2cm() * c.c);
    std::array<Solver::Moments, 2> u{};
    std::array<double, 1> z{};
    Solver::Gas gas{};
};

TEST_F(MagneticCell, IsotropicLightBecomesFieldAligned) {
    double const energy = 3 * unit;
    u[1][0] = energy;
    u[1][4] = u[1][7] = energy / 3;
    auto const recoil = source.advance(u, gas, 1., .5, z, field, dt);
    EXPECT_GT(z[0], 0.);
    EXPECT_LT(z[0], 1.);
    EXPECT_NEAR(z[0] * energy, gas[3], 2.e-14 * energy);
    EXPECT_NEAR(u[1][0] + gas[3], energy, 2.e-14 * energy);
    EXPECT_NEAR(u[1][4], u[1][7], 2.e-14 * energy);
    EXPECT_LT(u[1][4], u[1][0] / 3);
    for (int d = 0; d < 3; ++d) {
        EXPECT_NEAR(u[1][1 + d], 0., 2.e-14 * energy);
        EXPECT_NEAR(recoil[d], 0., 2.e-14 * energy / c.c);
        EXPECT_NEAR(gas[d], 0., 2.e-14 * energy / c.c);
    }
}

TEST(MagneticPairs, BroadSpectrumMatchesIndependentOrdinateAttenuation) {
    using Solver = radiation::MultigroupExchange<4>;
    using Group = radiation::FrequencyGroup;
    auto const c = getCodeConstants();
    double const rest = radiation::electronMass() * c.c * c.c / c.kB;
    std::array const groups{Group{2 * rest, 0, 1}, Group{4 * rest, 0, 1},
        Group{std::numeric_limits<double>::infinity(), 0, 1}};
    Solver solver(groups, radiation::Redistribution::none, radiation::Compton::full);
    constexpr int latitudes = 8;
    MagneticPairProduction source(solver, latitudes);
    grrad::Angles const grid(4, false, latitudes);
    MagneticPairOpacity const field({0., .03 * critical, .04 * critical});
    double const path = 1. / field(3., x);
    std::array<Solver::Moments, 3> u{}, expected{};
    for (std::size_t q = 0; q < grid.size(); ++q) {
        auto const n = grid.direction(q);
        Solver::Moments basis;
        grid.basis(n, basis);
        // Positive distribution in the photon entropy closure family.
        double const weight = grid.weight(q) / std::pow(1 - .2 * n[0] + .1 * n[2], 4);
        for (int g : {1, 2}) {
            double const keep = std::exp(-path * field(2 * g + 1, n));
            for (std::size_t j = 0; j < basis.size(); ++j) {
                u[g][j] += weight * basis[j];
                expected[g][j] += weight * keep * basis[j];
            }
        }
    }
    auto const initial = u;
    Solver::Gas gas{};
    std::array z{0.};
    auto const recoil = source.advance(u, gas, 1., .5, z, field, path / (getUnits().code2cm() * c.c));
    double count = 0;
    for (int g : {1, 2}) {
        for (std::size_t j = 0; j < u[g].size(); ++j) {
            EXPECT_NEAR(u[g][j], expected[g][j], 1.e-11);
        }
        count += (initial[g][0] - expected[g][0]) / (2 * g + 1);
    }
    EXPECT_NEAR(z[0] * radiation::pairMassUnit(.5, c) * c.c * c.c, count, 1.e-11);
    EXPECT_NEAR(.6 * recoil[1] + .8 * recoil[2], 0., 1.e-13 / c.c);
    EXPECT_NEAR(.8 * gas[1] - .6 * gas[2], 0., 1.e-13 / c.c);
}

TEST_F(MagneticCell, ThinAndThickAbsorption) {
    u[1][0] = u[1][1] = u[1][4] = 3 * unit;
    auto const recoil = source.advance(u, gas, 1., .5, z, field, 1.e-18 * dt);
    EXPECT_NEAR(z[0], 1.e-18, 1.e-30);
    EXPECT_NEAR(recoil[0] * c.c, gas[3], 1.e-30 * unit);
    (void)source.advance(u, gas, 1., .5, z, field, 50 * dt);
    EXPECT_NEAR(u[1][0] / (3 * unit), std::exp(-50.), 1.e-32);
    EXPECT_NEAR(z[0], 1., 2.e-14);
    EXPECT_NEAR(gas[3], 3 * unit, 2.e-14 * unit);
}

TEST_F(MagneticCell, ConvertedPairsFeedTheExistingAnnihilationChannel) {
    double const theta = .5;
    double const temperature = theta * rest;
    double const radiation = c.aR * std::pow(temperature, 4);
    double const density = .025 * radiation / unit;
    gas[3] = 2 * density * unit * theta / (4. / 3 - 1);
    u[1][0] = u[1][1] = u[1][4] = .003 * radiation;
    auto const recoil = source.advance(u, gas, density, .5, z, field, 1000 * dt);
    EXPECT_EQ(u[1], Solver::Moments{});
    EXPECT_NEAR(z[0], .04, 1.e-14);
    EXPECT_NEAR(recoil[0] * c.c, .003 * radiation, 1.e-15 * radiation);
    solver.stageRate(u, gas, density, .5, 4. / 3, 0., 1., false, z);
    EXPECT_LT(z[0], 0.);
    EXPECT_GT(u[0][0] + u[1][0], 0.);
}

TEST_F(MagneticCell, RejectInvalidInputs) {
    Solver kinetic(groups, radiation::Redistribution::none, radiation::Compton::full,
        radiation::PairModel{{1., 2.}});
    EXPECT_THROW((void)MagneticPairProduction<2>(kinetic), std::invalid_argument);
    EXPECT_THROW((void)source.advance(u, gas, 1., .5, {}, field, dt), std::invalid_argument);
    EXPECT_THROW((void)source.advance(u, gas, 1., .5, z, field, -dt), std::invalid_argument);
    EXPECT_THROW((void)source.advance(u, gas, 0., .5, z, field, dt), std::invalid_argument);
}

}    // namespace
