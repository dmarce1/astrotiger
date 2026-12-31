#include <algorithm>
#include <array>
#include <cmath>
#include <numeric>
#include <stdexcept>

#include <gtest/gtest.h>

#include "physical_constants.hpp"
#include "abel_modern.hpp"

namespace {
using namespace abel;
using modern::D;
using modern::Dp;
using modern::HD;
using Gas = modern::Densities;
constexpr double kB = PhysicalConstants::boltzmann<double>();

std::array<double, 4> budgets(Gas const& n) {
    return {n[H] + n[Hp] + n[Hm] + 2. * (n[H2] + n[H2p]) + n[HD], n[He] + n[Hep] + n[Hepp],
        n[D] + n[Dp] + n[HD], n[Hp] + n[H2p] + n[Hep] + 2. * n[Hepp] + n[Dp] - n[Hm] - n[electron]};
}

TEST(AbelModern, ReactionBalances) {
    Gas n;
    n.fill(1.);
    for (std::size_t i = 0; i < 12; ++i) {
        modern::Rates rates{};
        if (i < 7)
            rates.deuterium[i] = 1.;
        else if (i == 7)
            rates.threeH = 1.;
        else if (i == 8)
            rates.threeH2 = 1.;
        else if (i == 9)
            rates.ionizeH = 1.;
        else if (i == 10)
            rates.ionizeHe = 1.;
        else
            rates.hdDissociation = 1.;
        auto const f = modern::source(n, rates);
        SCOPED_TRACE(i);
        for (double const s : budgets(f))
            EXPECT_EQ(s, 0.);
        constexpr std::array dhd{0, 0, 1, -1, 1, -1, 1, 0, 0, 0, 0, -1};
        constexpr std::array ddp{1, -1, -1, 1, 0, 0, 0, 0, 0, 0, 0, 0};
        EXPECT_EQ(f[HD], dhd[i]);
        EXPECT_EQ(f[Dp], ddp[i]);
        EXPECT_EQ(f[electron], i == 6 || i == 9 || i == 10);
        if (i == 7 || i == 8) {
            EXPECT_EQ(f[H2], 1.);
        }
    }
}

TEST(AbelModern, HydrogenicDeuteriumChannels) {
    Gas n{};
    n[D] = 2.;
    n[Dp] = n[electron] = 1.;
    modern::Rates k{};
    k.base.collision[0] = 2.;
    k.base.collision[1] = 3.;
    k.base.photo[0] = 4.;
    auto const f = modern::source(n, k);
    EXPECT_EQ(f[Dp], 9.);
    EXPECT_EQ(f[D], -9.);
    EXPECT_EQ(f[electron], 9.);
    Environment field{};
    field.heating[0] = 1.e-13;
    EXPECT_DOUBLE_EQ(modern::thermalRates(n, 1.e4, field).base.photoheating, 2.e-13);
}

TEST(AbelModern, StiffFormationAndConservation) {
    Gas n{};
    n[H] = 99.78;
    n[Hp] = n[electron] = 0.02;
    n[H2] = 0.1;
    n[He] = 7.9;
    n[D] = 0.0025;
    auto const initial = budgets(n);
    double u = 1.5 * kB * 200. * std::accumulate(n.begin(), n.end(), 0.);
    double const start = u;
    modern::advanceThermal(n, u, 5. / 3., 1.e11, {}, 1.e-5);
    EXPECT_LT(u, start);
    EXPECT_GT(n[HD], 0.);
    EXPECT_GT(n[Dp], 0.);
    for (double x : n)
        EXPECT_GE(x, 0.);
    auto const final = budgets(n);
    for (std::size_t i = 0; i < final.size(); ++i)
        EXPECT_NEAR(final[i], initial[i], 1.e-12 * std::max(1., initial[i]));
}

TEST(AbelModern, DenseGasFormationAndOpacity) {
    Gas n{};
    n[H] = 4.e12;
    n[H2] = 3.e12;
    double const t = 1000.;
    auto const r = modern::rates(t, n);
    modern::Rates isolated{};
    isolated.threeH = r.threeH;
    isolated.threeH2 = r.threeH2;
    double const flux = n[H] * n[H] * (n[H] * r.threeH + n[H2] * r.threeH2);
    EXPECT_GT(flux, 0.);
    EXPECT_DOUBLE_EQ(modern::source(n, isolated)[H2], flux);
    auto const q = modern::thermalRates(n, t);
    EXPECT_NEAR(q.formationHeating, 4.48 * PhysicalConstants::electronVolt<double>() * flux, 1.e-14 * q.formationHeating);
    EXPECT_GT(q.collisionInduced, 0.);
    EXPECT_LT(q.base.lines, modern::lineCooling(n, t, 0.).hydrogen);
}

TEST(AbelModern, ShieldingAttenuatesSolomonDissociationAndHeating) {
    Gas n{};
    n[H] = 1.;
    n[H2] = 0.1;
    n[HD] = 1.e-6;
    auto field = environment({}, 1.e-18, 3.);
    auto const thin = modern::shieldedRates(300., n, field);
    auto const heat = modern::thermalRates(n, 300., field).base.photoheating;
    EXPECT_GT(heat, 0.);
    EXPECT_DOUBLE_EQ(thin.base.photo[7], field.photo[7]);
    EXPECT_NEAR(thin.hdDissociation / field.photo[7], 1.55 / 1.39, 1.e-14);
    field.shieldingLength = 1.e21;
    auto const thick = modern::shieldedRates(300., n, field);
    EXPECT_LT(thick.base.photo[7], thin.base.photo[7]);
    EXPECT_LT(thick.hdDissociation, thin.hdDissociation);
    double const attenuated = modern::thermalRates(n, 300., field).base.photoheating;
    EXPECT_GT(attenuated, 0.);
    EXPECT_NEAR(attenuated, 6.4e-13 * (thick.base.photo[7] * n[H2] + thick.hdDissociation * n[HD]),
        1.e-15 * heat);
}

TEST(AbelModern, RejectInvalidRatesAndPreserveOnError) {
    modern::Rates r{};
    r.deuterium[2] = -1.;
    Gas n{};
    n[H] = 1.;
    auto const initial = n;
    EXPECT_THROW(modern::source(n, r), std::invalid_argument);
    double u = 1.;
    EXPECT_THROW(modern::advanceThermal(n, u, 5. / 3., 1.), std::out_of_range);
    EXPECT_EQ(n, initial);
    EXPECT_EQ(u, 1.);
}
}    // namespace
