#include "physical_constants.hpp"

// Included by test_saha.cpp with the common mixture and inversion helpers.
TEST(HelmholtzSahaCarbon, MassActionChargeAndEnergy) {
    // Equal H, D and C counts. Direct finite vibrational sums and the
    // truncated rotor integral give n(C or C+) n(X) / n(CX or CX+) in cm^-3.
    auto h = mixture({{1. / 15, 1, 1}, {2. / 15, 2, 1}, {12. / 15, 12, 6}});
    h.sahaH2 = h.sahaCarbonHydrides = true;
    helmholtz::Eos const eos;
    SahaState s{};
    EXPECT_FALSE(evaluateSaha(eos.tableView(), h, 1.e-5, 5000., s));
    h.sahaDeuterium = true;
    struct Point {
        double t, ch, cd, chPlus, cdPlus;
    };
    for (auto const& r : {Point{3000, 9.3053454428772e+17, 9.0966922488649e+17, 2.2286794160497e+17, 2.1796245716060e+17},
             {5000, 1.9125863875410e+20, 1.9154657455631e+20, 1.1928772933200e+20, 1.1948605966042e+20},
             {7000, 1.7874892966273e+21, 1.8043742101399e+21, 1.6753466852733e+21, 1.6905073343110e+21}}) {
        SCOPED_TRACE(r.t);
        constexpr double rho = 1.e-5, avo = PhysicalConstants::avogadro<double>();
        ASSERT_TRUE(evaluateSaha(eos.tableView(), h, rho, r.t, s));
        double const ch = s.chFraction + s.chPlusFraction, cd = s.cdFraction + s.cdPlusFraction;
        double const nh = 1 - 2 * s.h2Fraction - s.hdFraction - ch;
        double const nd = 1 - 2 * s.d2Fraction - s.hdFraction - cd;
        double const nc = 1 - ch - cd;
        ASSERT_GT(std::min({nh, nd, nc}), 0.);
        double const offset = s.eta - rho / 0.1;
        double const beta = PhysicalConstants::electronVolt<double>() / (PhysicalConstants::boltzmann<double>() * r.t);
        double const ion = 1 / (1 + 2 * std::exp(offset + 13.59844 * beta));
        double const ci = nc / (1 + 1.5 * std::exp(std::min(200. / 6, offset + 11.2603 * beta)));
        double const n = rho * avo / 15 * (1 - ion);
        EXPECT_NEAR(n * nh * (nc - ci) / (r.ch * s.chFraction), 1., 1.e-8);
        EXPECT_NEAR(n * nd * (nc - ci) / (r.cd * s.cdFraction), 1., 1.e-8);
        EXPECT_NEAR(n * nh * ci / (r.chPlus * s.chPlusFraction), 1., 1.e-8);
        EXPECT_NEAR(n * nd * ci / (r.cdPlus * s.cdPlusFraction), 1., 1.e-8);
        double const carbonIons = ci + s.chPlusFraction + s.cdPlusFraction;
        EXPECT_NEAR(((nh + nd) * ion + carbonIons) / (3 * s.freeCharge), 1., 2.e-6);
        double const energy = ((nh + nd) * ion * 13.59844 + carbonIons * 11.2603) * avo * PhysicalConstants::electronVolt<double>() / 15;
        EXPECT_NEAR(s.ionizationEnergy / energy, 1., 2.e-6);
        double const lost = ch + cd + s.h2Fraction + s.hdFraction + s.d2Fraction;
        EXPECT_NEAR(h.abar / s.molecularWeight, 1 + s.freeCharge - lost / 3, 2.e-15);
    }
}

TEST(HelmholtzSahaCarbon, OxygenCompetition) {
    checkWaterCompetition(true, true, true, true, true);
}

TEST(HelmholtzSahaCarbon, ResponseAndInversion) {
    for (auto h : {mixture({{1. / 13, 1, 1}, {12. / 13, 12, 6}}),
             mixture({{2. / 14, 2, 1}, {12. / 14, 12, 6}}),
             mixture({{0.1, 1, 1}, {0.1, 2, 1}, {0.2, 4, 2}, {0.1, 7, 3},
                 {0.35, 12, 6}, {0.15, 16, 8}})}) {
        h.sahaH2 = h.sahaDeuterium = h.sahaCarbonHydrides = true;
        checkMolecularResponse(h);
        h.sahaOxygenMolecules = h.sahaFormylIons = h.sahaIsoformylIons = true;
        h.sahaHydrogenIons = h.sahaDeuteriumIons = h.sahaHeliumHydrides = h.sahaLithiumHydrides = true;
        h.sahaDeuteratedOxygen = h.sahaOxygenIons = h.sahaDeuteratedOxygenIons = true;
        checkMolecularResponse(h);
    }
}

TEST_F(HelmholtzLocalSaha, CarbonHydridesLabelsAndCache) {
    select("CH,CD,CH+,CD+,HD,C");
    auto& h = globalOptions.hydro;
    h.sahaH2 = h.sahaDeuterium = h.sahaOxygenMolecules = true;
    h.useLocalSaha();
    auto const samples = stellar_eos::projectPlasma<double, 6>([](int i) {
        std::array<double, 6> values{};
        values[i] = 1;
        return values;
    });
    for (int i = 0; i < 6; ++i) {
        auto const base = stellar_eos::fromEnergy(1., 1., samples[i]);
        ASSERT_GT(base.pressure, 0.);
        EXPECT_EQ(base.chFraction + base.cdFraction + base.chPlusFraction + base.cdPlusFraction, 0.);
        h.sahaCarbonHydrides = true;
        auto const state = stellar_eos::fromEnergy(1., 1., samples[i]);
        ASSERT_GT(state.pressure, 0.);
        EXPECT_EQ(state.chFraction > 0., i == 0 || i == 2);
        EXPECT_EQ(state.chPlusFraction > 0., i == 0 || i == 2);
        EXPECT_EQ(state.cdFraction > 0., i == 1 || i == 3);
        EXPECT_EQ(state.cdPlusFraction > 0., i == 1 || i == 3);
        if (i >= 4)
            EXPECT_EQ(state.pressure, base.pressure);
        h.sahaCarbonHydrides = false;
        auto const restored = stellar_eos::fromEnergy(1., 1., samples[i]);
        EXPECT_EQ(restored.pressure, base.pressure);
    }
}
