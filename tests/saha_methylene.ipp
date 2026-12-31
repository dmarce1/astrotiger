#include "physical_constants.hpp"

// Equal numbers of H, D and C. Reference dissociation constants in
// cm^-6 from explicit oscillator sums (one Boltzmann term per level),
// the bounded rotor integral and the three-body translational ratio.
TEST(HelmholtzSahaCarbon, MethyleneMassAction) {
    auto h = mixture({{1. / 15, 1, 1}, {2. / 15, 2, 1}, {12. / 15, 12, 6}});
    h.sahaH2 = h.sahaDeuterium = h.sahaMethylene = true;
    helmholtz::Eos const eos;
    SahaState s{};
    EXPECT_FALSE(evaluateSaha(eos.tableView(), h, 1.e-5, 5000., s));
    h.sahaCarbonHydrides = true;
    struct Point {
        double t, hh, hd, dd, hhPlus, hdPlus, ddPlus;
    };
    constexpr Point samples[] = {
        {3000, 1.1977699111536e+35, 5.7104434489949e+34, 1.0889914192974e+35,
            3.2220253048802e+33, 1.5459681420131e+33, 2.9671055571819e+33},
        {5000, 1.6343959378674e+40, 8.0316891925676e+39, 1.5787580863831e+40,
            1.5309398093016e+39, 7.5401621589435e+38, 1.4854726789930e+39},
        {7000, 2.1882566367662e+42, 1.0844987266905e+42, 2.1499033113528e+42,
            3.4684539886893e+41, 1.7208770861064e+41, 3.4152712337785e+41}};
    for (auto const& r : samples) {
        SCOPED_TRACE(r.t);
        constexpr double rho = 1.e-5, avo = PhysicalConstants::avogadro<double>();
        ASSERT_TRUE(evaluateSaha(eos.tableView(), h, rho, r.t, s));
        double const ch = s.chFraction + s.chPlusFraction, cd = s.cdFraction + s.cdPlusFraction;
        double const hh = s.ch2Fraction + s.ch2PlusFraction, hd = s.chdFraction + s.chdPlusFraction;
        double const dd = s.cd2Fraction + s.cd2PlusFraction;
        double const nh = 1 - 2 * s.h2Fraction - s.hdFraction - ch - 2 * hh - hd;
        double const nd = 1 - 2 * s.d2Fraction - s.hdFraction - cd - 2 * dd - hd;
        double const nc = 1 - ch - cd - hh - hd - dd;
        ASSERT_GT(std::min({nh, nd, nc}), 0.);
        double const offset = s.eta - rho / 0.1;
        double const beta = PhysicalConstants::electronVolt<double>() / (PhysicalConstants::boltzmann<double>() * r.t);
        double const ion = 1 / (1 + 2 * std::exp(offset + 13.59844 * beta));
        double const ci = nc / (1 + 1.5 * std::exp(std::min(200. / 6, offset + 11.2603 * beta)));
        double const n = rho * avo / 15 * (1 - ion), H = n * nh, D = n * nd;
        auto const check = [](double value, double expected) {
            ASSERT_GT(value, 0.);
            EXPECT_NEAR(value / expected, 1., 1.e-8);
        };
        check(s.ch2Fraction, H * H * (nc - ci) / r.hh);
        check(s.chdFraction, H * D * (nc - ci) / r.hd);
        check(s.cd2Fraction, D * D * (nc - ci) / r.dd);
        check(s.ch2PlusFraction, H * H * ci / r.hhPlus);
        check(s.chdPlusFraction, H * D * ci / r.hdPlus);
        check(s.cd2PlusFraction, D * D * ci / r.ddPlus);
        double const charged = ci + s.chPlusFraction + s.cdPlusFraction +
            s.ch2PlusFraction + s.chdPlusFraction + s.cd2PlusFraction;
        EXPECT_NEAR(((nh + nd) * ion + charged) / (3 * s.freeCharge), 1., 2.e-6);
        double const energy = ((nh + nd) * ion * 13.59844 + charged * 11.2603) * avo * PhysicalConstants::electronVolt<double>() / 15;
        EXPECT_NEAR(s.ionizationEnergy / energy, 1., 2.e-6);
        double const lost = ch + cd + 2 * (hh + hd + dd) + s.h2Fraction + s.hdFraction + s.d2Fraction;
        EXPECT_NEAR(h.abar / s.molecularWeight, 1 + s.freeCharge - lost / 3, 2.e-15);
    }
}

TEST(HelmholtzSahaCarbon, MethyleneResponse) {
    for (auto h : {mixture({{2. / 14, 1, 1}, {12. / 14, 12, 6}}),
             mixture({{4. / 16, 2, 1}, {12. / 16, 12, 6}}),
             mixture({{1. / 15, 1, 1}, {2. / 15, 2, 1}, {12. / 15, 12, 6}}),
             mixture({{0.1, 1, 1}, {0.1, 2, 1}, {0.2, 4, 2}, {0.1, 7, 3},
                 {0.35, 12, 6}, {0.15, 16, 8}})}) {
        h.sahaH2 = h.sahaDeuterium = h.sahaCarbonHydrides = h.sahaMethylene = true;
        checkMolecularResponse(h);
        h.sahaOxygenMolecules = h.sahaFormylIons = h.sahaIsoformylIons = true;
        h.sahaHydrogenIons = h.sahaDeuteriumIons = h.sahaHeliumHydrides = h.sahaLithiumHydrides = true;
        h.sahaDeuteratedOxygen = h.sahaOxygenIons = h.sahaDeuteratedOxygenIons = true;
        checkMolecularResponse(h);
    }
}

TEST_F(HelmholtzLocalSaha, MethyleneLabelsAndCache) {
    select("CH2,CHD,CD2,CH2+,CHD+,CD2+,HD,C");
    auto& h = globalOptions.hydro;
    h.sahaH2 = h.sahaDeuterium = h.sahaCarbonHydrides = true;
    h.useLocalSaha();
    auto const samples = stellar_eos::projectPlasma<double, 8>([](int i) {
        std::array<double, 8> values{};
        values[i] = 1;
        return values;
    });
    for (int i = 0; i < 8; ++i) {
        auto const base = stellar_eos::fromEnergy(1., 1., samples[i]);
        ASSERT_GT(base.pressure, 0.);
        EXPECT_EQ(base.ch2Fraction + base.chdFraction + base.cd2Fraction +
            base.ch2PlusFraction + base.chdPlusFraction + base.cd2PlusFraction, 0.);
        h.sahaMethylene = true;
        auto const s = stellar_eos::fromEnergy(1., 1., samples[i]);
        ASSERT_GT(s.pressure, 0.);
        bool const H = i < 6 && i % 3 != 2, D = i < 6 && i % 3 != 0;
        EXPECT_EQ(s.ch2Fraction > 0., H);
        EXPECT_EQ(s.chdFraction > 0., H && D);
        EXPECT_EQ(s.cd2Fraction > 0., D);
        EXPECT_EQ(s.ch2PlusFraction > 0., H);
        EXPECT_EQ(s.chdPlusFraction > 0., H && D);
        EXPECT_EQ(s.cd2PlusFraction > 0., D);
        if (i >= 6)
            EXPECT_EQ(s.pressure, base.pressure);
        h.sahaMethylene = false;
        EXPECT_EQ(stellar_eos::fromEnergy(1., 1., samples[i]).pressure, base.pressure);
    }
}

TEST(HelmholtzSahaCarbon, MethyleneOxygenCompetition) {
    checkWaterCompetition(true, true, true, true, true, true);
}
