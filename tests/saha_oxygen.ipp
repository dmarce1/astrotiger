#include "physical_constants.hpp"

// Included in test_saha.cpp to share the mixture and EOS fixtures.
TEST(HelmholtzSahaOxygen, MassActionChargeAndParticleCount) {
    // 4 H, 1 C and 2 O. K_n from the NASA Glenn CO and OH records and
    // Vidler & Tennyson Table II, using CODATA constants, collapsed
    // ground terms and 12C,16O masses. Water has units cm^-6.
    auto h = mixture({{4. / 48, 1, 1}, {12. / 48, 12, 6}, {32. / 48, 16, 8}});
    h.sahaH2 = h.sahaDeuterium = h.sahaOxygenMolecules = true;
    struct Point {
        double t, rho, co, oh, water;
    };
    helmholtz::Eos const eos;
    for (auto const& ref : {Point{3000, 1.e-8, 5.68448e6, 3.54862e16, 7.70387e32},
             Point{6000, 1.e-4, 1.04942e16, 1.63837e20, 5.66720e40}}) {
        SCOPED_TRACE(ref.t);
        SahaState s{};
        ASSERT_TRUE(evaluateSaha(eos.tableView(), h, ref.rho, ref.t, s));
        double const co = 2 * s.coFraction, oh = 2 * s.ohFraction, water = 2 * s.h2oFraction;
        double const freeH = 4 * (1 - s.h2Fraction) - oh - 2 * water;
        double const freeC = 1 - co, freeO = 2 - co - oh - water;
        ASSERT_GT(freeH, 0);
        ASSERT_GT(freeC, 0);
        ASSERT_GT(freeO, 0);
        double const offset = s.eta - ref.rho / 0.1;
        auto const ion = [&](double ratio, double threshold) {
            double const r = ratio * std::exp(-offset - PhysicalConstants::electronVolt<double>() * threshold / (PhysicalConstants::boltzmann<double>() * ref.t));
            return r / (1 + r);
        };
        // Higher ionization stages are negligible at these state points.
        double const p = ion(0.5, 13.59844), ci = ion(6. / 9, 11.2603), oi = ion(4. / 9, 13.61806);
        double const n = ref.rho * PhysicalConstants::avogadro<double>() / 48;
        double const nh = n * freeH * (1 - p), nc = n * freeC * (1 - ci), o = freeO * (1 - oi);
        EXPECT_NEAR(nc * o / (co * ref.co), 1, 5.e-4);
        EXPECT_NEAR(nh * o / (oh * ref.oh), 1, 5.e-4);
        EXPECT_NEAR(nh * nh * o / (water * ref.water), 1, 5.e-4);
        EXPECT_NEAR((freeH * p + freeC * ci + freeO * oi) / (7 * s.freeCharge), 1, 1.e-6);
        double const lost = 2 * s.h2Fraction + co + oh + 2 * water;
        EXPECT_NEAR(h.abar / s.molecularWeight, 1 + s.freeCharge - lost / 7, 2.e-15);
    }
}

TEST(HelmholtzSahaOxygen, ColdCompetitionAndHydrogenFreeCO) {
    helmholtz::Eos const eos;
    for (double ratio : {0., 0.5, 1. - 1.e-9, 1., 1. + 1.e-9, 1.5}) {
        SCOPED_TRACE(ratio);
        double const mass = 4 + 12 * ratio + 16;
        auto h = mixture({{4 / mass, 1, 1}, {12 * ratio / mass, 12, 6}, {16 / mass, 16, 8}});
        h.sahaH2 = h.sahaDeuterium = h.sahaOxygenMolecules = true;
        SahaState s{};
        ASSERT_TRUE(evaluateSaha(eos.tableView(), h, 1.e-4, 1000, s));
        EXPECT_NEAR(s.coFraction, std::min(1., ratio), 1.e-10);
        EXPECT_NEAR(s.coFraction + s.h2oFraction, 1., 1.e-8);
        EXPECT_NEAR(4 * s.h2Fraction + s.ohFraction + 2 * s.h2oFraction, 4., 1.e-7);
        EXPECT_GT(s.energy.value, 0.);
    }
    // Split carbon across two rows to catch accidental double counting.
    auto co = mixture({{6. / 28, 12, 6}, {16. / 28, 16, 8}, {6. / 28, 12, 6}});
    co.sahaH2 = co.sahaDeuterium = co.sahaOxygenMolecules = true;
    SahaState s{};
    ASSERT_TRUE(evaluateSaha(eos.tableView(), co, 1.e-4, 1000, s));
    EXPECT_NEAR(s.coFraction, 1., 1.e-13);
    EXPECT_EQ(s.ohFraction + s.h2oFraction + s.h2Fraction, 0.);
    EXPECT_NEAR(s.molecularWeight, 28., 1.e-12);
    // CO ground state energy is zero. Translation plus internal excitation
    // from the JANAF C-093 enthalpy increment at 1000 K, minus RT.
    EXPECT_NEAR(s.energy.value / (PhysicalConstants::gasConstant<double>() * 1000 / 28), (21690 + 8671) / (1.e-4 * PhysicalConstants::gasConstant<double>()) - 1, 0.002);
    checkMolecularResponse(co);
}

TEST(HelmholtzSahaOxygen, NearlySaturatedInventories) {
    // The cold residual must resolve trace OH as H2O consumes all
    // remaining H and O, including mixtures with almost equal C and O.
    helmholtz::Eos const eos;
    for (double carbon : {0., 0.5, 1. - 1.e-8, 1., 1. + 1.e-8}) {
        SCOPED_TRACE(carbon);
        double const hydrogen = std::max(1.e-9, 2 * (1 - carbon));
        double const mass = hydrogen + 12 * carbon + 16;
        auto h = mixture({{hydrogen / mass, 1, 1}, {12 * carbon / mass, 12, 6}, {16 / mass, 16, 8}});
        h.sahaH2 = h.sahaDeuterium = h.sahaOxygenMolecules = true;
        for (double rho : {1.e-12, 1.e-7, 1.e-2}) {
            SCOPED_TRACE(rho);
            for (double t : {1001., 1750., 2600., 4500., 6500., 10000.}) {
                SCOPED_TRACE(t);
                SahaState s{};
                ASSERT_TRUE(evaluateSaha(eos.tableView(), h, rho, t, s));
                EXPECT_GE(s.coFraction, 0.);
                EXPECT_GT(s.ohFraction, 0.);
                EXPECT_GT(s.h2oFraction, 0.);
                EXPECT_LE(s.coFraction, carbon + 1.e-14);
                EXPECT_LE(s.coFraction + s.ohFraction + s.h2oFraction, 1. + 1.e-14);
                EXPECT_LE(s.h2Fraction + (s.ohFraction + 2 * s.h2oFraction) / hydrogen, 1. + 1.e-14);
                EXPECT_GT(s.soundSquared, 0.);
                // The empirical Coulomb term can make Cv negative in
                // dense gas. Check the actual derivative at every point.
                SahaState hot{}, cold{};
                double const dt = 1.e-5 * t;
                ASSERT_TRUE(evaluateSaha(eos.tableView(), h, rho, t + dt, hot));
                ASSERT_TRUE(evaluateSaha(eos.tableView(), h, rho, t - dt, cold));
                double const cv = (hot.energy.value - cold.energy.value) / (2 * dt);
                EXPECT_NEAR(s.energy.dTemperature / cv, 1., 2.e-5);
                if (s.coupling < 1)
                    EXPECT_GT(s.energy.dTemperature, 0.);
                if (cv <= 0) {
                    // A second, stable branch may have the same energy.
                    // Never return the unstable root to hydrodynamics.
                    SahaState recovered{};
                    double temperature;
                    if (stellar_eos::invertSaha(eos.tableView(), h, rho, s.energy.value,
                            helmholtz::Variable::energy, temperature, recovered)) {
                        EXPECT_GT(recovered.energy.dTemperature, 0.);
                        EXPECT_GT(std::abs(temperature - t), dt);
                    }
                }
            }
        }
    }
}

TEST(HelmholtzSahaOxygen, CoupledResponseAndMissingElements) {
    helmholtz::Eos const eos;
    for (auto h : {gas(), mixture({{1., 16, 8}}), mixture({{0.2, 2, 1}, {0.8, 16, 8}}),
             mixture({{1. / 9, 1, 1}, {8. / 9, 16, 8}}),
             mixture({{0.2, 1, 1}, {0.1, 2, 1}, {0.1, 4, 2}, {0.08, 7, 3},
                 {0.12, 12, 6}, {0.4, 16, 8}})}) {
        h.sahaH2 = h.sahaDeuterium = h.sahaHydrogenIons = h.sahaDeuteriumIons = true;
        h.sahaHeliumHydrides = h.sahaLithiumHydrides = true;
        SahaState off{}, on{};
        ASSERT_TRUE(evaluateSaha(eos.tableView(), h, 1.e-4, 4000., off));
        EXPECT_EQ(off.coFraction + off.ohFraction + off.h2oFraction, 0.);
        h.sahaOxygenMolecules = true;
        ASSERT_TRUE(evaluateSaha(eos.tableView(), h, 1.e-4, 4000., on));
        bool hydrogen = false, carbon = false, oxygen = false;
        for (auto const& n : h.sahaMixture) {
            hydrogen |= n.mass == 1;
            carbon |= n.charge == 6;
            oxygen |= n.charge == 8;
        }
        EXPECT_EQ(on.coFraction > 0, carbon && oxygen);
        EXPECT_EQ(on.ohFraction > 0, hydrogen && oxygen);
        EXPECT_EQ(on.h2oFraction > 0, hydrogen && oxygen);
        if (!oxygen || !(hydrogen || carbon)) {
            EXPECT_EQ(on.pressure.value, off.pressure.value);
            EXPECT_EQ(on.freeCharge, off.freeCharge);
            EXPECT_EQ(on.molecularWeight, off.molecularWeight);
        } else {
            checkMolecularResponse(h);
        }
    }
}

TEST_F(HelmholtzLocalSaha, OxygenLabelsAndCache) {
    select("CO,OH,H2O");
    auto& h = globalOptions.hydro;
    h.sahaH2 = h.sahaDeuterium = true;
    h.useLocalSaha();
    auto const samples = stellar_eos::projectPlasma<double, 3>([](int i) {
        std::array<double, 3> values{};
        values[i] = 1;
        return values;
    });
    auto const original = stellar_eos::fromEnergy(1., 1., samples[0]);
    ASSERT_GT(original.pressure, 0);
    EXPECT_EQ(original.coFraction, 0);
    h.sahaOxygenMolecules = true;
    for (int i : {0, 1, 2}) {
        auto const state = stellar_eos::fromEnergy(1., 1., samples[i]);
        ASSERT_GT(state.pressure, 0);
        EXPECT_EQ(state.coFraction > 0, i == 0);
        EXPECT_EQ(state.ohFraction > 0, i != 0);
        EXPECT_EQ(state.h2oFraction > 0, i != 0);
    }
    h.sahaOxygenMolecules = false;
    EXPECT_EQ(stellar_eos::fromEnergy(1., 1., samples[0]).pressure, original.pressure);
}

TEST(HelmholtzSahaOxygen, DeuteratedMassAction) {
    // One H, one D and one O nucleus. Independent number-density
    // dissociation constants from the unfitted NASA OD, Hewitt HDO and
    // Simko D2O partition sums with CODATA constants and 16O masses.
    // OD uses cm^-3 and the water channels use cm^-6.
    struct Point {
        double t, od, hdo, d2o;
    };
    auto h = mixture({{1. / 19, 1, 1}, {2. / 19, 2, 1}, {16. / 19, 16, 8}});
    h.sahaH2 = h.sahaDeuterium = h.sahaOxygenMolecules = h.sahaDeuteratedOxygen = true;
    helmholtz::Eos const eos;
    for (auto const& ref : {Point{1000., 26.389883, 1.2800657, 1.5928779},
             {2000., 5.8471914e12, 3.0756448e24, 5.3745194e24},
             {3000., 3.3590704e16, 3.6162081e32, 6.8227020e32},
             {4000., 2.4323220e18, 3.5439436e36, 6.7896388e36},
             {5000., 3.0675413e19, 8.3267088e38, 1.5639779e39},
             {6000., 1.6175730e20, 3.1032743e40, 5.5709499e40}}) {
        SCOPED_TRACE(ref.t);
        double const n = std::sqrt(ref.hdo);
        double const rho = 19 * n / PhysicalConstants::avogadro<double>();
        SahaState s{};
        ASSERT_TRUE(evaluateSaha(eos.tableView(), h, rho, ref.t, s));
        double const common = s.hdFraction + s.hdoFraction;
        double const freeH = 1 - common - 2 * (s.h2Fraction + s.h2oFraction) - s.ohFraction;
        double const freeD = 1 - common - 2 * (s.d2Fraction + s.d2oFraction) - s.odFraction;
        double const waters = s.h2oFraction + s.hdoFraction + s.d2oFraction;
        double const freeO = 1 - waters - s.ohFraction - s.odFraction;
        ASSERT_GT(freeH, 0.);
        ASSERT_GT(freeD, 0.);
        ASSERT_GT(freeO, 0.);
        double const eta = s.eta - rho / 0.1;
        double const beta = PhysicalConstants::electronVolt<double>() / (PhysicalConstants::boltzmann<double>() * ref.t);
        double const x = 1 / (1 + 0.5 * std::exp(-eta - 13.59844 * beta));
        double const o = freeO / (1 + (4. / 9) * std::exp(-eta - 13.61806 * beta));
        double const nd = n * freeD * x, nh = n * freeH * x;
        EXPECT_NEAR(nd * o / (s.odFraction * ref.od), 1., 2.e-4);
        EXPECT_NEAR(nh * nd * o / (s.hdoFraction * ref.hdo), 1., 6.e-4);
        EXPECT_NEAR(nd * nd * o / (s.d2oFraction * ref.d2o), 1., 2.e-4);
        double const lost = s.h2Fraction + s.hdFraction + s.d2Fraction +
            s.ohFraction + s.odFraction + 2 * waters;
        EXPECT_NEAR(h.abar / s.molecularWeight, 1 + s.freeCharge - lost / 3, 2.e-15);
    }
}

void checkWaterCompetition(bool ions, bool heavyIons = false, bool formyl = false,
    bool isoformyl = false, bool hydrides = false, bool methylene = false) {
    // At H+D = 2(O-C) very little of either isotope can remain free
    // in cold gas. Check each inventory relative to its own scale.
    helmholtz::Eos const eos;
    for (double carbon : {0., 0.5, 1. - 1.e-8, 1. + 1.e-8}) {
        SCOPED_TRACE(carbon);
        double const total = std::max(1.e-9, 2 * (1 - carbon));
        for (double fraction : {1.e-10, 0.5, 1. - 1.e-10, 1.}) {
            SCOPED_TRACE(fraction);
            double const d = fraction * total, p = (1 - fraction) * total;
            double const mass = p + 2 * d + 12 * carbon + 16;
            auto h = mixture({{p / mass, 1, 1}, {2 * d / mass, 2, 1},
                {12 * carbon / mass, 12, 6}, {16 / mass, 16, 8}});
            h.sahaH2 = h.sahaDeuterium = h.sahaOxygenMolecules = h.sahaDeuteratedOxygen = true;
            h.sahaOxygenIons = ions;
            h.sahaDeuteratedOxygenIons = heavyIons;
            h.sahaFormylIons = formyl;
            h.sahaIsoformylIons = isoformyl;
            h.sahaCarbonHydrides = hydrides;
            h.sahaMethylene = methylene;
            for (double rho : {1.e-12, 1.e-4}) {
                SCOPED_TRACE(rho);
                for (double t : {1001., 1750., 3000., 6000.}) {
                    SCOPED_TRACE(t);
                    SahaState s{};
                    ASSERT_TRUE(evaluateSaha(eos.tableView(), h, rho, t, s));
                    double const shared = total * s.hdFraction / 2 + s.hdoFraction + s.hdoPlusFraction;
                    double const hc = s.hcoPlusFraction + s.hocPlusFraction;
                    double const dc = s.dcoPlusFraction + s.docPlusFraction;
                    double const co = s.coFraction + s.coPlusFraction + hc + dc;
                    EXPECT_EQ(s.hocPlusFraction > 0., isoformyl && p > 0 && carbon > 0);
                    EXPECT_EQ(s.docPlusFraction > 0., isoformyl && carbon > 0);
                    EXPECT_EQ(s.hcoPlusFraction > 0., formyl && p > 0 && carbon > 0);
                    EXPECT_EQ(s.dcoPlusFraction > 0., formyl && carbon > 0);
                    double const oh = s.ohFraction + s.ohPlusFraction;
                    double const water = s.h2oFraction + s.h2oPlusFraction;
                    double const od = s.odFraction + s.odPlusFraction;
                    double const heavy = s.d2oFraction + s.d2oPlusFraction;
                    double const ch = carbon * (s.chFraction + s.chPlusFraction);
                    double const cd = carbon * (s.cdFraction + s.cdPlusFraction);
                    double const hh = carbon * (s.ch2Fraction + s.ch2PlusFraction);
                    double const hd = carbon * (s.chdFraction + s.chdPlusFraction);
                    double const dd = carbon * (s.cd2Fraction + s.cd2PlusFraction);
                    EXPECT_EQ(hh > 0., methylene && p > 0 && carbon > 0);
                    EXPECT_EQ(hd > 0., methylene && p > 0 && carbon > 0);
                    EXPECT_EQ(dd > 0., methylene && carbon > 0);
                    EXPECT_EQ(ch > 0., hydrides && p > 0 && carbon > 0);
                    EXPECT_EQ(cd > 0., hydrides && carbon > 0);
                    double const boundH = shared + hc + ch + 2 * hh + hd + total * s.h2Fraction + oh + 2 * water +
                        3 * s.h3oPlusFraction + 2 * s.h2doPlusFraction + s.hd2oPlusFraction;
                    double const boundD = shared + dc + cd + 2 * dd + hd + total * s.d2Fraction + od + 2 * heavy +
                        s.h2doPlusFraction + 2 * s.hd2oPlusFraction + 3 * s.d3oPlusFraction;
                    double const boundO = co + oh + od + water + s.hdoFraction + s.hdoPlusFraction + heavy +
                        s.h3oPlusFraction + s.h2doPlusFraction + s.hd2oPlusFraction + s.d3oPlusFraction;
                    EXPECT_EQ(s.odPlusFraction > 0., heavyIons);
                    EXPECT_EQ(s.d2oPlusFraction > 0., heavyIons);
                    EXPECT_EQ(s.d3oPlusFraction > 0., heavyIons);
                    EXPECT_EQ(s.hdoPlusFraction > 0., heavyIons && p > 0.);
                    EXPECT_EQ(s.h2doPlusFraction > 0., heavyIons && p > 0.);
                    EXPECT_EQ(s.hd2oPlusFraction > 0., heavyIons && p > 0.);
                    EXPECT_LE(boundH, p * (1 + 2.e-13));
                    EXPECT_LE(boundD, d * (1 + 2.e-13));
                    EXPECT_LE(co + ch + cd + hh + hd + dd, carbon * (1 + 2.e-13));
                    EXPECT_LE(boundO, 1 + 2.e-13);
                    EXPECT_GT(s.odFraction, 0.);
                    EXPECT_GT(s.d2oFraction, 0.);
                    EXPECT_EQ(s.hdoFraction > 0., p > 0.);
                    EXPECT_GT(s.soundSquared, 0.);
                    SahaState hot{}, cold{};
                    double const dt = 1.e-5 * t;
                    ASSERT_TRUE(evaluateSaha(eos.tableView(), h, rho, t + dt, hot));
                    ASSERT_TRUE(evaluateSaha(eos.tableView(), h, rho, t - dt, cold));
                    double const cv = (hot.energy.value - cold.energy.value) / (2 * dt);
                    EXPECT_NEAR(s.energy.dTemperature / cv, 1., 2.e-5);
                }
            }
        }
    }
}

TEST(HelmholtzSahaOxygen, DeuteratedWaterCompetition) {
    checkWaterCompetition(false);
}

TEST(HelmholtzSahaOxygen, IonWaterCompetition) {
    checkWaterCompetition(true);
}

TEST(HelmholtzSahaOxygen, DeuteratedResponseAndLimitingInventories) {
    helmholtz::Eos const eos;
    for (auto h : {mixture({{0.2, 2, 1}, {0.8, 16, 8}}),
             mixture({{1. / 19, 1, 1}, {2. / 19, 2, 1}, {16. / 19, 16, 8}}),
             mixture({{0.1, 1, 1}, {0.1, 2, 1}, {0.2, 4, 2}, {0.1, 7, 3},
                 {0.1, 12, 6}, {0.4, 16, 8}}),
             mixture({{0.5, 1, 1}, {1.e-10, 2, 1}, {0.4999999999, 16, 8}})}) {
        h.sahaH2 = h.sahaDeuterium = h.sahaHydrogenIons = h.sahaDeuteriumIons = true;
        h.sahaHeliumHydrides = h.sahaLithiumHydrides = h.sahaOxygenMolecules = true;
        SahaState s{};
        ASSERT_TRUE(evaluateSaha(eos.tableView(), h, 1.e-5, 3000., s));
        EXPECT_EQ(s.odFraction + s.hdoFraction + s.d2oFraction, 0.);
        h.sahaDeuteratedOxygen = true;
        ASSERT_TRUE(evaluateSaha(eos.tableView(), h, 1.e-5, 3000., s));
        EXPECT_GT(s.odFraction, 0.);
        EXPECT_GT(s.d2oFraction, 0.);
        EXPECT_EQ(s.hdoFraction > 0., h.sahaMixture.front().mass == 1);
        checkMolecularResponse(h);
        h.sahaOxygenIons = h.sahaDeuteratedOxygenIons = true;
        checkMolecularResponse(h);
    }
    for (auto h : {mixture({{0.1, 1, 1}, {0.3, 12, 6}, {0.6, 16, 8}}),
             mixture({{0.2, 1, 1}, {0.8, 2, 1}}), mixture({{1., 16, 8}})}) {
        h.sahaH2 = h.sahaDeuterium = h.sahaOxygenMolecules = true;
        SahaState a{}, b{};
        ASSERT_TRUE(evaluateSaha(eos.tableView(), h, 1.e-5, 3000., a));
        h.sahaDeuteratedOxygen = true;
        ASSERT_TRUE(evaluateSaha(eos.tableView(), h, 1.e-5, 3000., b));
        EXPECT_EQ(b.odFraction + b.hdoFraction + b.d2oFraction, 0.);
        EXPECT_EQ(a.coFraction, b.coFraction);
        EXPECT_EQ(a.ohFraction, b.ohFraction);
        EXPECT_EQ(a.h2oFraction, b.h2oFraction);
        EXPECT_EQ(a.energy.value, b.energy.value);
        EXPECT_EQ(a.pressure.value, b.pressure.value);
        EXPECT_EQ(a.soundSquared, b.soundSquared);
        h.sahaOxygenMolecules = false;
        EXPECT_FALSE(evaluateSaha(eos.tableView(), h, 1.e-5, 3000., b));
    }
}

TEST_F(HelmholtzLocalSaha, DeuteratedOxygenLabelsAndCache) {
    select("OD,HDO,D2O");
    auto& h = globalOptions.hydro;
    h.sahaH2 = h.sahaDeuterium = h.sahaOxygenMolecules = true;
    h.useLocalSaha();
    auto const samples = stellar_eos::projectPlasma<double, 3>([](int i) {
        std::array<double, 3> values{};
        values[i] = 1;
        return values;
    });
    auto const original = stellar_eos::fromEnergy(1., 1., samples[1]);
    ASSERT_GT(original.pressure, 0.);
    EXPECT_EQ(original.hdoFraction, 0.);
    h.sahaDeuteratedOxygen = true;
    for (int i : {1, 0, 2}) {
        auto const gas = stellar_eos::fromEnergy(1., 1., samples[i]);
        ASSERT_GT(gas.pressure, 0.);
        EXPECT_GT(gas.odFraction, 0.);
        EXPECT_GT(gas.d2oFraction, 0.);
        EXPECT_EQ(gas.hdoFraction > 0., i == 1);
        EXPECT_EQ(gas.ohFraction > 0., i == 1);
        EXPECT_EQ(gas.h2oFraction > 0., i == 1);
    }
    h.sahaDeuteratedOxygen = false;
    EXPECT_EQ(stellar_eos::fromEnergy(1., 1., samples[1]).pressure, original.pressure);
}

TEST(HelmholtzSahaOxygen, MolecularIonChargeAndMassAction) {
    // 4 H, 1 C and 2 O. Ratios n(ion)/n(neutral) times exp(eta-rho/0.1)
    // from the unfitted NASA CEA partition functions, Vidler & Tennyson
    // Table II for water and spectroscopic thresholds using the EOS k.
    // Last column is n(H+) n(H2O)/n(H3O+) in cm^-3 using CODATA and ATcT.
    struct Point {
        double t, rho, co, oh, water, proton;
    };
    auto h = mixture({{4. / 48, 1, 1}, {12. / 48, 12, 6}, {32. / 48, 16, 8}});
    h.sahaH2 = h.sahaDeuterium = h.sahaOxygenMolecules = h.sahaOxygenIons = true;
    helmholtz::Eos const eos;
    for (auto const& ref : {Point{1000., 1.e-12, 4.5958955214e-71, 2.2434866991e-66, 5.8063338908e-64, 5.212234e-12},
             {3000., 1.e-6, 5.5487055314e-24, 1.2864538829e-22, 1.5590064225e-21, 4.1394673e12},
             {6000., 1.e-4, 3.3494549565e-12, 1.2109996428e-11, 7.0558544990e-11, 2.6580343e18}}) {
        SCOPED_TRACE(ref.t);
        SahaState s{};
        ASSERT_TRUE(evaluateSaha(eos.tableView(), h, ref.rho, ref.t, s));
        double const eta = s.eta - ref.rho / 0.1;
        double const scale = std::exp(eta);
        EXPECT_NEAR(s.coPlusFraction * scale / (s.coFraction * ref.co), 1., 3.e-5);
        EXPECT_NEAR(s.ohPlusFraction * scale / (s.ohFraction * ref.oh), 1., 3.e-5);
        EXPECT_NEAR(s.h2oPlusFraction * scale / (s.h2oFraction * ref.water), 1., 2.e-4);
        double const co = 2 * (s.coFraction + s.coPlusFraction);
        double const oh = 2 * (s.ohFraction + s.ohPlusFraction);
        double const water = 2 * (s.h2oFraction + s.h2oPlusFraction);
        double const hydronium = 2 * s.h3oPlusFraction;
        double const freeH = 4 * (1 - s.h2Fraction) - oh - 2 * water - 3 * hydronium;
        double const freeO = 2 - co - oh - water - hydronium;
        EXPECT_GT(freeH, 0.);
        EXPECT_GE(freeO, -1.e-14);
        EXPECT_LE(co, 1. + 1.e-14);
        double const beta = PhysicalConstants::electronVolt<double>() / (PhysicalConstants::boltzmann<double>() * ref.t);
        double const protons = freeH / (1 + 2 * std::exp(13.59844 * beta + eta));
        double const n = ref.rho * PhysicalConstants::avogadro<double>() / 48;
        EXPECT_NEAR(n * protons * s.h2oFraction / (s.h3oPlusFraction * ref.proton), 1., 3.e-4);
        double const loss = 2 * s.h2Fraction + co + oh + 2 * water + 3 * hydronium;
        EXPECT_NEAR(h.abar / s.molecularWeight, 1 + s.freeCharge - loss / 7, 2.e-15);
        // First stages dominate here. Retain the Timmes exponent cap.
        double const c = (1 - co) / (1 + 1.5 * std::exp(std::min(200. / 6, 11.2603 * beta + eta)));
        double const o = freeO / (1 + 2.25 * std::exp(std::min(25., 13.61806 * beta + eta)));
        double const charged = 2 * (s.coPlusFraction + s.ohPlusFraction + s.h2oPlusFraction) + hydronium;
        EXPECT_NEAR((protons + c + o + charged) / (7 * s.freeCharge), 1., 1.e-6);
        double const atomic = (protons + hydronium) * 13.59844 + c * 11.2603 + o * 13.61806;
        double const molecular = 2 * (s.coPlusFraction * 14.014 + s.ohPlusFraction * 13.017 +
            s.h2oPlusFraction * 12.6174131);
        double const energy = (atomic * PhysicalConstants::electronVolt<double>() + molecular * PhysicalConstants::electronVolt<double>()) * PhysicalConstants::avogadro<double>() / 48;
        EXPECT_NEAR(s.ionizationEnergy / energy, 1., 1.e-6);
    }
}

TEST(HelmholtzSahaOxygen, IonResponseAndMissingElements) {
    helmholtz::Eos const eos;
    for (auto h : {mixture({{12. / 28, 12, 6}, {16. / 28, 16, 8}}),
             mixture({{1. / 9, 1, 1}, {8. / 9, 16, 8}}), mixture({{0.2, 2, 1}, {0.8, 16, 8}}),
             mixture({{0.1, 1, 1}, {0.1, 2, 1}, {0.2, 4, 2}, {0.1, 7, 3},
                 {0.1, 12, 6}, {0.4, 16, 8}}), gas()}) {
        h.sahaH2 = h.sahaDeuterium = h.sahaOxygenMolecules = h.sahaDeuteratedOxygen = true;
        h.sahaHydrogenIons = h.sahaDeuteriumIons = h.sahaLithiumHydrides = h.sahaHeliumHydrides = true;
        SahaState a{}, b{};
        ASSERT_TRUE(evaluateSaha(eos.tableView(), h, 1.e-5, 4000., a));
        EXPECT_EQ(a.coPlusFraction + a.ohPlusFraction + a.h2oPlusFraction + a.h3oPlusFraction, 0.);
        h.sahaOxygenIons = true;
        ASSERT_TRUE(evaluateSaha(eos.tableView(), h, 1.e-5, 4000., b));
        bool hydrogen = false, carbon = false, oxygen = false;
        for (auto const& n : h.sahaMixture) {
            hydrogen |= n.mass == 1;
            carbon |= n.charge == 6;
            oxygen |= n.charge == 8;
        }
        EXPECT_EQ(b.coPlusFraction > 0., carbon && oxygen);
        EXPECT_EQ(b.ohPlusFraction > 0., hydrogen && oxygen);
        EXPECT_EQ(b.h2oPlusFraction > 0., hydrogen && oxygen);
        EXPECT_EQ(b.h3oPlusFraction > 0., hydrogen && oxygen);
        if (!oxygen || !(carbon || hydrogen)) {
            EXPECT_EQ(a.freeCharge, b.freeCharge);
            EXPECT_EQ(a.energy.value, b.energy.value);
            EXPECT_EQ(a.soundSquared, b.soundSquared);
        } else {
            checkMolecularResponse(h);
        }
        h.sahaDeuteratedOxygenIons = true;
        SahaState heavy{};
        ASSERT_TRUE(evaluateSaha(eos.tableView(), h, 1.e-5, 4000., heavy));
        if (b.odFraction == 0) {
            EXPECT_EQ(heavy.freeCharge, b.freeCharge);
            EXPECT_EQ(heavy.energy.value, b.energy.value);
            EXPECT_EQ(heavy.soundSquared, b.soundSquared);
            EXPECT_EQ(heavy.h3oPlusFraction, b.h3oPlusFraction);
            EXPECT_EQ(heavy.coPlusFraction, b.coPlusFraction);
            EXPECT_EQ(heavy.odPlusFraction + heavy.hdoPlusFraction + heavy.d2oPlusFraction +
                heavy.h2doPlusFraction + heavy.hd2oPlusFraction + heavy.d3oPlusFraction, 0.);
        } else {
            EXPECT_GT(heavy.d3oPlusFraction, 0.);
            checkMolecularResponse(h);
        }
        h.sahaOxygenIons = false;
        EXPECT_FALSE(evaluateSaha(eos.tableView(), h, 1.e-5, 4000., heavy));
        h.sahaOxygenIons = true;
        h.sahaDeuteratedOxygen = false;
        EXPECT_FALSE(evaluateSaha(eos.tableView(), h, 1.e-5, 4000., heavy));
        h.sahaDeuteratedOxygenIons = false;
        h.sahaOxygenMolecules = h.sahaDeuteratedOxygen = false;
        EXPECT_FALSE(evaluateSaha(eos.tableView(), h, 1.e-5, 4000., b));
    }
}

TEST_F(HelmholtzLocalSaha, OxygenIonLabelsAndCache) {
    select("CO+,OH+,H2O+,H3O+");
    auto& h = globalOptions.hydro;
    h.sahaH2 = h.sahaDeuterium = h.sahaOxygenMolecules = true;
    h.useLocalSaha();
    auto const samples = stellar_eos::projectPlasma<double, 4>([](int i) {
        std::array<double, 4> values{};
        values[i] = 1;
        return values;
    });
    auto const original = stellar_eos::fromEnergy(1., 1., samples[3]);
    ASSERT_GT(original.pressure, 0.);
    EXPECT_EQ(original.h3oPlusFraction, 0.);
    h.sahaOxygenIons = true;
    for (int i : {3, 0, 1, 2}) {
        auto const state = stellar_eos::fromEnergy(1., 1., samples[i]);
        EXPECT_GT(state.pressure, 0.);
        EXPECT_EQ(state.coPlusFraction > 0., i == 0);
        EXPECT_EQ(state.ohPlusFraction > 0., i != 0);
        EXPECT_EQ(state.h2oPlusFraction > 0., i != 0);
        EXPECT_EQ(state.h3oPlusFraction > 0., i != 0);
    }
    h.sahaOxygenIons = false;
    EXPECT_EQ(stellar_eos::fromEnergy(1., 1., samples[3]).pressure, original.pressure);
}

TEST(HelmholtzSahaOxygen, HeavyIonWaterCompetition) {
    checkWaterCompetition(true, true);
}

TEST(HelmholtzSahaOxygen, HeavyIonMassActionAndCharge) {
    // One H, D and O each. Ion exchange ratios relative to the fully
    // protiated ion, divided by (free D/free H)^k for k substitutions.
    // Independent calculation using total mass ratios, spectroscopic
    // thresholds and spin-normalized rotor and oscillator corrections.
    struct Point {
        double t, rho, od, hdo, d2o, h2do, hd2o, d3o;
    };
    auto h = mixture({{1. / 19, 1, 1}, {2. / 19, 2, 1}, {16. / 19, 16, 8}});
    h.sahaH2 = h.sahaDeuterium = h.sahaOxygenMolecules = h.sahaDeuteratedOxygen = true;
    h.sahaOxygenIons = h.sahaDeuteratedOxygenIons = true;
    helmholtz::Eos const eos;
    for (auto const& ref : {Point{1000., 1.e-12, 1.3574303, 2.9422086, 2.1511444, 4.7545984, 7.5395955, 3.9858749},
             {3000., 1.e-6, 1.0307264, 2.0888000, 1.0852285, 3.1919721, 3.3962550, 1.2040551},
             {6000., 1.e-4, 0.9952121, 2.0022598, 0.9975070, 3.0479927, 3.0967541, 1.0483376}}) {
        SCOPED_TRACE(ref.t);
        SahaState s{};
        ASSERT_TRUE(evaluateSaha(eos.tableView(), h, ref.rho, ref.t, s));
        double const oh = s.ohFraction + s.ohPlusFraction, od = s.odFraction + s.odPlusFraction;
        double const h2o = s.h2oFraction + s.h2oPlusFraction, d2o = s.d2oFraction + s.d2oPlusFraction;
        double const hdo = s.hdoFraction + s.hdoPlusFraction;
        double const a = s.h3oPlusFraction, b = s.h2doPlusFraction, c = s.hd2oPlusFraction, d = s.d3oPlusFraction;
        double const freeH = 1 - s.hdFraction - 2 * s.h2Fraction - oh - 2 * h2o - hdo - 3 * a - 2 * b - c;
        double const freeD = 1 - s.hdFraction - 2 * s.d2Fraction - od - 2 * d2o - hdo - b - 2 * c - 3 * d;
        double const freeO = 1 - oh - od - h2o - hdo - d2o - a - b - c - d;
        ASSERT_GT(freeH, 0.);
        ASSERT_GT(freeD, 0.);
        EXPECT_GE(freeO, -1.e-14);
        double const r = freeD / freeH;
        EXPECT_NEAR(s.odPlusFraction / (s.ohPlusFraction * r * ref.od), 1., 2.e-5);
        EXPECT_NEAR(s.hdoPlusFraction / (s.h2oPlusFraction * r * ref.hdo), 1., 2.e-5);
        EXPECT_NEAR(s.d2oPlusFraction / (s.h2oPlusFraction * r * r * ref.d2o), 1., 2.e-5);
        EXPECT_NEAR(b / (a * r * ref.h2do), 1., 2.e-5);
        EXPECT_NEAR(c / (a * r * r * ref.hd2o), 1., 2.e-5);
        EXPECT_NEAR(d / (a * r * r * r * ref.d3o), 1., 2.e-5);
        double const eta = s.eta - ref.rho / 0.1;
        double const beta = PhysicalConstants::electronVolt<double>() / (PhysicalConstants::boltzmann<double>() * ref.t);
        double const hydrogen = (freeH + freeD) / (1 + 2 * std::exp(13.59844 * beta + eta));
        double const oxygen = freeO / (1 + 2.25 * std::exp(std::min(25., 13.61806 * beta + eta)));
        double const ions = s.ohPlusFraction + s.odPlusFraction + s.h2oPlusFraction + s.hdoPlusFraction +
            s.d2oPlusFraction + a + b + c + d;
        EXPECT_NEAR((hydrogen + oxygen + ions) / (3 * s.freeCharge), 1., 1.e-6);
        double const loss = s.h2Fraction + s.hdFraction + s.d2Fraction + oh + od +
            2 * (h2o + hdo + d2o) + 3 * (a + b + c + d);
        EXPECT_NEAR(h.abar / s.molecularWeight, 1 + s.freeCharge - loss / 3, 2.e-15);
    }
}

TEST_F(HelmholtzLocalSaha, HeavyIonLabelsAndCache) {
    select("OD+,HDO+,D2O+,H2DO+,HD2O+,D3O+");
    auto& h = globalOptions.hydro;
    h.sahaH2 = h.sahaDeuterium = h.sahaOxygenMolecules = true;
    h.sahaDeuteratedOxygen = h.sahaOxygenIons = true;
    h.useLocalSaha();
    auto const samples = stellar_eos::projectPlasma<double, 6>([](int i) {
        std::array<double, 6> values{};
        values[i] = 1;
        return values;
    });
    auto const original = stellar_eos::fromEnergy(1., 1., samples[4]);
    ASSERT_GT(original.pressure, 0.);
    EXPECT_EQ(original.hd2oPlusFraction, 0.);
    h.sahaDeuteratedOxygenIons = true;
    for (int i : {4, 0, 1, 2, 3, 5}) {
        auto const state = stellar_eos::fromEnergy(1., 1., samples[i]);
        bool const mixed = i == 1 || i == 3 || i == 4;
        ASSERT_GT(state.pressure, 0.);
        EXPECT_GT(state.odPlusFraction, 0.);
        EXPECT_GT(state.d2oPlusFraction, 0.);
        EXPECT_GT(state.d3oPlusFraction, 0.);
        EXPECT_EQ(state.hdoPlusFraction > 0., mixed);
        EXPECT_EQ(state.h2doPlusFraction > 0., mixed);
        EXPECT_EQ(state.hd2oPlusFraction > 0., mixed);
        EXPECT_EQ(state.h3oPlusFraction > 0., mixed);
    }
    h.sahaDeuteratedOxygenIons = false;
    EXPECT_EQ(stellar_eos::fromEnergy(1., 1., samples[4]).pressure, original.pressure);
}

TEST(HelmholtzSahaOxygen, FormylCompetition) {
    checkWaterCompetition(true, true, true);
}

void checkFormylAssociationAndCharge(bool isoformyl) {
    // One H, D, C and O each. Independent CO + proton/deuteron
    // dissociation constants in cm^-3, summing each oscillator level
    // directly with the CDMS constants and CODATA masses and units.
    auto h = mixture({{1. / 31, 1, 1}, {2. / 31, 2, 1}, {12. / 31, 12, 6}, {16. / 31, 16, 8}});
    h.sahaH2 = h.sahaDeuterium = h.sahaOxygenMolecules = h.sahaFormylIons = true;
    h.sahaIsoformylIons = isoformyl;
    struct Point {
        double t, rho, kh, kd;
    };
    helmholtz::Eos const eos;
    for (auto const& ref : {Point{2000, 1.e-9, 1.09825687e9, 1.00324456e9},
             {4000, 1.e-6, 3.58610641e16, 3.53821996e16}, {6000, 1.e-4, 9.16751977e18, 9.19236273e18}}) {
        SCOPED_TRACE(ref.t);
        SahaState s{};
        ASSERT_TRUE(evaluateSaha(eos.tableView(), h, ref.rho, ref.t, s));
        double const f = s.hcoPlusFraction + s.hocPlusFraction;
        double const g = s.dcoPlusFraction + s.docPlusFraction;
        EXPECT_EQ(s.hocPlusFraction > 0., isoformyl);
        EXPECT_EQ(s.docPlusFraction > 0., isoformyl);
        ASSERT_GT(f, 0.);
        ASSERT_GT(g, 0.);
        double const c = 1 - s.coFraction - f - g;
        double const o = c - s.ohFraction - s.h2oFraction;
        double const p = 1 - 2 * s.h2Fraction - s.hdFraction - s.ohFraction - 2 * s.h2oFraction - f;
        double const d = 1 - 2 * s.d2Fraction - s.hdFraction - g;
        double const offset = s.eta - ref.rho / 0.1;
        double const beta = PhysicalConstants::electronVolt<double>() / (PhysicalConstants::boltzmann<double>() * ref.t);
        double const ion = 1 / (1 + 2 * std::exp(offset + 13.59844 * beta));
        double const co = s.coFraction * ref.rho * PhysicalConstants::avogadro<double>() / 31;
        EXPECT_NEAR(co * p * ion / (s.hcoPlusFraction * ref.kh), 1., 4.e-5);
        EXPECT_NEAR(co * d * ion / (s.dcoPlusFraction * ref.kd), 1., 4.e-5);
        // Only the first C and O ionization stages matter here.
        double const ci = c / (1 + 1.5 * std::exp(std::min(200. / 6, offset + 11.2603 * beta)));
        double const oi = o / (1 + 2.25 * std::exp(std::min(25., offset + 13.61806 * beta)));
        EXPECT_NEAR(((p + d) * ion + ci + oi + f + g) / (4 * s.freeCharge), 1., 2.e-6);
        double const atomic = ((p + d) * ion + f + g) * 13.59844 + ci * 11.2603 + oi * 13.61806;
        EXPECT_NEAR(s.ionizationEnergy / (atomic * PhysicalConstants::electronVolt<double>() * PhysicalConstants::avogadro<double>() / 31), 1., 2.e-6);
        double const loss = s.h2Fraction + s.hdFraction + s.d2Fraction + s.coFraction + s.ohFraction +
            2 * (s.h2oFraction + f + g);
        EXPECT_NEAR(h.abar / s.molecularWeight, 1 + s.freeCharge - loss / 4, 2.e-15);
    }
    h.sahaOxygenMolecules = false;
    SahaState invalid{};
    EXPECT_FALSE(evaluateSaha(eos.tableView(), h, 1.e-6, 4000., invalid));
}

TEST(HelmholtzSahaOxygen, FormylAssociationAndCharge) {
    checkFormylAssociationAndCharge(false);
}

TEST(HelmholtzSahaOxygen, IsoformylCompetitionAndCharge) {
    checkWaterCompetition(true, true, true, true);
    checkFormylAssociationAndCharge(true);
}

TEST(HelmholtzSahaOxygen, IsoformylRatios) {
    auto h = mixture({{1. / 31, 1, 1}, {2. / 31, 2, 1}, {12. / 31, 12, 6}, {16. / 31, 16, 8}});
    h.sahaH2 = h.sahaDeuterium = h.sahaOxygenMolecules = h.sahaIsoformylIons = true;
    helmholtz::Eos const eos;
    SahaState s{};
    EXPECT_FALSE(evaluateSaha(eos.tableView(), h, 1.e-6, 4000., s));
    h.sahaFormylIons = true;
    // Independent level-by-level oscillator sums with the same rotor cutoff
    // and 0 K energies. Only T affects the ratio, even with competing ions.
    struct Ratio {
        double t, hoc, doc;
    };
    for (bool others : {false, true}) {
        h.sahaDeuteratedOxygen = h.sahaOxygenIons = h.sahaDeuteratedOxygenIons = others;
        for (double rho : {1.e-10, 1.e-4}) {
            for (auto const& r : {Ratio{2000, 6.0117851684333e-04, 5.5802920250165e-04},
                     {4000, 8.5831356420783e-02, 7.8592785028288e-02},
                     {6000, 4.4954107743483e-01, 4.0978803546369e-01},
                     {8250, 1.1019927687244e+00, 1.0030097451265e+00}}) {
                SCOPED_TRACE(r.t);
                ASSERT_TRUE(evaluateSaha(eos.tableView(), h, rho, r.t, s));
                ASSERT_GT(s.hcoPlusFraction, 0.);
                ASSERT_GT(s.dcoPlusFraction, 0.);
                EXPECT_NEAR(s.hocPlusFraction / s.hcoPlusFraction, r.hoc, 1.e-11 * r.hoc);
                EXPECT_NEAR(s.docPlusFraction / s.dcoPlusFraction, r.doc, 1.e-11 * r.doc);
            }
        }
    }
}

void checkFormylResponse(bool isoformyl) {
    for (auto h : {mixture({{1. / 29, 1, 1}, {12. / 29, 12, 6}, {16. / 29, 16, 8}}),
             mixture({{2. / 30, 2, 1}, {12. / 30, 12, 6}, {16. / 30, 16, 8}}),
             mixture({{0.1, 1, 1}, {0.1, 2, 1}, {0.2, 4, 2}, {0.1, 7, 3},
                 {0.15, 12, 6}, {0.35, 16, 8}})}) {
        h.sahaH2 = h.sahaDeuterium = h.sahaOxygenMolecules = h.sahaFormylIons = true;
        h.sahaIsoformylIons = isoformyl;
        checkMolecularResponse(h);
        h.sahaHydrogenIons = h.sahaDeuteriumIons = h.sahaHeliumHydrides = h.sahaLithiumHydrides = true;
        h.sahaDeuteratedOxygen = h.sahaOxygenIons = h.sahaDeuteratedOxygenIons = true;
        checkMolecularResponse(h);
    }
}

TEST(HelmholtzSahaOxygen, FormylResponseAndInversion) {
    checkFormylResponse(false);
}

TEST(HelmholtzSahaOxygen, IsoformylResponseAndInversion) {
    checkFormylResponse(true);
}

TEST_F(HelmholtzLocalSaha, FormylLabelsAndCache) {
    select("HCO+,DCO+,HDO,H,CO,{{0.2,H},{0.3,D},{0.5,C}}");
    auto& h = globalOptions.hydro;
    h.sahaH2 = h.sahaDeuterium = h.sahaOxygenMolecules = true;
    h.useLocalSaha();
    auto const samples = stellar_eos::projectPlasma<double, 6>([](int i) {
        std::array<double, 6> values{};
        values[i] = 1;
        return values;
    });
    for (int i = 0; i < 6; ++i) {
        h.sahaFormylIons = false;
        auto const base = stellar_eos::fromEnergy(1., 1., samples[i]);
        ASSERT_GT(base.pressure, 0.);
        EXPECT_EQ(base.hcoPlusFraction + base.dcoPlusFraction, 0.);
        h.sahaFormylIons = true;
        auto const state = stellar_eos::fromEnergy(1., 1., samples[i]);
        ASSERT_GT(state.pressure, 0.);
        EXPECT_EQ(state.hcoPlusFraction > 0., i == 0);
        EXPECT_EQ(state.dcoPlusFraction > 0., i == 1);
        if (i > 1)
            EXPECT_EQ(state.pressure, base.pressure);
    }
}

TEST_F(HelmholtzLocalSaha, IsoformylLabelsAndCache) {
    select("HOC+,DOC+,HDO,CO,{{0.2,H},{0.3,D},{0.5,C}},HCO+");
    auto& h = globalOptions.hydro;
    h.sahaH2 = h.sahaDeuterium = h.sahaOxygenMolecules = h.sahaFormylIons = true;
    h.useLocalSaha();
    auto const samples = stellar_eos::projectPlasma<double, 6>([](int i) {
        std::array<double, 6> values{};
        values[i] = 1;
        return values;
    });
    for (int i = 0; i < 6; ++i) {
        auto const base = stellar_eos::fromEnergy(1., 1., samples[i]);
        ASSERT_GT(base.pressure, 0.);
        EXPECT_EQ(base.hocPlusFraction + base.docPlusFraction, 0.);
        h.sahaIsoformylIons = true;
        auto const state = stellar_eos::fromEnergy(1., 1., samples[i]);
        ASSERT_GT(state.pressure, 0.);
        EXPECT_EQ(state.hocPlusFraction > 0., i == 0 || i == 5);
        EXPECT_EQ(state.docPlusFraction > 0., i == 1);
        if (i >= 2 && i <= 4)
            EXPECT_EQ(state.pressure, base.pressure);
        h.sahaIsoformylIons = false;
        auto const restored = stellar_eos::fromEnergy(1., 1., samples[i]);
        EXPECT_EQ(restored.pressure, base.pressure);
        EXPECT_EQ(restored.hocPlusFraction + restored.docPlusFraction, 0.);
    }
}
