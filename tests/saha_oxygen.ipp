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
            double const r = ratio * std::exp(-offset - 1.602e-12 * threshold / (1.380658e-16 * ref.t));
            return r / (1 + r);
        };
        // Higher ionization stages are negligible at these state points.
        double const p = ion(0.5, 13.59844), ci = ion(6. / 9, 11.2603), oi = ion(4. / 9, 13.61806);
        double const n = ref.rho * 6.02214076e23 / 48;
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
    EXPECT_NEAR(s.energy.value / (8.31446e7 * 1000 / 28), (21690 + 8671) / 8314.46 - 1, 0.002);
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
