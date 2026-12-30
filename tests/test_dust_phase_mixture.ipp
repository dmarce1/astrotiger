namespace {

auto mixtureLaw() {
    constexpr std::array sizes{dust::Grain{.0625, 1.}, dust::Grain{.25, 1.}};
    return dust::ThermalModel(sizes, std::array{1.5, 1.5},
        std::array{std::numeric_limits<double>::infinity()},
        std::array{dust::Optics{}, dust::Optics{}});
}

// Equal-volume gas and dust cells. Account for each vapor offset once.
auto mixtureBudget(dust::MixtureSystem const &s, dust::PhaseMixture const &mix) {
    std::array<long double, 8> total{};
    auto add = [&](auto const &u) {
        total[0] += u.rho;
        total[4] += u.thermal;
        for (int d = 0; d < 3; ++d) {
            long double const p = u.momentum[d];
            total[5 + d] += p;
            if (u.rho) total[4] += .5L * p * p / u.rho;
        }
    };
    add(s.gas[0]);
    total[1] = s.gas[0].rho;
    for (std::size_t m = 0; m < 2; ++m) {
        total[1] -= s.vapor[m];
        total[2 + m] = s.vapor[m];
        total[4] += s.vapor[m] * mix.materials[m].latentHeat;
        EXPECT_GE(s.vapor[m], 0.);
    }
    for (std::size_t k = 0; k < s.dust.size(); ++k) {
        add(s.dust[k]);
        double mass = s.core[k];
        for (std::size_t m = 0; m < 2; ++m) {
            double const x = s.solid[2 * k + m];
            EXPECT_GE(x, 0.);
            total[2 + m] += x;
            mass += x;
        }
        EXPECT_NEAR(s.dust[k].rho, mass, 2.e-13);
        EXPECT_GE(s.number[k], 0.);
    }
    return total;
}

void checkMixtureBudget(auto const &initial, auto const &result) {
    for (std::size_t i = 0; i < initial.size(); ++i)
        EXPECT_NEAR(initial[i], result[i], 3.e-11) << i;
}

TEST(DustMixture, ColdGrainAcquiresSecondMantleWhileHotGrainEvaporates) {
    auto const law = mixtureLaw();
    dust::PhaseMixture mix;
    mix.materials.resize(2);
    mix.drag = mix.rebin = false;
    mix.materials[0].referencePressure = .1;
    auto &coat = mix.materials[1];
    coat.referencePressure = .08;
    coat.density = 2.;
    coat.latentHeat = .3;
    dust::MixtureSystem s(law, mix, 2. / 3.);
    s.gas = {{1., {.05, -.03, .02}, 1.5}};
    s.vapor = {.1, .12};
    s.dust = {{.125, {-.01, .02, 0.}, .09375}, {.125, {.01, 0., -.01}, .375}};
    s.core = {0., 0.};
    s.solid = {.125, 0., .0625, .0625};
    double const c = 3. / (4. * std::numbers::pi);
    s.number = {c * .125 / std::pow(.0625, 3), c * .09375 / std::pow(.25, 3)};
    s.gasLinks = {{0, 0, 1., 1.}};
    auto const before = mixtureBudget(s, mix);
    auto const number = s.number;
    s.solve(.001);
    checkMixtureBudget(before, mixtureBudget(s, mix));
    EXPECT_GT(s.solid[0], .125);
    EXPECT_GT(s.solid[1], 0.);
    EXPECT_LT(s.solid[2], .0625);
    EXPECT_LT(s.solid[3], .0625);
    for (std::size_t k = 0; k < 2; ++k) {
        EXPECT_NEAR(s.number[k], number[k], 1.e-11);
        double const volume = s.solid[2 * k] + .5 * s.solid[2 * k + 1];
        EXPECT_NEAR(s.radius(k), std::cbrt(c * volume / number[k]), 2.e-12);
    }
}

TEST(DustMixture, DustFreeNucleationUsesAcceptedGasStateAndPreservesNumberOnRemap) {
    auto const law = mixtureLaw();
    for (double pressure : {.05, .4}) {
        dust::PhaseMixture mix;
        mix.materials.resize(2);
        mix.drag = false;
        mix.rebin = true;
        auto &m = mix.materials[0];
        m.nucleation = 1.;
        m.surfaceTension = .05;
        m.moleculeMass = .001;
        m.latentHeat = .03;
        m.referencePressure = pressure;
        mix.materials[1].sticking = 0.;
        dust::MixtureSystem s(law, mix, 2. / 3.);
        s.gas = {{1., {.1, -.05, .02}, 1.5}};
        s.vapor = {.2, .1};
        s.dust.resize(2);
        s.core = s.number = {0., 0.};
        s.solid.resize(4);
        s.gasLinks = {{0, 0, 1., 1.}};
        auto const before = mixtureBudget(s, mix);
        double constexpr dt = .005;
        s.solve(dt);
        checkMixtureBudget(before, mixtureBudget(s, mix));
        EXPECT_NEAR(s.vapor[1], .1, 1.e-13);
        double const count = std::accumulate(s.number.begin(), s.number.end(), 0.);
        if (pressure > .2) {
            EXPECT_EQ(count, 0.);
            EXPECT_EQ(s.dust[0].rho + s.dust[1].rho, 0.);
            continue;
        }
        double const t = s.gas[0].thermal / (1.5 * s.gas[0].rho);
        double const lnS = std::log(s.vapor[0] * t / pressure) - 4. * (1. - 1. / t);
        ASSERT_GT(lnS, 0.);
        double const kt = m.moleculeMass * t, sigma = m.surfaceTension;
        double const v = m.moleculeMass / m.density, pi = std::numbers::pi;
        double const barrier = 16 * pi * std::pow(sigma, 3) * v * v /
            (3 * std::pow(kt, 3) * lnS * lnS);
        double const rate = v * std::sqrt(2 * sigma / (pi * m.moleculeMass)) *
            std::pow(s.vapor[0] / m.moleculeMass, 2) * std::exp(-barrier);
        EXPECT_NEAR(count, dt * rate, 2.e-10);
        EXPECT_GT(count, 0.);
        EXPECT_LT(s.vapor[0], .2);
    }
}


TEST(DustMixture, RedistributionPreservesCompositionNumberAndKineticEnergy) {
    auto const law = mixtureLaw();
    dust::PhaseMixture mix;
    mix.materials.resize(2);
    mix.drag = false;
    mix.materials[1].density = 2.;
    for (auto &a : mix.materials) a.sticking = 0.;
    dust::MixtureSystem s(law, mix, 2. / 3.);
    s.gas = {{1., {}, 1.5}};
    s.gasLinks = {{0, 0, 1., 1.}};
    s.vapor = {0., 0.};
    s.dust = {{.125, {.0625, 0., 0.}, .125}, {.125, {-.0625, 0., 0.}, .125}};
    s.core = {.0625, 0.};
    s.solid = {.0625, 0., 0., .125};
    // Both cohorts at radius 1/8 between the two pivots.
    double const scale = 384. / std::numbers::pi;
    s.number = {.125 * scale, .0625 * scale};
    auto const before = mixtureBudget(s, mix);
    s.solve(.01);
    checkMixtureBudget(before, mixtureBudget(s, mix));
    EXPECT_NEAR(s.radius(0), .0625, 1.e-14);
    EXPECT_NEAR(s.radius(1), .25, 1.e-14);
    EXPECT_NEAR(s.number[0] + s.number[1], .1875 * scale, 1.e-12);
    EXPECT_NEAR(s.number[1], .1875 * scale / 9, 1.e-12);
    EXPECT_NEAR(s.core[0] + s.core[1], .0625, 1.e-14);
    EXPECT_NEAR(s.dust[0].thermal + s.dust[1].thermal, .28125, 1.e-13);
    EXPECT_GT(s.solid[1], 0.);
    EXPECT_GT(s.solid[2], 0.);
    s.solve(.01);
    checkMixtureBudget(before, mixtureBudget(s, mix));
}

TEST(DustMixture, ExhaustionStopsAtTheRefractoryCore) {
    auto const law = mixtureLaw();
    dust::PhaseMixture mix;
    mix.materials.resize(2);
    mix.drag = false;
    dust::MixtureSystem s(law, mix, 2. / 3.);
    s.gas = {{1., {}, 1.5}};
    s.gasLinks = {{0, 0, 1., 1.}};
    s.vapor = {0., 0.};
    s.dust = {{.125, {}, .75}, {.125, {}, .75}};
    s.core = {.025, 0.};
    s.solid = {.05, .05, .0625, .0625};
    s.number = {10., 2.};
    auto const before = mixtureBudget(s, mix);
    s.solve(.5);
    checkMixtureBudget(before, mixtureBudget(s, mix));
    EXPECT_NEAR(s.vapor[0], .1125, 1.e-11);
    EXPECT_NEAR(s.vapor[1], .1125, 1.e-11);
    EXPECT_NEAR(s.number[0] + s.number[1], 10., 1.e-11);
    for (auto x : s.solid) EXPECT_EQ(x, 0.);
}

TEST(DustMixture, RejectsBrokenCompositionBeforeModifyingGas) {
    auto const law = mixtureLaw();
    dust::PhaseMixture mix;
    EXPECT_THROW(dust::MixtureSystem(law, mix, 2. / 3.), std::invalid_argument);
    mix.materials.resize(3);
    dust::MixtureSystem s(law, mix, 2. / 3.);
    s.gas = {{1., {}, 1.5}};
    s.gasLinks = {{0, 0, 1., 1.}};
    s.vapor = {.1, .2, .02};
    s.dust = {{.1, {}, .1}, {}};
    s.core = {0., 0.};
    s.solid = {.02, .05, .04, 0., 0., 0.};
    s.number = {10., 0.};
    EXPECT_THROW(s.solve(.1), std::invalid_argument);
    EXPECT_EQ(s.vapor[1], .2);
    EXPECT_EQ(s.dust[0].rho, .1);
    s.solid[2] = .03;
    s.vapor[2] = .99;
    EXPECT_THROW(s.solve(.1), std::invalid_argument);
}

TEST(DustMixture, IndependentMeshesAndRuntimeVaporMapping) {
    using Gas = amr::Hydro3D;
    for (auto widths : {std::array{4, 6, 2}, std::array{6, 2, 4}, std::array{2, 4, 6}}) {
        auto const [ng, nd, nr] = widths;
        Gas gas(ng, 0, amr::LayoutMode::patch, 2);
        gas.initialize([](auto const &) {
            Gas::State u;
            u.setDensity(1.);
            u.setMomentum({0., 0., 0.});
            u.setEnergy(1.5);
            u.setTau(Gas::State::entropyTracer(1.5));
            return u;
        });
        gas.initializeSpecies(4, [](auto const &, std::span<double> f) {
            f[0] = .625;
            f[1] = .125;
            f[2] = .0625;
            f[3] = .1875;
        });
        dust::Mesh mesh(nd, 2);
        std::array bands{amr::M1Mesh(nr, 0, amr::LayoutMode::patch, 2),
            amr::M1Mesh(nr, 0, amr::LayoutMode::patch, 2)};
        for (auto &band : bands)
            band.initialize([](auto const &) { return RadiationState<double>({.04, 0., 0., .5}); });
        constexpr std::array sizes{dust::Grain{.0625, 1.}, dust::Grain{.25, 1.}};
        dust::ThermalModel law(sizes, std::array{1.5, 1.5},
            std::array{1., std::numeric_limits<double>::infinity()},
            std::vector(4, dust::Optics{.25, .1, .75}));
        dust::PhaseMixture mix;
        mix.materials.resize(3);
        for (auto &a : mix.materials) {
            a.latentHeat = .05;
            a.referencePressure = .01;
        }
        mix.materials[0].nucleation = 1.;
        mix.materials[0].moleculeMass = .001;
        mix.materials[0].surfaceTension = .05;
        mix.materials[1].density = 2.;
        mix.materials[1].heat = dust::HeatCapacity(std::array{0., 2.}, std::array{1., 2.});
        mix.materials[2].sticking = 0.;
        mix.accommodation = .1;
        EXPECT_THROW((dust::MixtureHydro(gas, mesh, bands, law, mix, std::array{1, 1, 2})),
            std::invalid_argument);
        dust::MixtureHydro driver(gas, mesh, bands, law, mix, std::array{3, 1, 2});
        auto const dt = driver.advance(0., .002);
        EXPECT_GT(dt, 0.);
        EXPECT_GT(driver.number()[0], 0.);
        EXPECT_GT(driver.solid()[0], 0.);
        EXPECT_GT(driver.solid()[1], 0.);
        EXPECT_EQ(driver.solid()[2], 0.);
        EXPECT_GT(driver.temperature(0, 0), 0.);
        EXPECT_GT(driver.radius(0, 0), 0.);
        auto const total = gas.totals();
        long double mass = total[3], energy = total[4], momentum = total[0];
        std::array<long double, 4> species{};
        for (std::size_t p = 0; p < gas.size(); ++p) {
            auto const &f = gas.speciesField(p);
            for (std::size_t i = 0; i < f.cells; ++i)
                for (int j = 0; j < 4; ++j)
                    species[j] += f.density[j * f.cells + i] / (ng * ng * ng);
        }
        energy += .05 * (species[1] + species[2] + species[3]);
        for (auto &band : bands)
            for (std::size_t p = 0; p < band.size(); ++p)
                for (auto const &u : band.state(p)) {
                    energy += u[3] / (nr * nr * nr);
                    momentum += u[0] / (nr * nr * nr * law.c());
                }
        for (std::size_t i = 0; i < mesh.size(); ++i) {
            for (std::size_t k = 0; k < 2; ++k) {
                auto const &u = mesh(i, k);
                if (!u.rho) continue;
                mass += u.rho / mesh.size();
                momentum += u.momentum[0] / mesh.size();
                energy += (u.thermal + .5 * u.momentum[0] * u.momentum[0] / u.rho) / mesh.size();
                auto const j = 3 * (2 * i + k);
                species[3] += driver.solid()[j] / mesh.size();
                species[1] += driver.solid()[j + 1] / mesh.size();
            }
        }
        EXPECT_NEAR(mass, 1., 2.e-12);
        EXPECT_NEAR(energy, 2.5 + .05 * .375, 2.e-12);
        EXPECT_NEAR(momentum, .08 / law.c(), 2.e-12);
        EXPECT_NEAR(species[0], .625, 2.e-12);
        EXPECT_NEAR(species[1], .125, 2.e-12);
        EXPECT_NEAR(species[2], .0625, 2.e-12);
        EXPECT_NEAR(species[3], .1875, 2.e-12);
        bands[0].state(0)[0][3] += 1.;
        driver.exchange(.002);
        EXPECT_GT(driver.temperature(0, 0), driver.temperature(mesh.size() - 1, 0));
        auto const first = driver.number()[0];
        bands[1].state(bands[1].size() - 1).back()[3] = -1.;
        EXPECT_THROW(driver.exchange(.01), std::exception);
        EXPECT_EQ(driver.number()[0], first);
    }
}

TEST(DustMixture, AdvectsCompositionWithTheGrainDonorWithoutRadiation) {
    using Gas = amr::Hydro3D;
    Gas gas(4, 0, amr::LayoutMode::patch, 2);
    gas.initialize([](auto const &) {
        Gas::State u;
        u.setDensity(1.);
        u.setMomentum({0., 0., 0.});
        u.setEnergy(1.5);
        u.setTau(Gas::State::entropyTracer(1.5));
        return u;
    });
    gas.initializeSpecies(3, [](auto const &, std::span<double> f) {
        f[0] = .75;
        f[1] = f[2] = .125;
    });
    dust::Mesh mesh(2, 2);
    mesh(0, 1) = {1., {.25, 0., 0.}, 1.5};
    dust::PhaseMixture mix;
    mix.materials.resize(2);
    mix.drag = mix.rebin = false;
    for (auto &a : mix.materials) a.sticking = 0.;
    dust::MixtureHydro driver(gas, mesh, std::span<amr::M1Mesh>{}, mixtureLaw(), mix, std::array{1, 2});
    driver.core()[1] = .25;
    driver.solid()[2] = .25;
    driver.solid()[3] = .5;
    auto const n = driver.number()[1];
    auto const dt = driver.advance(0., .01);
    auto const j = 2 * mesh.index({1, 0, 0}) + 1;
    EXPECT_NEAR(driver.core()[j], .125 * dt, 1.e-14);
    EXPECT_NEAR(driver.solid()[2 * j], .125 * dt, 1.e-14);
    EXPECT_NEAR(driver.solid()[2 * j + 1], .25 * dt, 1.e-14);
    EXPECT_NEAR(driver.number()[j], .5 * n * dt, 1.e-14);
    EXPECT_NEAR(driver.number()[j] + driver.number()[1], n, 1.e-14);
}

TEST(DustMixture, GrowthAndShrinkMoveNumberInOppositeDirections) {
    auto const law = mixtureLaw();
    dust::PhaseMixture mix;
    mix.materials.resize(2);
    mix.drag = false;
    mix.materials[0].referencePressure = .125;
    mix.materials[1].sticking = 0.;
    dust::MixtureSystem s(law, mix, 2. / 3.);
    s.gas = {{1., {}, 1.5}};
    s.vapor = {.125, 0.};
    s.dust = {{.125, {}, .09375}, {.125, {}, .375}};
    s.solid = {.125, 0., .125, 0.};
    s.core = {0., 0.};
    s.number = {384. / std::numbers::pi, 6. / std::numbers::pi};
    s.gasLinks = {{0, 0, 1., 1.}};
    for (int k = 0; k < 2; ++k) {
        auto trial = s;
        trial.dust[1 - k] = {};
        trial.solid[2 * (1 - k)] = trial.number[1 - k] = 0.;
        auto const before = mixtureBudget(trial, mix);
        trial.solve(.001);
        checkMixtureBudget(before, mixtureBudget(trial, mix));
        EXPECT_GT(trial.number[1 - k], 0.);
        EXPECT_NEAR(trial.number[0] + trial.number[1], s.number[k], 1.e-12);
    }
}

}    // namespace
