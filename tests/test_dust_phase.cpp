#include <array>
#include <cmath>
#include <cstddef>
#include <exception>
#include <limits>
#include <numbers>
#include <numeric>
#include <span>
#include <stdexcept>
#include <vector>

#include <gtest/gtest.h>

#include "dust_phase_hydro.hpp"

namespace {

constexpr double gm = 2. / 3.;
constexpr auto inf = std::numeric_limits<double>::infinity();
constexpr std::array grains{dust::Grain{.25, 1.}, dust::Grain{.5, 1.}};
using Light = RadiationState<double>;

dust::ThermalModel phaseLaw() {
    return {grains, std::array{1.5, 1.5}, std::array{inf}, std::array{dust::Optics{}, dust::Optics{}}};
}

// Each gas cell covers the same fraction of one dust cell.
auto totals(dust::PhaseSystem const &s, double latent, double ratio = 1.) {
    std::array<long double, 6> sum{};
    auto add = [&](auto const &u, double volume, double vapor) {
        sum[0] += volume * u.rho;
        sum[1] += volume * vapor;
        sum[2] += volume * (u.thermal + latent * vapor);
        for (int d = 0; d < 3; ++d) {
            long double const p = u.momentum[d];
            sum[3 + d] += volume * p;
            if (u.rho) sum[2] += .5L * volume * p * p / u.rho;
        }
    };
    for (auto const &g : s.gas) add(g, 1. / s.gas.size(), g.vapor);
    for (auto const &u : s.dust) {
        add(u, 1., 0.);
        sum[1] += u.rho;
    }
    for (auto const &l : s.light) {
        sum[2] += ratio * l[3];
        for (int a = 0; a < 3; ++a) sum[3 + a] += ratio * l[a] / getCodeConstants().c;
    }
    return sum;
}

void conserved(auto const &before, auto const &after) {
    for (std::size_t i = 0; i < before.size(); ++i)
        EXPECT_NEAR(before[i], after[i], 3.e-11) << i;
}

TEST(DustPhase, HotAndColdGrainsUseFinalTemperaturesAndVapor) {
    auto const law = phaseLaw();
    dust::PhaseMaterial m;
    m.drag = false;
    m.referencePressure = .2;
    m.sticking = .6;
    m.gasConstant = .8;
    m.vaporConstant = 1.2;
    dust::PhaseSystem s(law, m, gm);
    s.gas = {{1., .2, {.12, -.04, .03}, 1.32}, {1.2, .3, {-.1, .08, .01}, 1.62}};
    s.dust = {{.2, {.03, -.02, .04}, .15}, {.1, {-.01, .03, -.02}, .3}};
    s.seeds = {.2, .1};
    s.gasLinks = {{0, 0, .5, 1.}, {0, 1, .5, 1.}};
    auto const before = totals(s, m.latentHeat);
    double constexpr dt = .09;
    s.solve(dt);
    conserved(before, totals(s, m.latentHeat));
    EXPECT_GT(s.dust[0].rho, .2);
    EXPECT_LT(s.dust[1].rho, .1);
    double incoming = 0.;
    for (auto const &g : s.gas) {
        ASSERT_GE(g.vapor, 0.);
        double const tg = gm * g.thermal /
            ((g.rho - g.vapor) * m.gasConstant + g.vapor * m.vaporConstant);
        incoming += .5 * g.vapor * m.vaporConstant * std::sqrt(tg);
    }
    for (std::size_t k = 0; k < grains.size(); ++k) {
        auto const &u = s.dust[k];
        ASSERT_GT(u.rho, 0.);
        double const t = u.thermal / (1.5 * u.rho);
        double const sat = m.referencePressure *
            std::exp(m.activationTemperature * (1. / m.referenceTemperature - 1. / t));
        double const dr = dt * m.sticking * (incoming - sat / std::sqrt(t)) /
            (grains[k].materialDensity * std::sqrt(2. * std::numbers::pi * m.vaporConstant));
        EXPECT_NEAR(s.radius(k) - grains[k].radius, dr, 2.e-11);
    }
}

TEST(DustPhase, CoresSurviveAndRegrowWhileBareGrainsDisappear) {
    auto const law = phaseLaw();
    dust::PhaseMaterial m;
    m.drag = false;
    m.core = {.5, 0.};
    dust::PhaseSystem s(law, m, gm);
    s.gas = {{1., 0., {}, 1.5}};
    s.dust = {{.2, {}, .9}, {.1, {}, .45}};
    s.seeds = {.2, .1};
    s.gasLinks = {{0, 0, 1., 1.}};
    auto const before = totals(s, m.latentHeat);
    s.solve(1.);
    conserved(before, totals(s, m.latentHeat));
    EXPECT_NEAR(s.dust[0].rho, .025, 2.e-13);
    EXPECT_EQ(s.seeds[0], .2);
    EXPECT_EQ(s.dust[1].rho, 0.);
    EXPECT_EQ(s.dust[1].thermal, 0.);
    EXPECT_EQ(s.seeds[1], 0.);
    EXPECT_NEAR(s.gas[0].vapor, .275, 2.e-12);
    s.dust[0].thermal = .75 * s.dust[0].rho;
    auto const cooled = totals(s, m.latentHeat);
    s.solve(.01);
    conserved(cooled, totals(s, m.latentHeat));
    EXPECT_GT(s.dust[0].rho, .025);
    EXPECT_EQ(s.dust[1].rho, 0.);
    EXPECT_EQ(s.seeds[1], 0.);
}

TEST(DustPhase, SublimationIntoTraceVapor) {
    auto const law = phaseLaw();
    dust::PhaseMaterial m;
    dust::PhaseSystem s(law, m, gm);
    s.gas = {{1., 1.e-22, {}, 1.5}};
    s.dust = {{.2, {}, .9}, {.1, {}, .45}};
    s.seeds = {.2, .1};
    s.gasLinks = {{0, 0, 1., 1.}};
    auto const before = totals(s, m.latentHeat);
    s.solve(1.);
    conserved(before, totals(s, m.latentHeat));
    EXPECT_NEAR(s.gas[0].vapor, .3, 2.e-12);
    EXPECT_EQ(s.seeds[0], 0.);
    EXPECT_EQ(s.seeds[1], 0.);
}

TEST(DustPhase, StiffCondensationSharesOneFiniteReservoir) {
    auto const law = phaseLaw();
    dust::PhaseMaterial m;
    m.drag = false;
    m.latentHeat = .1;
    m.referencePressure = 1.e-5;
    dust::PhaseSystem s(law, m, gm);
    s.gas = {{1., .1, {}, 1.5}};
    s.dust = {{.3, {}, .45}, {.1, {}, .15}};
    s.seeds = {.3, .1};
    s.gasLinks = {{0, 0, 1., 1.}};
    auto const before = totals(s, m.latentHeat);
    s.solve(100.);
    conserved(before, totals(s, m.latentHeat));
    EXPECT_GT(s.dust[0].rho, .3);
    EXPECT_GT(s.dust[1].rho, .1);
    EXPECT_GE(s.gas[0].vapor, 0.);
    EXPECT_LT(s.gas[0].vapor, .002);
    EXPECT_NEAR(s.gas[0].rho - s.gas[0].vapor, .9, 2.e-12);
    auto const accepted = totals(s, m.latentHeat);
    EXPECT_THROW(s.solve(-1.), std::invalid_argument);
    EXPECT_EQ(totals(s, m.latentHeat), accepted);
}

TEST(DustPhase, SaturationAndInvalidData) {
    auto const law = phaseLaw();
    dust::PhaseMaterial m;
    m.referencePressure = .125;
    m.core = {.25};
    EXPECT_THROW(dust::PhaseSystem(law, m, gm), std::invalid_argument);
    m.core.clear();
    dust::PhaseSystem s(law, m, gm);
    s.gas = {{1., .125, {}, 1.5}};
    s.dust = {{.5, {}, .75}, {.25, {}, .375}};
    s.seeds = {.5, .25};
    s.gasLinks = {{0, 0, 1., 1.}};
    s.solve(2.);
    EXPECT_NEAR(s.radius(0), .25, 1.e-14);
    EXPECT_NEAR(s.gas[0].vapor, .125, 1.e-14);
    s.seeds.back() = 0;
    EXPECT_THROW(s.solve(1.), std::invalid_argument);
    s.seeds.back() = .25;
    s.gasLinks[0].partnerFraction = .75;
    EXPECT_THROW(s.solve(1.), std::invalid_argument);
}

TEST(DustPhase, RadiationAndPhaseUseTheSameNewRadiusAndTemperature) {
    std::array<dust::MaterialTable, 2> tables;
    for (std::size_t k = 0; k < 2; ++k)
        tables[k] = dust::MaterialTable::sample(std::array{0., 4.}, 2,
            [](double t) { return 1. + t; }, [k](double t, std::size_t g) {
                return dust::Optics{0., 0., .5 + .25 * k + .25 * g + .2 * t};
            });
    dust::ThermalModel const law(grains, std::array{1., inf}, tables, 2.);
    dust::PhaseMaterial m;
    m.referencePressure = .1;
    m.interpolateRadii = true;
    m.accommodation = .25;
    dust::PhaseSystem s(law, m, gm);
    s.gas = {{1., .1, {.01, .02, 0.}, 1.5}};
    s.dust = {{.25, {}, .375}, {}};
    s.seeds = {.25, 0.};
    s.gasLinks = {{0, 0, 1., 1.}};
    s.light = {Light({.25, 0., 0., 1.}), Light({-.1, .2, 0., .5})};
    s.lightLinks = {{0, 0, 1., 1.}};
    auto const initial = s.light;
    auto const before = totals(s, m.latentHeat, law.ratio());
    double const dt = .2 / law.c();
    s.solve(dt);
    conserved(before, totals(s, m.latentHeat, law.ratio()));
    double const a = s.radius(0);
    EXPECT_LT(a, .25);
    auto const t = law.temperature(s.dust[0], 0);
    EXPECT_GT(t, 1.);
    double const tg = gm * s.gas[0].thermal / s.gas[0].rho;
    EXPECT_NEAR(a - .25, dt * (s.gas[0].vapor * std::sqrt(tg) -
        .1 * std::exp(4. * (1. - 1. / t)) / std::sqrt(t)) / std::sqrt(2. * std::numbers::pi), 2.e-13);
    for (int g = 0; g < 2; ++g) {
        double const chi = .75 * s.dust[0].rho / a * (.5 + .25 * g + .2 * t);
        double const depth = law.c() * dt * chi / law.ratio();
        double const b = law.aR() * std::pow(t, 4) *
            radiation::planckBand(g ? 1. / t : 0., g ? inf : 1. / t).fraction;
        EXPECT_NEAR(initial[g][3] - s.light[g][3], depth * (s.light[g][3] - b), 2.e-13);
        for (int q = 0; q < 3; ++q)
            EXPECT_NEAR(initial[g][q], (1 + depth) * s.light[g][q], 2.e-13);
    }
}

TEST(DustPhase, EachLightCellReceivesEmissionAtTheConvergedTemperature) {
    // Choose units so a_R T0^4 = 1 without changing global constants.
    // With no drag, sticking or flux, each light balance is scalar.
    auto const t0 = std::pow(1. / getCodeConstants().aR, .25);
    auto const cv = 1. / t0;
    constexpr double rho = .25, radius = .25;
    constexpr std::array q{.5, .8};
    dust::ThermalModel const law(std::array{dust::Grain{radius, 1.}}, std::array{cv},
        std::array{3. * t0, inf},
        std::array{dust::Optics{0., 0., q[0]}, dust::Optics{0., 0., q[1]}});
    auto const check = [&](auto &s) {
        s.dust = {{rho, {}, rho}};
        s.gasLinks = {{0, 0, 1., 1.}};
        s.lightLinks = {{0, 0, .25, 1.}, {0, 1, .75, 1.}};
        s.light = {Light({0., 0., 0., .08}), Light({0., 0., 0., .02}),
            Light({0., 0., 0., .03}), Light({0., 0., 0., .09})};
        auto const old = s.light;
        double const dt = .2 / law.c();
        s.solve(dt);
        auto const t = s.dust[0].thermal / (rho * cv);
        EXPECT_LT(t, .99 * t0);
        double balance = s.dust[0].thermal - rho;
        for (std::size_t j = 0; j < old.size(); ++j) {
            auto const g = j % 2;
            double const depth = dt * law.c() * .75 * rho * q[g] / radius;
            double const b = law.aR() * std::pow(t, 4) *
                radiation::planckBand(g ? law.upper(0) / t : 0., law.upper(g) / t).fraction;
            EXPECT_NEAR(s.light[j][3], (old[j][3] + depth * b) / (1. + depth), 2.e-13);
            balance += s.lightLinks[j / 2].dustFraction * (s.light[j][3] - old[j][3]);
        }
        EXPECT_NEAR(balance, 0., 2.e-13);
    };

    dust::PhaseMaterial material;
    material.drag = false;
    material.sticking = 0.;
    material.gasConstant = material.vaporConstant = cv;
    dust::PhaseSystem single(law, material, gm);
    single.gas = {{1., .1, {}, 1.5}};
    single.seeds = {rho};
    check(single);

    dust::PhaseMixture mix;
    mix.drag = mix.rebin = false;
    mix.gasConstant = cv;
    auto &m = mix.materials.emplace_back();
    m.sticking = 0.;
    m.heat = dust::HeatCapacity(cv);
    m.vaporConstant = cv;
    dust::MixtureSystem mixed(law, mix, gm);
    mixed.gas = {{1., {}, 1.5}};
    mixed.vapor = {.1};
    mixed.solid = {rho};
    mixed.core = {0.};
    mixed.number = {3. * rho / (4. * std::numbers::pi * std::pow(radius, 3))};
    check(mixed);
}

TEST(DustPhase, ColdGrowthInterpolatesOpticalAreaBetweenSizes) {
    dust::ThermalModel const law(grains, std::array{1.5, 1.5}, std::array{inf},
        std::array{dust::Optics{.2, 0., 0.}, dust::Optics{1., 0., 0.}});
    dust::PhaseMaterial m;
    m.interpolateRadii = true;
    m.drag = false;
    dust::PhaseSystem s(law, m, gm);
    s.gas = {{1., .25, {}, 1.5}};
    s.dust = {{.125, {}, 0.}, {}};
    s.seeds = {.125, 0.};
    s.gasLinks = {{0, 0, 1., 1.}};
    s.light = {Light({.125, 0., 0., 1.})};
    s.lightLinks = {{0, 0, 1., 1.}};
    auto const before = totals(s, m.latentHeat);
    double const dt = .1 / law.c();
    s.solve(dt);
    conserved(before, totals(s, m.latentHeat));
    double const a = s.radius(0);
    ASSERT_GT(a, .25);
    ASSERT_LT(a, .5);
    double const q = .2 + .8 * (a - .25) / .25;
    double const depth = dt * law.c() * .75 * s.dust[0].rho * q / a;
    EXPECT_NEAR(s.light[0][0] * (1 + depth), .125, 2.e-13);
    EXPECT_GT(s.dust[0].thermal, 0.);
}

TEST(DustPhase, NumberAdvectsWithItsOwnPopulation) {
    dust::Mesh mesh(2, 2);
    std::vector<double> seeds(mesh.size() * mesh.bins());
    mesh(0, 1) = {2., {.5, 0., 0.}, 3.};
    seeds[1] = .25;
    mesh.transport(.5, seeds);
    auto const j = mesh.index({1, 0, 0});
    EXPECT_EQ(mesh(j, 1).rho, .5);
    EXPECT_EQ(seeds[j * 2 + 1], .0625);
    EXPECT_EQ(seeds[1], .1875);
    EXPECT_EQ(seeds[0], 0.);
}

TEST(DustPhase, IndependentGasDustAndRadiationMeshes) {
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
        gas.initializeSpecies(2, [](auto const &, std::span<double> f) {
            f[0] = .875;
            f[1] = .125;
        });
        dust::Mesh mesh(nd, 2);
        for (std::size_t i = 0; i < mesh.size(); ++i) {
            mesh(i, 0) = {.25, {}, .375};
            mesh(i, 1) = {.125, {}, .1875};
        }
        std::array bands{amr::M1Mesh(nr, 0, amr::LayoutMode::patch, 2),
            amr::M1Mesh(nr, 0, amr::LayoutMode::patch, 2)};
        for (auto &band : bands)
            band.initialize([](auto const &) { return Light({.04, 0., 0., .5}); });
        dust::PhaseMaterial m;
        m.referencePressure = .125;
        m.accommodation = .1;
        m.core = {.25, .5};
        dust::ThermalModel law(grains, std::array{1.5, 1.5}, std::array{1., inf},
            std::vector(4, dust::Optics{.25, .1, .75}));
        dust::PhaseHydro driver(gas, mesh, bands, law, m, 1);
        auto const dt = driver.advance(0., .01);
        EXPECT_GT(dt, 0.);
        EXPECT_LT(driver.radius(0, 0), .25);
        EXPECT_LT(driver.radius(0, 1), .5);
        auto const total = gas.totals();
        long double mass = total[3], energy = total[4], momentum = total[0], vapor = 0;
        for (std::size_t p = 0; p < gas.size(); ++p) {
            auto const &species = gas.speciesField(p);
            for (std::size_t i = 0; i < species.cells; ++i) {
                auto const v = species.density[species.cells + i];
                vapor += v / (ng * ng * ng);
                EXPECT_NEAR(species.density[i], .875, 1.e-12);
                EXPECT_NEAR(species.density[i] + v, gas.state(p)[3][0][i], 1.e-12);
            }
        }
        EXPECT_GT(vapor, .125);
        energy += m.latentHeat * vapor;
        for (auto &band : bands)
            for (std::size_t p = 0; p < band.size(); ++p)
                for (auto const &u : band.state(p)) {
                    energy += u[3] / (nr * nr * nr);
                    momentum += u[0] / (nr * nr * nr * law.c());
                }
        for (std::size_t i = 0; i < mesh.size(); ++i)
            for (auto const &u : mesh.cell(i)) {
                mass += u.rho / mesh.size();
                momentum += u.momentum[0] / mesh.size();
                energy += (u.thermal + .5 * u.momentum[0] * u.momentum[0] / u.rho) / mesh.size();
            }
        EXPECT_NEAR(mass, 1.375, 1.e-12);
        EXPECT_NEAR(energy, 3.1875, 2.e-12);
        EXPECT_NEAR(momentum, .08 / law.c(), 1.e-12);

        // A localized pulse on a nonnested radiation layout must heat
        // the grains nearest the pulse more than those on the far side.
        bands[0].state(0)[0][3] += 1.;
        driver.exchange(.01);
        EXPECT_LT(driver.radius(0, 0), driver.radius(mesh.size() - 1, 0));
        auto const accepted = gas.totals();
        auto const first = mesh[0];
        auto const light = bands[0].state(0)[0][3];
        bands[1].state(bands[1].size() - 1).back()[3] = -1.;
        EXPECT_THROW(driver.exchange(.01), std::exception);
        EXPECT_EQ(gas.totals()[3], accepted[3]);
        EXPECT_EQ(mesh[0].rho, first.rho);
        EXPECT_EQ(mesh[0].thermal, first.thermal);
        EXPECT_EQ(bands[0].state(0)[0][3], light);
    }
}

}    // namespace

#include "test_dust_phase_mixture.ipp"
