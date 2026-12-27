#include <array>
#include <cmath>
#include <experimental/simd>
#include <initializer_list>
#include <limits>
#include <stdexcept>

#include <gtest/gtest.h>
#include <helmholtz/eos.hpp>

#include "helmholtz_state.hpp"
#include "saha.hpp"

namespace {

using stellar_eos::evaluateSaha;
using stellar_eos::SahaState;
using Hydro = Options::Hydro;
using Species = Hydro::Nucleus;

Hydro mixture(std::initializer_list<Species> input) {
    Hydro h;
    h.sahaMixture = input;
    double ions = 0, electrons = 0;
    for (auto const& n : input) {
        ions += n.fraction / n.mass;
        electrons += n.charge * (n.fraction / n.mass);
    }
    h.abar = 1 / ions;
    h.zbar = electrons / ions;
    h.densityUnit = 1e-4;
    h.velocityUnit = 1.25e6;
    return h;
}

Hydro gas() {
    return mixture({{0.75, 1, 1}, {0.23, 4, 2}, {0.02, 12, 6}});
}

TEST(HelmholtzSaha, RecoversIonizationStatesAfterSlowNewtonSteps) {
    // Hydrogen can alternate across the ionization transition for the entire
    // Newton budget. The carbon pressure case also checks that we preserve
    // a successful Newton path near the Coulomb switch.
    struct Sample {
        double mass;
        int charge;
        double rho, temperature;
        helmholtz::Variable variable;
    };
    helmholtz::Eos const eos;
    for (auto const& a : {
             Sample{1, 1, 1.e-5, 24736.76829896016, helmholtz::Variable::energy},
             Sample{12, 6, 1.e-3, 29262.028849952134, helmholtz::Variable::pressure}}) {
        SCOPED_TRACE(a.temperature);
        auto const h = mixture({{1., a.mass, a.charge}});
        SahaState forward{}, inverse{};
        ASSERT_TRUE(evaluateSaha(eos.tableView(), h, a.rho, a.temperature, forward));
        bool const energy = a.variable == helmholtz::Variable::energy;
        double const target = energy ? forward.energy.value : forward.pressure.value;
        double t = 0;
        ASSERT_TRUE(stellar_eos::invertSaha(eos.tableView(), h, a.rho, target, a.variable, t, inverse));
        double const recovered = energy ? inverse.energy.value : inverse.pressure.value;
        EXPECT_NEAR(recovered, target, 2.e-12 * target);
        EXPECT_NEAR(t / a.temperature, 1., 1.e-9);
        EXPECT_GT(inverse.energy.dTemperature, 0.);
        EXPECT_GT(inverse.soundSquared, 0.);
    }
}

TEST(HelmholtzSaha, TimmesIonizationReference) {
    // public_ionization.f eosion, default Coulomb and ionization terms on.
    // z_free is xnem_row/xni_row. Allow for the different constants and
    // direct Fermi integrals vs HELM interpolation. Zn needs 31 stages.
    struct Point {
        Hydro h;
        double rho, t, pressure, energy, entropy, charge, ionizationEnergy, gamma1;
    };
    helmholtz::Eos const eos;
    for (auto const& ref : {
             Point{gas(), 1e-4, 2e4, 1.55232219398e8, 4.32896393190e12, 1.5108526833e9,
                 0.196747075899, 2.08749652943e12, 1.27000994825},
             Point{mixture({{0.45, 12, 6}, {0.55, 16, 8}}), 1, 3e6, 1.37396373240e14,
                 5.35492683939e14, 5.39219311948e8, 6.95650273748, 3.37549341293e14, 1.67462833581},
             Point{mixture({{1, 1, 1}}), 1e-8, 4000, 3326.41516053, 4.99064803099e11,
                 2.10276477377e9, 8.65887929877e-7, 1.13596225708e7, 1.66604943561},
             Point{mixture({{1, 12, 6}}), 0.2, 2e5, 6.05923449515e11, 1.54077871311e13,
                 3.34473818461e8, 3.42572162762, 1.56180984707e13, 1.61079331993},
             Point{mixture({{1, 56, 26}}), 1e6, 5e9, 3.72325528347e24, 1.19257067928e19,
                 3.20463005554e9, 26, 4.15564384322e15, 1.34476712509},
             Point{mixture({{1, 64, 30}}), 1e-3, 1e7, 2.56000350141e13, 8.03095879879e16,
                 1.11231333087e10, 28.3524794445, 4.08031615148e15, 1.25936516124}}) {
        SCOPED_TRACE(ref.t);
        SahaState s;
        ASSERT_TRUE(evaluateSaha(eos.tableView(), ref.h, ref.rho, ref.t, s));
        auto const& p = s.pressure;
        auto const& e = s.energy;
        EXPECT_NEAR(p.value / ref.pressure, 1, 3e-5);
        EXPECT_NEAR(e.value / ref.energy, 1, 3e-5);
        EXPECT_NEAR(s.entropy / ref.entropy, 1, 3e-5);
        EXPECT_NEAR(s.freeCharge / ref.charge, 1, 1e-5);
        EXPECT_NEAR(s.ionizationEnergy / ref.ionizationEnergy, 1, 1e-5);
        double const gamma1 = (p.dDensity + ref.t * std::pow(p.dTemperature / ref.rho, 2) /
            e.dTemperature) * ref.rho / p.value;
        EXPECT_NEAR(gamma1 / ref.gamma1, 1, 1e-5);
        for (auto const var : {helmholtz::Variable::pressure, helmholtz::Variable::energy}) {
            double const target = var == helmholtz::Variable::pressure ? p.value : e.value;
            double t;
            SahaState inverse;
            ASSERT_TRUE(stellar_eos::invertSaha(eos.tableView(), ref.h, ref.rho, target, var, t, inverse));
            EXPECT_NEAR(t / ref.t, 1, 1e-9);
        }
    }
}

TEST(HelmholtzSaha, EquilibriumDerivativesAndEulerWaves) {
    helmholtz::Eos const eos;
    auto const h = gas();
    constexpr double rho = 1.13e-4, t = 20100, dr = 1e-5 * rho, dt = 1e-5 * t;
    auto const eval = [&](double r, double temp) {
        SahaState s{};
        EXPECT_TRUE(evaluateSaha(eos.tableView(), h, r, temp, s));
        return s;
    };
    auto const s = eval(rho, t);
    auto const hot = eval(rho, t + dt), cold = eval(rho, t - dt);
    auto const dense = eval(rho + dr, t), dilute = eval(rho - dr, t);
    for (auto const member : {&SahaState::pressure, &SahaState::energy}) {
        auto const& q = s.*member;
        EXPECT_NEAR(((hot.*member).value - (cold.*member).value) / (2 * dt * q.dTemperature), 1, 1e-5);
        EXPECT_NEAR(((dense.*member).value - (dilute.*member).value) / (2 * dr * q.dDensity), 1, 1e-5);
    }
    // Acoustic perturbation de = P drho / rho^2 at fixed composition.
    auto const pressure = [&](double delta) {
        double const e = s.energy.value + delta * s.pressure.value / (rho * rho);
        double temp;
        SahaState u{};
        EXPECT_TRUE(stellar_eos::invertSaha(eos.tableView(), h, rho + delta, e,
            helmholtz::Variable::energy, temp, u));
        return u.pressure.value;
    };
    EXPECT_NEAR((pressure(dr) - pressure(-dr)) / (2 * dr * s.soundSquared), 1, 1e-5);
}

TEST(HelmholtzSaha, AllElementsAndTableLimits) {
    helmholtz::Eos const eos;
    for (int z = 1; z <= 30; ++z) {
        SCOPED_TRACE(z);
        auto const h = mixture({{1, 2.0 * z, z}});
        SahaState s;
        ASSERT_TRUE(evaluateSaha(eos.tableView(), h, 1e-4, 2e5, s));
        EXPECT_GT(s.freeCharge, 0);
        EXPECT_LE(s.freeCharge, z);
        ASSERT_TRUE(evaluateSaha(eos.tableView(), h, 1e5, 1e9, s));
        EXPECT_NEAR(s.freeCharge, z, 1e-12);
    }
    SahaState s;
    auto const h = mixture({{1, 1, 1}});
    EXPECT_FALSE(evaluateSaha(eos.tableView(), h, 1e-4, 999, s));
    EXPECT_FALSE(evaluateSaha(eos.tableView(), h, 1e-13, 1e9, s));
    EXPECT_FALSE(evaluateSaha(eos.tableView(), h, 1e16, 1e6, s));
    EXPECT_TRUE(evaluateSaha(eos.tableView(), h, 1e4, 1200, s));
}

TEST(HelmholtzSaha, PressureInitializationAndCacheIncludeComposition) {
    auto& h = globalOptions.hydro;
    auto const saved = h;
    h = gas();
    using State = HelmholtzState<double, 2>;
    auto const u = State::fromPrimitive(1, {0.4, -0.1}, 1);
    EXPECT_NEAR(u.close().pressure, 1, 1e-10);
    EXPECT_GT(u.close().sound, 0);
    EXPECT_EQ(stellar_eos::fromEnergy(1, 1e-10).pressure, 0);
    h = mixture({{1, 4, 2}});
    auto const he = stellar_eos::fromEnergy(1, 2);
    h = mixture({{0.25, 2, 1}, {0.75, 6, 3}});    // Same Abar and Zbar as pure helium.
    auto const other = stellar_eos::fromEnergy(1, 2);
    EXPECT_GT(he.pressure, 0);
    EXPECT_GT(other.pressure, 0);
    EXPECT_GT(std::abs(other.pressure - he.pressure), 1e-3);
    h = saved;
}

struct HelmholtzLocalSaha : testing::Test {
    Hydro saved = globalOptions.hydro;
    void TearDown() override {
        globalOptions.hydro = saved;
    }
    void select(char const* labels) {
        auto& h = globalOptions.hydro;
        h = Hydro{};
        h.eos = "helmholtz";
        h.densityUnit = 1.e-4;
        h.velocityUnit = 1.25e6;
        h.composition = chemistry::Composition::parse(labels);
        h.species = int(h.composition.size());
        h.useLocalSaha();
    }
};

TEST_F(HelmholtzLocalSaha, DissociatesMoleculesAndGroupsIsotopesByNuclearCharge) {
    select("H2,H+,HD,{{0.25,He-4},{0.75,D}}");
    auto const& h = globalOptions.hydro;
    double const hydrogen = chemistry::Particle::parse("H").mass();
    double const deuterium = chemistry::Particle::parse("D").mass();
    std::array const x{0.25, 0.125, 0.125, 0.5};
    auto const samples = stellar_eos::projectPlasma<double, 1>(
        [&](int s) { return std::array{2 * x[s]}; });
    auto const p = samples[0];
    ASSERT_EQ(p.elements.size(), 2u);
    EXPECT_EQ(p.elements[0].charge, 1);
    EXPECT_DOUBLE_EQ(p.elements[0].number,
        0.375 / hydrogen + 0.25 / (hydrogen + deuterium) + 0.375 / deuterium);
    EXPECT_EQ(p.elements[1].charge, 2);
    EXPECT_DOUBLE_EQ(p.elements[1].number, 0.125 / 4);
    auto const fixed = mixture({{0.375, hydrogen, 1}, {0.125, (hydrogen + deuterium) / 2, 1},
        {0.375, deuterium, 1}, {0.125, 4, 2}});
    helmholtz::Eos const eos;
    SahaState reference{};
    ASSERT_TRUE(evaluateSaha(eos.tableView(), fixed, h.densityUnit, 2.e4, reference));
    double const unit = h.velocityUnit * h.velocityUnit;
    double const energy = reference.energy.value / unit;
    double const pressure = reference.pressure.value / (h.densityUnit * unit);
    for (auto const gas : {stellar_eos::fromEnergy(1., energy, p),
             stellar_eos::fromPressure(1., pressure, p)}) {
        EXPECT_NEAR(gas.temperature / 2.e4, 1., 1.e-9);
        EXPECT_NEAR(gas.pressure / pressure, 1., 1.e-9);
        EXPECT_NEAR(gas.energy / energy, 1., 1.e-9);
        EXPECT_NEAR(gas.sound * h.velocityUnit / std::sqrt(reference.soundSquared), 1., 1.e-9);
        EXPECT_NEAR(gas.molecularWeight, p.abar / (1 + reference.freeCharge), 1.e-9);
        EXPECT_GT(gas.molecularWeight, p.molecularWeight());
    }
    EXPECT_EQ(stellar_eos::fromEnergy(1., energy).pressure, 0.);
    // Changing the ionization mode must invalidate the cached equilibrium.
    globalOptions.hydro.localSaha = false;
    EXPECT_DOUBLE_EQ(stellar_eos::fromEnergy(1., energy, p).molecularWeight, p.molecularWeight());
}

TEST_F(HelmholtzLocalSaha, EqualNuclearMeansKeepDistinctCacheKeysAndSimdLanes) {
    select("O-16,{{0.375,C-12},{0.625,Ne-20}}");
    auto const& h = globalOptions.hydro;
    auto const samples = stellar_eos::projectPlasma<double, 2>([](int s) {
        return std::array{double(s == 0), double(s == 1)};
    });
    auto const p = samples[0], other = samples[1];
    ASSERT_EQ(p.abar, other.abar);
    ASSERT_EQ(p.zbar, other.zbar);
    helmholtz::Eos const eos;
    SahaState oxygen{}, mix{};
    auto const a = mixture({{1., 16., 8}});
    auto const b = mixture({{0.375, 12., 6}, {0.625, 20., 10}});
    ASSERT_TRUE(evaluateSaha(eos.tableView(), a, h.densityUnit, 2.e5, oxygen));
    double t;
    ASSERT_TRUE(stellar_eos::invertSaha(eos.tableView(), b, h.densityUnit,
        oxygen.energy.value, helmholtz::Variable::energy, t, mix));
    double const unit = h.velocityUnit * h.velocityUnit;
    double const energy = oxygen.energy.value / unit;
    auto const first = stellar_eos::fromEnergy(1., energy, p);
    auto const second = stellar_eos::fromEnergy(1., energy, other);
    EXPECT_NEAR(first.temperature / 2.e5, 1., 1.e-9);
    EXPECT_NEAR(second.temperature / t, 1., 1.e-9);
    EXPECT_GT(std::abs(first.pressure - second.pressure), 1.e-6);
    EXPECT_EQ(first.pressure, stellar_eos::fromEnergy(1., energy, p).pressure);
    using V = std::experimental::fixed_size_simd<double, 2>;
    HelmholtzState<V, 1> u;
    u[0] = V(0.);
    u[1] = V(1.);
    u[2] = V(energy);
    auto const volume = stellar_eos::projectPlasma<V, 1>([](int s) {
        return std::array{V([&](auto i) { return double(int(i) == s); })};
    });
    for (auto const gas : {u.close(volume[0]), u.close(samples.pack<V>(0))}) {
        EXPECT_DOUBLE_EQ(gas.pressure[0], first.pressure);
        EXPECT_DOUBLE_EQ(gas.pressure[1], second.pressure);
    }
}

TEST_F(HelmholtzLocalSaha, RejectsMissingOrUnsupportedNuclei) {
    Hydro h;
    EXPECT_THROW(h.useLocalSaha(), std::invalid_argument);
    EXPECT_THROW(select("neutron,H"), std::invalid_argument);
    EXPECT_THROW(select("{{0.99,H},{0.01,Ga}}"), std::invalid_argument);
    select("He-4,C-12");
    auto const tiny = stellar_eos::projectPlasma<double, 1>([](int s) {
        return std::array{s ? 0. : std::numeric_limits<double>::denorm_min()};
    });
    EXPECT_DOUBLE_EQ(tiny[0].abar, 4.);
    EXPECT_DOUBLE_EQ(tiny[0].zbar, 2.);
    EXPECT_DOUBLE_EQ(tiny[0].elements[0].number, 0.25);
}

}    // namespace
