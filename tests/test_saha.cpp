#include <algorithm>
#include <array>
#include <cmath>
#include <experimental/simd>
#include <initializer_list>
#include <limits>
#include <numbers>
#include <stdexcept>

#include <gtest/gtest.h>
#include <helmholtz/eos.hpp>

#include "physical_constants.hpp"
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

TEST(HelmholtzSaha, NeutralityNearPartialIonization) {
    helmholtz::Eos const eos;
    auto const h = gas();
    // The first two temperatures exhausted the Newton budget at rho=2.
    // Check energy throughout the transition. The empirical Coulomb
    // correction can give multiple temperatures at the same energy.
    for (double t : {9123.75, 9126.5, 12000., 13850., 15000., 18000.}) {
        SCOPED_TRACE(t);
        SahaState forward{}, inverse{};
        ASSERT_TRUE(evaluateSaha(eos.tableView(), h, 2., t, forward));
        double recovered = 0;
        ASSERT_TRUE(stellar_eos::invertSaha(eos.tableView(), h, 2., forward.energy.value,
            helmholtz::Variable::energy, recovered, inverse));
        EXPECT_NEAR(inverse.energy.value / forward.energy.value, 1., 2.e-12);
        if (t < 13000 || t >= 18000)
            EXPECT_NEAR(recovered / t, 1., 1.e-9);
    }
}

TEST(HelmholtzSaha, TimmesIonizationReference) {
    // Timmes public_ionization.f eosion, with Coulomb and ionization terms
    // on and const.dek populated from PhysicalConstants. The comparison
    // allows for direct Fermi integrals vs HELM interpolation. Zn needs 31 stages.
    struct Point {
        Hydro h;
        double rho, t, pressure, energy, entropy, charge, ionizationEnergy, gamma1;
    };
    helmholtz::Eos const eos;
    for (auto const& ref : {
             Point{gas(), 1e-4, 2e4, 155221523.3708, 4328194096345, 1510765272.932,
                 0.196666438118, 2086870924939, 1.270001043712},
             Point{mixture({{0.45, 12, 6}, {0.55, 16, 8}}), 1, 3e6, 1.373956106544e+14, 5.355289653921e+14, 539228900.0192,
                 6.956502730474, 3.375867857231e+14, 1.674628459752},
             Point{mixture({{1, 1, 1}}), 1e-8, 4000, 3326.395744259, 499061869913.4, 2102751604.305,
                 8.638918042299e-07, 11334692.55726, 1.66605005507},
             Point{mixture({{1, 12, 6}}), 0.2, 2e5, 605885507273.2, 1.540807911972e+13, 334470635.6292,
                 3.425579004987, 1.56186061681e+13, 1.610743906914},
             Point{mixture({{1, 56, 26}}), 1e6, 5e9, 3.723161939069e+24, 1.192540967697e+19, 3204551706.049,
                 26, 4.156104839926e+15, 1.344767250919},
             Point{mixture({{1, 64, 30}}), 1e-3, 1e7, 2.559941077506e+13, 8.030615348222e+16, 11122700322.63,
                 28.35099573171, 4.078722543506e+15, 1.259302905658}}) {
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

TEST(HelmholtzSahaH2, DissociationConstantAndColdAndHotLimits) {
    helmholtz::Eos const eos;
    auto h = mixture({{1, 1, 1}});
    h.sahaH2 = true;
    // Independent n(H)^2/n(H2) from NIST WebBook H and H2 Shomate
    // Gibbs energies, exp(-Delta G/RT) * (1 bar)/(kT), in cm^-3.
    // Allow for the truncated ground-state spectroscopic expansion.
    struct Reference {
        double t, equilibrium;
    };
    for (auto ref : {Reference{2000, 9.6046469e12}, {3000, 6.0360266e16},
             {4000, 4.6107089e18}, {5000, 6.0032207e19}, {6000, 3.2237502e20}}) {
        SCOPED_TRACE(ref.t);
        double const rho = ref.equilibrium / PhysicalConstants::avogadro<double>();
        SahaState s{};
        ASSERT_TRUE(evaluateSaha(eos.tableView(), h, rho, ref.t, s));
        double const atomic = 1 - s.h2Fraction - s.freeCharge;
        ASSERT_GT(atomic, 0);
        ASSERT_GT(s.h2Fraction, 0);
        double const measured = rho * PhysicalConstants::avogadro<double>() * 2 * atomic * atomic / s.h2Fraction;
        EXPECT_NEAR(measured / ref.equilibrium, 1, 0.025);
        EXPECT_NEAR(1 / s.molecularWeight, atomic + 2 * s.freeCharge + 0.5 * s.h2Fraction, 2.e-15);
    }
    SahaState cold{}, hot{}, dense{};
    ASSERT_TRUE(evaluateSaha(eos.tableView(), h, 1.e-7, 1000., cold));
    ASSERT_TRUE(evaluateSaha(eos.tableView(), h, 1.e-7, 1.e6, hot));
    ASSERT_TRUE(evaluateSaha(eos.tableView(), h, 1.e-4, 1000., dense));
    EXPECT_GT(cold.h2Fraction, 0.9999);
    EXPECT_GT(dense.h2Fraction, cold.h2Fraction);
    EXPECT_NEAR(cold.molecularWeight, 2., 1.e-5);
    EXPECT_NEAR(cold.pressure.value / (1.e-7 * PhysicalConstants::gasConstant<double>() * 1000.), 0.5, 1.e-5);
    EXPECT_GT(cold.energy.value, 0);
    EXPECT_LT(hot.h2Fraction, 1.e-10);
    EXPECT_NEAR(hot.freeCharge, 1., 1.e-6);
}

void checkMolecularResponse(Hydro h) {
    helmholtz::Eos const eos;
    h.sahaH2 = true;
    auto const eval = [&](double r, double t) {
        SahaState s{};
        EXPECT_TRUE(evaluateSaha(eos.tableView(), h, r, t, s));
        return s;
    };
    constexpr double rho = 1.13e-5;
    for (double t : {1000., 1001., 4000., 8250., 14900., 4.e4}) {
        SCOPED_TRACE(t);
        auto const s = eval(rho, t);
        EXPECT_GT(s.soundSquared, 0);
        for (auto var : {helmholtz::Variable::pressure, helmholtz::Variable::energy}) {
            double const target = var == helmholtz::Variable::pressure ? s.pressure.value : s.energy.value;
            SahaState recovered{};
            double temp;
            ASSERT_TRUE(stellar_eos::invertSaha(eos.tableView(), h, rho, target, var, temp, recovered));
            EXPECT_NEAR(temp / t, 1., 1.e-9);
            EXPECT_NEAR(recovered.h2Fraction, s.h2Fraction, 1.e-9);
            EXPECT_NEAR(recovered.hdFraction, s.hdFraction, 1.e-9);
            EXPECT_NEAR(recovered.d2Fraction, s.d2Fraction, 1.e-9);
            EXPECT_NEAR(recovered.hMinusFraction, s.hMinusFraction, 1.e-9 * s.hMinusFraction);
            EXPECT_NEAR(recovered.h2PlusFraction, s.h2PlusFraction, 1.e-9 * s.h2PlusFraction);
            EXPECT_NEAR(recovered.h3PlusFraction, s.h3PlusFraction, 1.e-9 * s.h3PlusFraction);
            for (auto member : {&SahaState::dMinusFraction, &SahaState::hdPlusFraction,
                     &SahaState::d2PlusFraction, &SahaState::h2dPlusFraction,
                     &SahaState::hd2PlusFraction, &SahaState::d3PlusFraction,
                     &SahaState::hehPlusFraction, &SahaState::hedPlusFraction,
                     &SahaState::lihFraction, &SahaState::lidFraction,
                     &SahaState::lihPlusFraction, &SahaState::lidPlusFraction,
                     &SahaState::coFraction, &SahaState::ohFraction, &SahaState::h2oFraction,
                     &SahaState::odFraction, &SahaState::hdoFraction, &SahaState::d2oFraction,
                     &SahaState::coPlusFraction, &SahaState::ohPlusFraction,
                     &SahaState::h2oPlusFraction, &SahaState::h3oPlusFraction,
                     &SahaState::odPlusFraction, &SahaState::hdoPlusFraction, &SahaState::d2oPlusFraction,
                     &SahaState::h2doPlusFraction, &SahaState::hd2oPlusFraction, &SahaState::d3oPlusFraction,
                     &SahaState::hcoPlusFraction, &SahaState::dcoPlusFraction,
                     &SahaState::hocPlusFraction, &SahaState::docPlusFraction,
                     &SahaState::chFraction, &SahaState::cdFraction,
                     &SahaState::chPlusFraction, &SahaState::cdPlusFraction})
                EXPECT_NEAR(recovered.*member, s.*member, 1.e-9 * (s.*member));
        }
        if (t < 2000)
            continue;
        double const dt = 1.e-5 * t, dr = 1.e-5 * rho;
        auto const hot = eval(rho, t + dt), cold = eval(rho, t - dt);
        auto const dense = eval(rho + dr, t), dilute = eval(rho - dr, t);
        for (auto member : {&SahaState::pressure, &SahaState::energy}) {
            auto const& q = s.*member;
            EXPECT_NEAR(((hot.*member).value - (cold.*member).value) / (2 * dt * q.dTemperature),
                1., 2.e-5);
            EXPECT_NEAR(((dense.*member).value - (dilute.*member).value) / (2 * dr * q.dDensity),
                1., 2.e-5);
        }
        auto const pressure = [&](double delta) {
            double const energy = s.energy.value + delta * s.pressure.value / (rho * rho);
            double temp;
            SahaState u{};
            EXPECT_TRUE(stellar_eos::invertSaha(eos.tableView(), h, rho + delta, energy,
                helmholtz::Variable::energy, temp, u));
            return u.pressure.value;
        };
        EXPECT_NEAR((pressure(dr) - pressure(-dr)) / (2 * dr * s.soundSquared), 1., 2.e-5);
    }
}

TEST(HelmholtzSahaH2, CoupledResponseAndInversion) {
    checkMolecularResponse(gas());
}

TEST(HelmholtzSahaHD, CoupledResponseAndInversion) {
    auto h = mixture({{0.2, 1, 1}, {0.55, 2, 1}, {0.25, 4, 2}});
    h.sahaDeuterium = true;
    checkMolecularResponse(h);
}

TEST(HelmholtzSahaIons, CoupledResponseAndInversion) {
    auto h = gas();
    h.sahaHydrogenIons = true;
    checkMolecularResponse(h);
    h = mixture({{0.2, 1, 1}, {0.55, 2, 1}, {0.25, 4, 2}});
    h.sahaHydrogenIons = h.sahaDeuterium = true;
    checkMolecularResponse(h);
}

TEST(HelmholtzSahaIons, ChargeConservationAndMassAction) {
    auto h = mixture({{1., 1, 1}});
    h.sahaHydrogenIons = h.sahaH2 = true;
    helmholtz::Eos const eos;
    constexpr double k = PhysicalConstants::boltzmann<double>(), avo = PhysicalConstants::avogadro<double>();
    struct Reference {
        double t, gibbsMinus, gibbsPair, q3;
    };
    constexpr Reference data[] = {{1000, 41.666, 172.464, 245.775}, {2000, 0, 75.800, 1108.539},
        {3000, -89.048, -22.614, 3698.310}, {5000, 0, -218.892, 23905.737},
        {8000, 0, 0, 0}, {20000, 0, 0, 0}};
    for (double rho : {1.e-6, 0.1}) {
        SCOPED_TRACE(rho);
        for (auto const& [t, gibbsMinus, gibbsPair, q3] : data) {
            SCOPED_TRACE(t);
            SahaState s{};
            ASSERT_TRUE(evaluateSaha(eos.tableView(), h, rho, t, s));
            double const minus = s.hMinusFraction, pair = s.h2PlusFraction / 2;
            double const triple = s.h3PlusFraction / 3;
            ASSERT_GT(minus, 0.);
            ASSERT_GT(pair, 0.);
            ASSERT_GT(triple, 0.);
            double const atoms = 1 - s.h2Fraction - minus - 2 * pair - 3 * triple;
            double const eta = s.eta - rho / 0.1;
            double const p = atoms / (1 + 2 * std::exp(eta + 13.59844 * PhysicalConstants::electronVolt<double>() / (k * t)));
            double const a = atoms - p;
            EXPECT_GT(a, 0.);
            EXPECT_NEAR((p + pair + triple) / (s.freeCharge + minus), 1., 2.e-5);
            EXPECT_NEAR(1 / s.molecularWeight, 1 + s.freeCharge - s.h2Fraction / 2 -
                pair - 2 * triple, 2.e-15);
            if (rho == 0.1 && t == 8000)
                EXPECT_GT(minus, s.freeCharge);
            if (t == 1000)
                EXPECT_GT(triple, 0.99 * s.freeCharge);
            if (rho != 1.e-6 || t > 5000)
                continue;
            // Ideal pressure equilibrium constants at one bar from NIST-JANAF
            // H-001, H-002, H-003 and H-051. H- -> H + e and H2+ -> H + p.
            double const pressure = rho * avo * k * t / 1.e6;
            auto const equilibrium = [=](double gibbs) {
                return std::exp(-1000 * gibbs / (static_cast<double>(1.e-7L * PhysicalConstants::gasConstant()) * t));
            };
            if (gibbsMinus != 0) {
                double const km = equilibrium(gibbsMinus);
                EXPECT_NEAR(pressure * a * s.freeCharge / (minus * km), 1., 0.005);
            }
            double const kp = equilibrium(gibbsPair);
            EXPECT_NEAR(pressure * a * p / (pair * kp), 1., 0.02);

            // Recover the spin-inclusive partition function of H3+ from
            // 2H + p equilibrium and compare with Mizus et al. Table 3.
            double const scale = 2 * std::numbers::pi * k * t / (avo * PhysicalConstants::planck<double>() * PhysicalConstants::planck<double>());
            double const trans = std::pow(scale * std::sqrt(0.503912516 * 0.6716395), 3);
            double const binding = 4.478007 * PhysicalConstants::electronVolt<double>() / k + 417780 / static_cast<double>(1.e-7L * PhysicalConstants::gasConstant()) + 92.25;
            double const measured = 32 * trans * triple * std::exp(-binding / t) /
                (rho * avo * rho * avo * a * a * p);
            EXPECT_NEAR(measured / q3, 1., 0.002);
        }
    }
}

TEST(HelmholtzSahaIons, NetChargeAtPairTableEdge) {
    auto h = mixture({{1., 1, 1}});
    h.sahaHydrogenIons = h.sahaH2 = true;
    helmholtz::Eos const eos;
    SahaState s{};
    // Near equal positive and negative charges, only their difference
    // sets the HELM density. The cool classical fallback is inapplicable.
    ASSERT_TRUE(evaluateSaha(eos.tableView(), h, 1.e-8, 1.e12, s));
    EXPECT_GT(s.hMinusFraction, 50 * s.freeCharge);
    EXPECT_GT(1.e-8 * s.freeCharge, helmholtz::minimum_electron_density);
    EXPECT_FALSE(evaluateSaha(eos.tableView(), h, 1.e-10, 1.e12, s));
}

TEST_F(HelmholtzLocalSaha, HydrogenIonLabelsAndCache) {
    select("H-,H2+,H3+,D2,HD,He-4");
    auto& h = globalOptions.hydro;
    h.sahaH2 = h.sahaDeuterium = true;
    h.useLocalSaha();
    auto const samples = stellar_eos::projectPlasma<double, 6>([](int i) {
        std::array<double, 6> values{};
        values[i] = 1;
        return values;
    });
    auto fixed = mixture({{1., 1.008, 1}});
    fixed.sahaH2 = fixed.sahaHydrogenIons = true;
    helmholtz::Eos const eos;
    SahaState expected{};
    ASSERT_TRUE(evaluateSaha(eos.tableView(), fixed, h.densityUnit, 8000., expected));
    double const e = expected.energy.value / (h.velocityUnit * h.velocityUnit);
    auto const eval = [&](int i) { return stellar_eos::fromEnergy(1., e, samples[i]); };
    EXPECT_EQ(eval(0).hMinusFraction, 0.);
    h.sahaHydrogenIons = true;
    for (int i : {0, 1, 2}) {
        auto const local = eval(i);
        EXPECT_NEAR(local.temperature, 8000., 1.e-5);
        EXPECT_NEAR(local.hMinusFraction / expected.hMinusFraction, 1., 1.e-8);
        EXPECT_NEAR(local.h2PlusFraction / expected.h2PlusFraction, 1., 1.e-8);
        EXPECT_NEAR(local.h3PlusFraction / expected.h3PlusFraction, 1., 1.e-8);
    }
    for (int i : {3, 5}) {
        auto const state = eval(i);
        EXPECT_GT(state.temperature, 0.);
        EXPECT_EQ(state.hMinusFraction + state.h2PlusFraction + state.h3PlusFraction, 0.);
    }
    EXPECT_GT(eval(4).h3PlusFraction, 0.);
}

Hydro isotopeGas(double light) {
    auto h = mixture({{light, 1, 1}, {1 - light, 2, 1}});
    h.sahaH2 = h.sahaDeuterium = h.sahaHydrogenIons = h.sahaDeuteriumIons = true;
    return h;
}

TEST(HelmholtzSahaDeuteriumIons, ResponseAndLimitingMixtures) {
    checkMolecularResponse(isotopeGas(0));
    checkMolecularResponse(isotopeGas(1. / 3));
    helmholtz::Eos const eos;
    for (double light : {0., 1.e-12, 0.25, 1 - 1.e-12, 1.}) {
        SCOPED_TRACE(light);
        auto h = isotopeGas(light);
        for (double t : {1000., 3000., 8000., 3.e4, 1.e7}) {
            SahaState s{};
            ASSERT_TRUE(evaluateSaha(eos.tableView(), h, 0.1, t, s));
            double const mixed = s.hdPlusFraction + s.h2dPlusFraction + s.hd2PlusFraction;
            if (light == 0 || light == 1)
                EXPECT_EQ(mixed, 0.);
            else
                EXPECT_GT(mixed, 0.);
            if (light == 0) {
                EXPECT_EQ(s.hMinusFraction + s.h2PlusFraction + s.h3PlusFraction, 0.);
                EXPECT_GT(s.dMinusFraction, 0.);
                EXPECT_GT(s.d2PlusFraction, 0.);
                EXPECT_GT(s.d3PlusFraction, 0.);
            }
            if (light == 1)
                EXPECT_EQ(s.dMinusFraction + s.d2PlusFraction + s.d3PlusFraction, 0.);
            double const hBound = s.h2Fraction + s.h2PlusFraction + s.hMinusFraction +
                (s.hdFraction + s.hdPlusFraction) / 2 + (2 * s.h2dPlusFraction + s.hd2PlusFraction) / 3 +
                s.h3PlusFraction;
            double const dBound = s.d2Fraction + s.d2PlusFraction + s.dMinusFraction +
                (s.hdFraction + s.hdPlusFraction) / 2 + (s.h2dPlusFraction + 2 * s.hd2PlusFraction) / 3 +
                s.d3PlusFraction;
            EXPECT_LE(hBound, light * h.abar * (1 + 1.e-13));
            EXPECT_LE(dBound, (1 - light) * 0.5 * h.abar * (1 + 1.e-13));
            double const pairs = s.h2PlusFraction + s.hdPlusFraction + s.d2PlusFraction;
            double const triples = s.h3PlusFraction + s.h2dPlusFraction + s.hd2PlusFraction + s.d3PlusFraction;
            double const positive = (1 - hBound - dBound) /
                (1 + 2 * std::exp(s.eta - 1 + 13.59844 * PhysicalConstants::electronVolt<double>() / (PhysicalConstants::boltzmann<double>() * t)));
            EXPECT_NEAR((positive + pairs / 2 + triples / 3) /
                (s.freeCharge + s.hMinusFraction + s.dMinusFraction), 1., 1.e-8);
            EXPECT_NEAR(h.abar / s.molecularWeight, 1 + s.freeCharge -
                (s.h2Fraction + s.hdFraction + s.d2Fraction + pairs) / 2 - 2 * triples / 3, 2.e-15);
        }
    }
}

TEST(HelmholtzSahaDeuteriumIons, MassActionAndExchange) {
    // NIST-JANAF D-001, D-002, D-003, D-006, D-013 and H-002. Gibbs
    // energies of dissociation at one bar (kJ/mol). Equal H and D numbers.
    auto const h = isotopeGas(1. / 3);
    helmholtz::Eos const eos;
    constexpr double rho = 1.e-6, k = PhysicalConstants::boltzmann<double>();
    struct Reference {
        double t, minus, hd, dd;
    };
    for (auto const& [t, minus, hd, dd] : {Reference{1000, 41.663, 178.800, 174.005},
             Reference{3000, -89.057, -5.260, -22.130}, Reference{5000, -250.033, -190.198, -218.784}}) {
        SCOPED_TRACE(t);
        SahaState s{};
        ASSERT_TRUE(evaluateSaha(eos.tableView(), h, rho, t, s));
        double const p = 1 / (1 + 2 * std::exp(s.eta - rho / 0.1 + 13.59844 * PhysicalConstants::electronVolt<double>() / (k * t)));
        double const shared = (s.hdFraction + s.hdPlusFraction) / 2;
        double const x = 0.5 - shared - s.hMinusFraction - s.h2Fraction - s.h2PlusFraction -
            s.h3PlusFraction - (2 * s.h2dPlusFraction + s.hd2PlusFraction) / 3;
        double const y = 0.5 - shared - s.dMinusFraction - s.d2Fraction - s.d2PlusFraction -
            s.d3PlusFraction - (s.h2dPlusFraction + 2 * s.hd2PlusFraction) / 3;
        double const pressure = rho * PhysicalConstants::avogadro<double>() * k * t / (h.abar * 1.e6);
        auto const check = [&](double ratio, double gibbs) {
            EXPECT_NEAR(pressure * ratio * std::exp(1000 * gibbs / (static_cast<double>(1.e-7L * PhysicalConstants::gasConstant()) * t)), 1., 0.005);
        };
        check(y * (1 - p) * s.freeCharge / s.dMinusFraction, minus);
        check(2 * y * (1 - p) * x * p / s.hdPlusFraction, hd);
        check(2 * y * (1 - p) * y * p / s.d2PlusFraction, dd);
        if (t == 1000) {
            // Recover ratios of spin-inclusive ExoMol partition functions
            // (Bowesman et al. 2023, Table 12) from isotope exchange.
            constexpr double a = PhysicalConstants::hydrogenRelativeMass<double>(), b = PhysicalConstants::deuteriumRelativeMass<double>(), proton = PhysicalConstants::protonRelativeMass<double>();
            double const r = y / x;
            auto const exchange = [&](double fraction, double mass, double shift, int spin) {
                return fraction / s.h3PlusFraction * std::pow(mass, 1.5) *
                    std::exp(-shift * PhysicalConstants::wavenumberToKelvin<double>() / t) * spin / 8;
            };
            double const q1 = exchange(s.h2dPlusFraction / r, b / a * (2 * a + proton) /
                (a + b + proton), 383.6, 12);
            double const q2 = exchange(s.hd2PlusFraction / (r * r), b * b / (a * a) *
                (2 * a + proton) / (2 * b + proton), 800.3, 18);
            EXPECT_NEAR(q1 / (1548.9 / 245.78), 1., 0.02);
            EXPECT_NEAR(q2 / (3445.6 / 245.78), 1., 0.02);
        }
    }
}

TEST_F(HelmholtzLocalSaha, DeuteratedIonInventoryAndCache) {
    select("D-,HD+,D2+,H2D+,HD2+,D3+");
    auto& h = globalOptions.hydro;
    h.sahaH2 = h.sahaDeuterium = h.sahaHydrogenIons = true;
    h.useLocalSaha();
    auto const samples = stellar_eos::projectPlasma<double, 6>([](int i) {
        std::array<double, 6> values{};
        values[i] = 1;
        return values;
    });
    double const e = 1.;
    EXPECT_EQ(stellar_eos::fromEnergy(1., e, samples[1]).hdPlusFraction, 0.);
    h.sahaDeuteriumIons = true;
    for (int i : {1, 0, 2, 3, 4, 5}) {
        auto const state = stellar_eos::fromEnergy(1., e, samples[i]);
        EXPECT_GT(state.dMinusFraction, 0.);
        EXPECT_GT(state.d2PlusFraction, 0.);
        EXPECT_GT(state.d3PlusFraction, 0.);
        bool const mixed = i == 1 || i == 3 || i == 4;
        EXPECT_EQ(state.hdPlusFraction > 0, mixed);
        EXPECT_EQ(state.h2dPlusFraction > 0, mixed);
        EXPECT_EQ(state.hd2PlusFraction > 0, mixed);
    }
}

TEST(HelmholtzSahaHeliumHydrides, MassActionChargeAndInventories) {
    // Equal numbers of H and D. Per H+D nucleus there are 5/8 He nuclei.
    // K = n(He) n(p or d) / n(hydride) in cm^-3, independently evaluated
    // with CODATA constants and the direct sums in Engel et al., Table 5.
    struct Reference {
        double t, kh, kd;
    };
    auto h = mixture({{0.125, 1, 1}, {0.25, 2, 1}, {0.625, 4, 2}});
    h.sahaH2 = h.sahaDeuterium = h.sahaHeliumHydrides = true;
    helmholtz::Eos const eos;
    for (auto [t, kh, kd] : {Reference{1000, 9.97810e13, 7.66399e13},
             {3000, 1.87631e20, 1.81678e20}, {5000, 2.78056e21, 2.74726e21},
             {9000, 1.65889e22, 1.64521e22}, {24000, 0, 0}}) {
        SCOPED_TRACE(t);
        double const rho = t == 1000 ? 1.e-13 : 0.002;
        for (int mode : {0, 1, 2}) {
            SCOPED_TRACE(mode);
            h.sahaHydrogenIons = mode >= 1;
            h.sahaDeuteriumIons = mode == 2;
            SahaState s{};
            ASSERT_TRUE(evaluateSaha(eos.tableView(), h, rho, t, s));
            ASSERT_GT(s.hehPlusFraction, 0);
            ASSERT_GT(s.hedPlusFraction, 0);
            double const shared = (s.hdFraction + s.hdPlusFraction) / 2;
            double const x = 0.5 - shared - s.h2Fraction - s.h2PlusFraction - s.hMinusFraction -
                s.h3PlusFraction - (2 * s.h2dPlusFraction + s.hd2PlusFraction) / 3 - s.hehPlusFraction;
            double const y = 0.5 - shared - s.d2Fraction - s.d2PlusFraction - s.dMinusFraction -
                s.d3PlusFraction - (s.h2dPlusFraction + 2 * s.hd2PlusFraction) / 3 - s.hedPlusFraction;
            double const hydrides = s.hehPlusFraction + s.hedPlusFraction;
            ASSERT_GT(x, 0);
            ASSERT_GT(y, 0);
            ASSERT_LT(hydrides, 0.625);
            double const q = s.eta - rho / 0.1;
            double const beta = PhysicalConstants::electronVolt<double>() / (PhysicalConstants::boltzmann<double>() * t);
            double const p = 1 / (1 + 2 * std::exp(q + 13.59844 * beta));
            double const first = 2 * std::exp(-q - 24.58741 * beta);
            double const second = 0.5 * first * std::exp(-q - 54.41778 * beta);
            double const he = (0.625 - hydrides) / (1 + first + second);
            if (kh > 0) {
                double const scale = rho * PhysicalConstants::avogadro<double>() * 0.25 * he * p;
                EXPECT_NEAR(scale * x / (s.hehPlusFraction * kh), 1., 5.e-4);
                EXPECT_NEAR(scale * y / (s.hedPlusFraction * kd), 1., 5.e-4);
            }
            double const pairs = 0.5 * (s.h2PlusFraction + s.hdPlusFraction + s.d2PlusFraction);
            double const triples = (s.h3PlusFraction + s.h2dPlusFraction + s.hd2PlusFraction +
                s.d3PlusFraction) / 3;
            double const positive = (x + y) * p + he * (first + 2 * second) + pairs + triples + hydrides;
            double const negative = s.freeCharge * 1.625 + s.hMinusFraction + s.dMinusFraction;
            EXPECT_NEAR(positive / negative, 1., t == 1000 ? 1.e-5 : 1.e-9);
            double const lost = (s.h2Fraction + s.d2Fraction + s.hdFraction) / 2 +
                pairs + 2 * triples + hydrides;
            EXPECT_NEAR(h.abar / s.molecularWeight, 1 + s.freeCharge - lost / 1.625, 2.e-15);
        }
    }
}

TEST(HelmholtzSahaHeliumHydrides, ResponseAndLimitingMixtures) {
    helmholtz::Eos const eos;
    for (auto h : {mixture({{1., 4, 2}}), isotopeGas(1. / 3),
             mixture({{0.1, 1, 1}, {0.9, 4, 2}}), mixture({{0.1, 2, 1}, {0.9, 4, 2}}),
             mixture({{0.1, 1, 1}, {0.2, 2, 1}, {0.7, 4, 2}})}) {
        h.sahaH2 = h.sahaDeuterium = h.sahaHydrogenIons = h.sahaDeuteriumIons = true;
        SahaState off{}, on{};
        ASSERT_TRUE(evaluateSaha(eos.tableView(), h, 0.1, 9500., off));
        h.sahaHeliumHydrides = true;
        ASSERT_TRUE(evaluateSaha(eos.tableView(), h, 0.1, 9500., on));
        bool hydrogen = false, deuterium = false, helium = false;
        for (auto const& n : h.sahaMixture) {
            hydrogen |= n.mass == 1;
            deuterium |= n.mass == 2;
            helium |= n.charge == 2;
        }
        EXPECT_EQ(on.hehPlusFraction > 0, helium && hydrogen);
        EXPECT_EQ(on.hedPlusFraction > 0, helium && deuterium);
        if (!helium || !(hydrogen || deuterium)) {
            EXPECT_EQ(on.pressure.value, off.pressure.value);
            EXPECT_EQ(on.energy.value, off.energy.value);
            EXPECT_EQ(on.freeCharge, off.freeCharge);
            EXPECT_EQ(on.soundSquared, off.soundSquared);
        } else {
            checkMolecularResponse(h);
        }
    }
}

TEST_F(HelmholtzLocalSaha, HeliumHydrideCacheAndIsotopeLabels) {
    select("HeH+,HeD+");
    auto& h = globalOptions.hydro;
    h.sahaH2 = h.sahaDeuterium = true;
    h.useLocalSaha();
    auto const samples = stellar_eos::projectPlasma<double, 3>([](int i) {
        return i == 0 ? std::array{1., 0., 0.5} : std::array{0., 1., 0.5};
    });
    auto const original = stellar_eos::fromEnergy(1., 1., samples[2]);
    ASSERT_GT(original.pressure, 0);
    EXPECT_EQ(original.hehPlusFraction + original.hedPlusFraction, 0);
    h.sahaHeliumHydrides = true;
    for (int i : {2, 0, 1}) {
        auto const state = stellar_eos::fromEnergy(1., 1., samples[i]);
        EXPECT_EQ(state.hehPlusFraction > 0, i != 1);
        EXPECT_EQ(state.hedPlusFraction > 0, i != 0);
    }
    h.sahaHeliumHydrides = false;
    EXPECT_EQ(stellar_eos::fromEnergy(1., 1., samples[2]).pressure, original.pressure);
}

TEST(HelmholtzSahaLithiumHydrides, MassActionAndCharge) {
    // Equal H, D and Li inventories. Dissociation constants (cm^-3)
    // independently summed over the uncompressed rovibrational levels
    // with CODATA constants. LiX+ dissociates to Li+ and neutral X.
    struct Reference {
        double t, kh, kd, khPlus, kdPlus;
    };
    auto h = mixture({{0.1, 1, 1}, {0.2, 2, 1}, {0.7, 7, 3}});
    h.sahaH2 = h.sahaDeuterium = h.sahaLithiumHydrides = true;
    helmholtz::Eos const eos;
    for (auto [t, kh, kd, khPlus, kdPlus] : {
             Reference{1000., 1.00065371e11, 9.29139394e10, 4.17363497e21, 4.13661777e21},
             {3000., 1.26010660e19, 1.24848823e19, 2.97316159e22, 2.95420216e22},
             {5000., 4.27690738e20, 4.26267957e20, 6.76270605e22, 6.72076951e22},
             {9000., 4.31861564e21, 4.31703912e21, 1.69260771e23, 1.68222891e23}}) {
        SCOPED_TRACE(t);
        double const rho = t == 1000 ? 1.e-12 : 0.002;
        SahaState s{};
        ASSERT_TRUE(evaluateSaha(eos.tableView(), h, rho, t, s));
        double const pairs = s.lihFraction + s.lidFraction + s.lihPlusFraction + s.lidPlusFraction;
        double const x = 0.5 - s.h2Fraction - s.hdFraction / 2 - s.lihFraction - s.lihPlusFraction;
        double const y = 0.5 - s.d2Fraction - s.hdFraction / 2 - s.lidFraction - s.lidPlusFraction;
        ASSERT_GT(x, 0);
        ASSERT_GT(y, 0);
        ASSERT_LT(pairs, 0.5);
        double const q = s.eta - rho / 0.1;
        double const beta = PhysicalConstants::electronVolt<double>() / (PhysicalConstants::boltzmann<double>() * t);
        double const proton = 1 / (1 + 2 * std::exp(q + 13.59844 * beta));
        // Higher lithium ionization stages are negligible at these temperatures.
        double const ratio = 0.5 * std::exp(-q - 5.39172 * beta);
        double const li = (0.5 - pairs) / (1 + ratio);
        double const scale = rho * PhysicalConstants::avogadro<double>() * 0.2 * li * (1 - proton);
        EXPECT_NEAR(scale * x / (s.lihFraction * kh), 1., 5.e-4);
        EXPECT_NEAR(scale * y / (s.lidFraction * kd), 1., 5.e-4);
        EXPECT_NEAR(scale * x * ratio / (s.lihPlusFraction * khPlus), 1., 5.e-4);
        EXPECT_NEAR(scale * y * ratio / (s.lidPlusFraction * kdPlus), 1., 5.e-4);
        double const hCharge = (x + y) * proton;
        double const liCharge = li * ratio + s.lihPlusFraction + s.lidPlusFraction;
        EXPECT_NEAR((hCharge + liCharge) / (1.5 * s.freeCharge), 1., 1.e-8);
        double const energy = 0.2 * PhysicalConstants::avogadro<double>() * PhysicalConstants::electronVolt<double>() *
            (13.59844 * hCharge + 5.39172 * liCharge);
        EXPECT_NEAR(s.ionizationEnergy / energy, 1., 1.e-8);
        double const lost = (s.h2Fraction + s.d2Fraction + s.hdFraction) / 2 + pairs;
        EXPECT_NEAR(h.abar / s.molecularWeight, 1 + s.freeCharge - lost / 1.5, 2.e-15);
    }
}

TEST(HelmholtzSahaLithiumHydrides, CoupledResponseAndMissingElements) {
    helmholtz::Eos const eos;
    for (auto h : {mixture({{1., 7, 3}}), gas(),
             mixture({{0.1, 1, 1}, {0.9, 7, 3}}), mixture({{0.1, 2, 1}, {0.9, 7, 3}}),
             mixture({{0.1, 1, 1}, {0.2, 2, 1}, {0.35, 4, 2}, {0.35, 7, 3}}),
             mixture({{0.749, 1, 1}, {0.001, 2, 1}, {0.249999999, 4, 2}, {1.e-9, 7, 3}})}) {
        h.sahaH2 = h.sahaDeuterium = h.sahaHydrogenIons = h.sahaDeuteriumIons = true;
        h.sahaHeliumHydrides = true;
        SahaState off{}, on{};
        ASSERT_TRUE(evaluateSaha(eos.tableView(), h, 0.1, 9500., off));
        h.sahaLithiumHydrides = true;
        ASSERT_TRUE(evaluateSaha(eos.tableView(), h, 0.1, 9500., on));
        bool hydrogen = false, deuterium = false, lithium = false;
        for (auto const& n : h.sahaMixture) {
            hydrogen |= n.mass == 1;
            deuterium |= n.mass == 2;
            lithium |= n.charge == 3;
        }
        EXPECT_EQ(on.lihFraction > 0, lithium && hydrogen);
        EXPECT_EQ(on.lihPlusFraction > 0, lithium && hydrogen);
        EXPECT_EQ(on.lidFraction > 0, lithium && deuterium);
        EXPECT_EQ(on.lidPlusFraction > 0, lithium && deuterium);
        if (!lithium || !(hydrogen || deuterium)) {
            EXPECT_EQ(on.pressure.value, off.pressure.value);
            EXPECT_EQ(on.energy.value, off.energy.value);
            EXPECT_EQ(on.freeCharge, off.freeCharge);
            EXPECT_EQ(on.soundSquared, off.soundSquared);
        } else {
            checkMolecularResponse(h);
        }
    }
}

TEST_F(HelmholtzLocalSaha, LithiumHydrideLabelsAndCache) {
    select("LiH,LiD,LiH+,LiD+");
    auto& h = globalOptions.hydro;
    h.sahaH2 = h.sahaDeuterium = true;
    h.useLocalSaha();
    auto const samples = stellar_eos::projectPlasma<double, 4>([](int i) {
        std::array<double, 4> values{};
        values[i] = 1;
        return values;
    });
    auto const original = stellar_eos::fromEnergy(1., 1., samples[0]);
    ASSERT_GT(original.pressure, 0);
    EXPECT_EQ(original.lihFraction + original.lihPlusFraction, 0);
    h.sahaLithiumHydrides = true;
    for (int i : {0, 1, 2, 3}) {
        auto const state = stellar_eos::fromEnergy(1., 1., samples[i]);
        EXPECT_EQ(state.lihFraction > 0, i % 2 == 0);
        EXPECT_EQ(state.lihPlusFraction > 0, i % 2 == 0);
        EXPECT_EQ(state.lidFraction > 0, i % 2 == 1);
        EXPECT_EQ(state.lidPlusFraction > 0, i % 2 == 1);
    }
    h.sahaLithiumHydrides = false;
    EXPECT_EQ(stellar_eos::fromEnergy(1., 1., samples[0]).pressure, original.pressure);
}

TEST(HelmholtzSahaHD, DissociationAndIsotopeExchange) {
    // Equal H and D inventories. NIST-JANAF standard formation Gibbs
    // energies (kJ/mol at 1 bar), tables H-001, D-001 and D-005.
    auto h = mixture({{1. / 3, 1, 1}, {2. / 3, 2, 1}});
    h.sahaH2 = h.sahaDeuterium = true;
    helmholtz::Eos const eos;
    struct Reference {
        double t, h, d, hd;
    };
    for (auto const& ref : {Reference{2000, 106.760, 108.155, -11.505},
             {3000, 46.007, 46.949, -17.299}, {4000, -15.541, -14.863, -23.093},
             {5000, -77.412, -76.910, -28.902}, {6000, -139.368, -138.997, -34.740}}) {
        SCOPED_TRACE(ref.t);
        auto const equilibrium = [&](double gibbs) {
            return 1.e6 / (PhysicalConstants::boltzmann<double>() * ref.t) * std::exp(-1000 * gibbs / (static_cast<double>(1.e-7L * PhysicalConstants::gasConstant()) * ref.t));
        };
        double const n = equilibrium(2 * ref.h);
        SahaState s{};
        ASSERT_TRUE(evaluateSaha(eos.tableView(), h, n * h.abar / PhysicalConstants::avogadro<double>(), ref.t, s));
        double const x = 0.5 - s.h2Fraction - 0.5 * s.hdFraction;
        double const y = 0.5 - s.d2Fraction - 0.5 * s.hdFraction;
        ASSERT_GT(x, 0);
        ASSERT_GT(y, 0);
        double const a = 1 - s.freeCharge / (x + y);
        double const scale = 2 * n * a * a;
        EXPECT_NEAR(scale * x * x / s.h2Fraction / equilibrium(2 * ref.h), 1., 0.025);
        EXPECT_NEAR(scale * y * y / s.d2Fraction / equilibrium(2 * ref.d), 1., 0.025);
        EXPECT_NEAR(scale * x * y / s.hdFraction / equilibrium(ref.h + ref.d - ref.hd), 1., 0.025);
        double const exchange = s.hdFraction * s.hdFraction / (s.h2Fraction * s.d2Fraction);
        EXPECT_NEAR(exchange * std::exp(2000 * ref.hd / (static_cast<double>(1.e-7L * PhysicalConstants::gasConstant()) * ref.t)), 1., 0.015);
        EXPECT_NEAR(h.abar / s.molecularWeight, 0.5 * (1 + x + y) + s.freeCharge, 1.e-14);
    }
}

TEST(HelmholtzSahaHD, PureAndTraceInventories) {
    helmholtz::Eos const eos;
    auto const eval = [&](Hydro h, double t) {
        h.sahaH2 = h.sahaDeuterium = true;
        SahaState s{};
        EXPECT_TRUE(evaluateSaha(eos.tableView(), h, 1.e-4, t, s));
        return s;
    };
    auto const pure = mixture({{1, 2, 1}});
    auto const cold = eval(pure, 1000.);
    EXPECT_EQ(cold.h2Fraction, 0.);
    EXPECT_EQ(cold.hdFraction, 0.);
    EXPECT_GT(cold.d2Fraction, 0.99999);
    EXPECT_NEAR(cold.molecularWeight, 4., 1.e-5);
    auto const hot = eval(pure, 1.e6);
    EXPECT_LT(hot.d2Fraction, 1.e-9);
    EXPECT_GT(hot.freeCharge, 0.9999);
    for (double trace : {2.e-5, 1.e-18}) {
        // The isotope inventories must remain distinct below roundoff in H+D.
        auto const d = eval(mixture({{1 - trace, 1, 1}, {trace, 2, 1}}), 1000.);
        auto const h = eval(mixture({{trace, 1, 1}, {1 - trace, 2, 1}}), 1000.);
        EXPECT_GT(d.d2Fraction, 0.);
        EXPECT_GT(h.h2Fraction, 0.);
        EXPECT_NEAR((d.d2Fraction + 0.5 * d.hdFraction) * (2 - trace) / trace, 1., 1.e-6);
        EXPECT_NEAR((h.h2Fraction + 0.5 * h.hdFraction) * (1 + trace) / (2 * trace), 1., 1.e-6);
    }
}

TEST_F(HelmholtzLocalSaha, DeuteriumProjectionAndCache) {
    select("HD,D2,D+,H-2,H2,{{0.3,D},{0.7,He-4}}");
    auto& h = globalOptions.hydro;
    h.sahaH2 = h.sahaDeuterium = true;
    h.useLocalSaha();
    auto const samples = stellar_eos::projectPlasma<double, 6>([](int s) {
        std::array<double, 6> values{};
        values[s] = 1;
        return values;
    });
    constexpr double mass = PhysicalConstants::deuteriumRelativeMass<double>();
    auto const count = [&](int i, bool d) {
        for (auto const& e : samples[i].elements)
            if (e.charge == 1 && e.deuterium == d)
                return e.number;
        return -1.;
    };
    EXPECT_DOUBLE_EQ(count(0, true), 1 / (1.008 + mass));
    EXPECT_DOUBLE_EQ(count(0, false), count(0, true));
    for (int i : {1, 2, 3}) {
        EXPECT_DOUBLE_EQ(count(i, true), 1 / mass);
        EXPECT_EQ(count(i, false), 0.);
    }
    EXPECT_EQ(count(4, true), 0.);
    EXPECT_DOUBLE_EQ(count(5, true), 0.3 / mass);
    auto fixed = mixture({{1.008 / (1.008 + mass), 1.008, 1}, {mass / (1.008 + mass), mass, 1}});
    fixed.sahaH2 = fixed.sahaDeuterium = true;
    helmholtz::Eos const eos;
    SahaState expected{};
    ASSERT_TRUE(evaluateSaha(eos.tableView(), fixed, h.densityUnit, 3500., expected));
    double const e = expected.energy.value / (h.velocityUnit * h.velocityUnit);
    auto const local = stellar_eos::fromEnergy(1., e, samples[0]);
    EXPECT_NEAR(local.temperature, 3500., 1.e-5);
    EXPECT_NEAR(local.hdFraction, expected.hdFraction, 1.e-9);
    EXPECT_GT(local.hdFraction, 0.4);
    EXPECT_GT(local.d2Fraction, 0.1);
    h.sahaDeuterium = false;
    auto const pooled = stellar_eos::fromEnergy(1., e, samples[0]);
    EXPECT_EQ(pooled.hdFraction, 0.);
    EXPECT_EQ(pooled.d2Fraction, 0.);
    EXPECT_GT(pooled.h2Fraction, local.h2Fraction);
}

TEST_F(HelmholtzLocalSaha, MolecularHydrogenDependsOnNucleiAndThermalState) {
    select("H,H2,H+,He-4");
    auto& h = globalOptions.hydro;
    h.sahaH2 = true;
    auto const samples = stellar_eos::projectPlasma<double, 4>([](int s) {
        return std::array{double(s == 0), double(s == 1), double(s == 2), double(s == 3)};
    });
    auto fixed = mixture({{0.25, 1.008, 1}, {0.75, 1.008, 1}});
    fixed.sahaH2 = true;
    helmholtz::Eos const eos;
    SahaState reference{};
    ASSERT_TRUE(evaluateSaha(eos.tableView(), fixed, h.densityUnit, 5000., reference));
    ASSERT_GT(reference.h2Fraction, 0.4);
    ASSERT_LT(reference.h2Fraction, 0.6);
    double const energy = reference.energy.value / (h.velocityUnit * h.velocityUnit);
    for (int i = 0; i < 3; ++i) {
        auto const gas = stellar_eos::fromEnergy(1., energy, samples[i]);
        EXPECT_NEAR(gas.temperature, 5000., 1.e-5);
        EXPECT_NEAR(gas.h2Fraction, reference.h2Fraction, 1.e-9);
        EXPECT_NEAR(gas.molecularWeight, reference.molecularWeight, 1.e-9);
    }
    h.sahaH2 = false;
    auto const atomic = stellar_eos::fromEnergy(1., energy, samples[2]);
    EXPECT_EQ(atomic.h2Fraction, 0.);
    EXPECT_GT(atomic.temperature, 5000.);
    auto const he = stellar_eos::fromEnergy(1., energy, samples[3]);
    h.sahaH2 = true;
    auto const helium = stellar_eos::fromEnergy(1., energy, samples[3]);
    EXPECT_EQ(helium.h2Fraction, 0.);
    EXPECT_GT(helium.pressure, 0.);
    EXPECT_EQ(helium.pressure, he.pressure);
}

#include "saha_oxygen.ipp"
#include "saha_carbon.ipp"
#include "saha_methylene.ipp"

}    // namespace
