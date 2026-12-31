#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <stdexcept>

#include <gtest/gtest.h>

#include "physical_constants.hpp"
#include "abel.hpp"

namespace {
using namespace abel;

double hydrogen(Densities const& n) {
    return n[H] + n[Hp] + n[Hm] + 2. * (n[H2] + n[H2p]);
}

double helium(Densities const& n) {
    return n[He] + n[Hep] + n[Hepp];
}

double charge(Densities const& n) {
    return n[Hp] + n[H2p] + n[Hep] + 2. * n[Hepp] - n[Hm] - n[electron];
}

TEST(Abel, AppendixACoefficients) {
    // Independent direct-power evaluation of Tables 1-3 on both sides of
    // every branch. The k13 denominator is outside the exponential.
    std::array<double, 19> const cold{0., 4.34500009945561e-12, 0., 4.00296812233990e-12, 0.,
        2.45964135569168e-11, 3.01637429878247e-16, 1.428e-9, 5.32142907107745e-19, 6.4e-10,
        2.32319705429732e-158, 1.40318980751599e-157, 7.06783297499056e-89, 2.16800979797645e-22,
        3.80279745691019e-12, 4.04145188432738e-8, 9.88615537477331e-10, 1.e-8,
        2.88675134594813e-7};
    std::array<double, 19> const hot{4.99440021402018e-10, 1.23462696546652e-13,
        1.76562627955327e-11, 1.70136058232125e-13, 9.13104876387786e-15, 6.11996657962809e-13,
        5.90331954278192e-15, 2.85882153672728e-9, 5.78713926902942e-16, 6.4e-10,
        8.39793839732853e-11, 1.62418402946931e-9, 5.60449979119707e-11, 2.47404282689577e-7,
        5.66055019376052e-9, 3.13049516849971e-9, 8.06113264092644e-11, 3.54288232666296e-10,
        2.23606797749979e-8};
    auto const low = rates(300.);
    auto const high = rates(50000.);
    for (std::size_t i = 0; i < cold.size(); ++i) {
        SCOPED_TRACE(i + 1);
        EXPECT_NEAR(low.collision[i], cold[i], 2.e-12 * cold[i]);
        EXPECT_NEAR(high.collision[i], hot[i], 2.e-12 * hot[i]);
    }
    EXPECT_EQ(low.photo, PhotoRates{});
    for (double t : {1., 617., 1000., 4000., 6000., 1.e8}) {
        for (double x : rates(t).collision) {
            EXPECT_TRUE(x >= 0. && std::isfinite(x));
        }
    }
}

TEST(Abel, PhotoThresholdsAndFluxUnits) {
    auto const single = [](double e, double ratio = 0.) {
        return photoRates(std::array{PhotonBin{e, 1.}}, 0., ratio);
    };
    EXPECT_EQ(single(0.755), PhotoRates{});
    EXPECT_GT(single(1.)[3], 0.);
    EXPECT_EQ(single(2.64)[5], 0.);
    EXPECT_DOUBLE_EQ(single(11.05)[5], 7.401e-18);
    EXPECT_EQ(single(13.59)[0], 0.);
    EXPECT_DOUBLE_EQ(single(13.6)[0], 6.30e-18);
    EXPECT_LT(single(27.2)[0], single(13.6)[0]);
    EXPECT_EQ(single(24.59)[1], 0.);
    EXPECT_DOUBLE_EQ(single(24.6)[1], 7.42e-18);
    EXPECT_DOUBLE_EQ(single(54.4)[2], 1.575e-18);
    EXPECT_EQ(single(15.41)[4], 0.);
    EXPECT_NEAR(single(16.)[4], 5.2e-18, 1.e-31);
    EXPECT_NEAR(single(17.)[4], 9.e-18, 1.e-31);
    EXPECT_GT(single(18.)[4], 0.);
    EXPECT_EQ(single(30.)[6], 0.);
    EXPECT_GT(single(60.)[6], 0.);
    EXPECT_EQ(single(90.)[6], 0.);
    EXPECT_EQ(single(14.5)[8], 0.);
    EXPECT_GT(single(14.5, 3.)[8], 0.);
    EXPECT_DOUBLE_EQ(single(14.5, 1.e-17)[8], 2.e-17 * single(14.5, 1.)[8]);
    EXPECT_GT(single(17.)[8], 0.);
    EXPECT_EQ(single(17.8)[8], 0.);
    auto const sum = photoRates(std::array{PhotonBin{17., 2.}, PhotonBin{60., 3.}}, 1.e-21, 0.);
    EXPECT_DOUBLE_EQ(sum[7], 1.1e-13);
    for (std::size_t i = 0; i < sum.size(); ++i) {
        if (i != 7) {
            EXPECT_NEAR(sum[i], 2. * single(17.)[i] + 3. * single(60.)[i], 1.e-14 * sum[i]);
        }
    }
}

TEST(Abel, EachChannelConservesNucleiAndCharge) {
    // Distinct prime densities distinguish all possible reactant pairs.
    Densities const n{2., 3., 5., 7., 11., 13., 17., 19., 23.};
    struct Product {
        Species species;
        double production;
    };
    Product const expected[] = {{Hp, 46}, {H, 69}, {Hep, 299}, {He, 391}, {Hepp, 391}, {Hep, 437},
        {Hm, 46}, {H2, 10}, {H2p, 6}, {H2, 22}, {H2p, 21}, {H, 322}, {H, 28}, {H, 115}, {H, 10},
        {H, 30}, {H2p, 15}, {H, 506}, {H2, 55}, {Hp, 2}, {Hep, 13}, {Hepp, 17}, {H, 5}, {H2p, 7},
        {Hp, 11}, {Hp, 22}, {H, 14}, {H, 14}};
    for (std::size_t i = 0; i < std::size(expected); ++i) {
        SCOPED_TRACE(i + 1);
        Rates k{};
        if (i < 19) {
            k.collision[i] = 1.;
        } else {
            k.photo[i - 19] = 1.;
        }
        auto const change = source(n, k);
        EXPECT_EQ(hydrogen(change), 0.);
        EXPECT_EQ(helium(change), 0.);
        EXPECT_EQ(charge(change), 0.);
        EXPECT_EQ(change[expected[i].species], expected[i].production);
    }
}

TEST(Abel, RecombinationAndPhotodissociation) {
    Rates k{};
    k.collision[1] = 2.e-12;
    Densities n{};
    n[Hp] = n[electron] = 2.;
    auto const recombined = advance(n, k, 5.e11, 1.e-6);
    EXPECT_NEAR(recombined[Hp], 2. / 3., 2.e-6);
    EXPECT_NEAR(recombined[electron], 2. / 3., 2.e-6);
    EXPECT_NEAR(hydrogen(recombined), 2., 2.e-13);

    k = {};
    k.photo[7] = 1.e-12;
    k.photo[8] = 2.e-12;
    n = {};
    n[H2] = 1.;
    auto const split = advance(n, k, 5.e11, 1.e-6);
    EXPECT_NEAR(split[H2], std::exp(-1.5), 1.e-6);
    EXPECT_NEAR(split[H], 2. * (1. - std::exp(-1.5)), 2.e-6);
    EXPECT_EQ(split[electron], 0.);
}

TEST(Abel, StiffRecombiningGas) {
    Densities const n{0.9, 0.1, 0., 0., 0., 0.06, 0.01, 0.01, 0.13};
    // Independent SciPy Radau integration of the expanded rate equations,
    // 300 K, 10^13 s, rtol 2e-11, atol 1e-23 cm^-3.
    Densities const reference{0.9843032486416491, 0.015581535670835823, 2.824792134562274e-9,
        5.760636874865735e-5, 6.261351126436024e-11, 0.07603586648560721, 0.003963862099608156,
        2.714147849701298e-7, 0.019545937837835127};
    auto const final = advance(n, rates(300.), 1.e13, 1.e-6);
    for (std::size_t i = 0; i < count; ++i) {
        EXPECT_NEAR(final[i], reference[i], 2.e-5 * reference[i]) << i;
    }
    for (double t : {1., 300., 1.e4, 5.e4, 1.e8}) {
        auto const out = advance(n, rates(t), 1.e13);
        for (double value : out) {
            EXPECT_GE(value, 0.);
        }
        EXPECT_NEAR(hydrogen(out), hydrogen(n), 2.e-13);
        EXPECT_NEAR(helium(out), helium(n), 2.e-14);
        EXPECT_NEAR(charge(out), 0., 2.e-13);
    }
}

TEST(Abel, IrradiatedGasPreservesElementTotalsOverManyIonizationTimes) {
    Densities const n{0.92, 0., 0., 0., 0., 0.08};
    EXPECT_EQ(advance(n, rates(1.), 1.e15), n);
    PhotoRates photo;
    photo.fill(1.e-9);
    auto const final = advance(n, rates(1., photo), 1.e15);
    EXPECT_GT(final[Hp], 0.);
    EXPECT_GT(final[Hepp], 0.);
    EXPECT_GT(final[H2], 0.);
    EXPECT_NEAR(hydrogen(final), hydrogen(n), 2.e-13);
    EXPECT_NEAR(helium(final), helium(n), 2.e-14);
    EXPECT_NEAR(charge(final), 0., 2.e-13);
}

TEST(Abel, SpeciesMajorFieldsAndChargeBalance) {
    auto const composition = chemistry::Composition::parse("He,H2+,H,H-,He++,H2,H+,He+");
    Network const network(composition);
    std::array<double, 16> species{};
    double constexpr amu = PhysicalConstants::atomicMass<double>();
    Densities const initial{0.6, 0.1, 0.01, 0.12, 0.025, 0.06, 0.01, 0.01, 0.145};
    std::array<Species, 8> const order{He, H2p, H, Hm, Hepp, H2, Hp, Hep};
    for (std::size_t i = 0; i < order.size(); ++i) {
        species[2 * i] = 1.;
        species[2 * i + 1] = initial[order[i]] * (composition[i][0].particle.mass() * amu);
    }
    auto const before = species;
    auto const input = network.densities(species, 1);
    for (std::size_t i = 0; i < count; ++i) {
        EXPECT_NEAR(input[i], initial[i], 1.e-16);
    }
    auto const k = rates(3500.);
    network.advance(species, 1, k, 0.);
    EXPECT_EQ(species, before);
    auto const expected = abel::advance(input, k, 1.e8);
    network.advance(species, 1, k, 1.e8);
    auto const result = network.densities(species, 1);
    for (std::size_t i = 0; i < count; ++i) {
        EXPECT_NEAR(result[i], expected[i], 2.e-14);
    }
    EXPECT_LT(result[Hm], input[Hm]);
    for (std::size_t i = 0; i < order.size(); ++i) {
        EXPECT_EQ(species[2 * i], before[2 * i]);
    }
}

TEST(Abel, RejectBadInputWithoutChangingFields) {
    using chemistry::Composition;
    EXPECT_THROW(Network(Composition::parse("H,He")), std::invalid_argument);
    EXPECT_THROW(Network(Composition::parse("H,H-,H+,H2,H2+,He,He+,He+")), std::invalid_argument);
    EXPECT_THROW(Network(Composition::parse("H,H-,H+,H2,H2+,He,He+,{{.5,He++},{.5,H}}")),
        std::invalid_argument);
    EXPECT_THROW(rates(0.), std::invalid_argument);
    EXPECT_THROW(rates(1.1e8), std::invalid_argument);
    EXPECT_THROW(rates(300., {-1.}), std::invalid_argument);
    EXPECT_THROW(photoRates(std::array{PhotonBin{1., -1.}}, 0., 0.), std::invalid_argument);
    EXPECT_THROW(photoRates({}, -1., 0.), std::invalid_argument);
    EXPECT_THROW(photoRates({}, 0., -1.), std::invalid_argument);
    Network const network(Composition::parse("H,H+,H-,H2,H2+,He,He+,He++"));
    std::array<double, 8> species{};
    species[Hm] = 1.e-24;
    EXPECT_THROW(network.densities(species, 0), std::invalid_argument);
    species[Hp] = 2.e-24;
    auto const before = species;
    EXPECT_THROW(network.advance(species, 1, {}, 1.), std::invalid_argument);
    EXPECT_THROW(network.advance(species, 0, {}, -1.), std::invalid_argument);
    Rates k{};
    k.photo[0] = std::numeric_limits<double>::max();
    EXPECT_THROW(source({2.}, k), std::overflow_error);
    k.collision[0] = std::numeric_limits<double>::quiet_NaN();
    EXPECT_THROW(network.advance(species, 0, k, 1.), std::invalid_argument);
    EXPECT_THROW(network.advance(species, 0, {}, 1., 0.), std::invalid_argument);
    EXPECT_EQ(species, before);
}
}    // namespace

// Independent cgs normalizations, including the high- and low-T molecular branches.
TEST(AbelThermal, AtomicAndMolecularCooling) {
    using namespace abel;
    Densities n{};
    n[Hp] = n[electron] = 2.;
    auto const hot = thermalRates(n, 1.e6);
    EXPECT_NEAR(hot.recombination, 4. * 8.70e-27 * 1.e3 * std::pow(1.e3, -0.2) / 2., 1.e-38);
    EXPECT_NEAR(hot.bremsstrahlung, 4. * 1.43e-24 * (1.1 + 0.34 * std::exp(-1. / 12.)), 1.e-38);
    EXPECT_EQ(hot.excitation, 0.);
    EXPECT_EQ(hot.ionization, 0.);
    constexpr double cmb = 2.73;
    double const background = PhysicalConstants::radiationConstant<double>() * std::pow(cmb, 4);
    double const perElectron = 4 * PhysicalConstants::thomsonCrossSection<double>() * background *
        PhysicalConstants::boltzmann<double>() * (1.e6 - cmb) /
        (PhysicalConstants::electronMass<double>() * PhysicalConstants::speedOfLight<double>());
    EXPECT_NEAR(hot.compton, 2. * perElectron, 1.e-43);
    EXPECT_LT(thermalRates(n, 10., environment({}, 0., 0., 10.)).compton, 0.);
    n = {};
    n[H] = 1.;
    n[H2] = 0.01;
    EXPECT_NEAR(thermalRates(n, 500.).lines, 9.163532831186513e-27, 1.e-40);
    EXPECT_NEAR(thermalRates(n, 5000.).lines, 3.8754669066439104e-25, 1.e-35);
    n[H2p] = n[Hm] = 0.01;
    EXPECT_NEAR(thermalRates(n, 500.).formation,
        (0.01 * PhysicalConstants::electronVolt<double>()) * (3.53 * 1.428e-9 + 1.83 * 6.4e-10), 1.e-37);
}

TEST(AbelThermal, ThresholdsAndExcessEnergy) {
    using namespace abel;
    auto const edge = environment(std::array{PhotonBin{13.6, 1.e8}}, 0., 3.);
    EXPECT_GT(edge.photo[0], 0.);
    EXPECT_EQ(edge.heating[0], 0.);
    auto const field = environment(std::array{PhotonBin{60., 1.e7}}, 2.e-21, 3.);
    for (int i = 0; i < 3; ++i) {
        double const threshold = std::array{13.6, 24.6, 54.4}[i];
        EXPECT_NEAR(field.heating[i] / field.photo[i], (60. - threshold) * PhysicalConstants::electronVolt<double>(), 1.e-25);
    }
    EXPECT_DOUBLE_EQ(field.heating[3], 6.4e-13 * field.photo[7]);
    auto const para = environment(std::array{PhotonBin{15., 1.e7}}, 0., 0.);
    EXPECT_NEAR(para.heating[3] / para.photo[8], (15. - 14.675) * PhysicalConstants::electronVolt<double>(), 1.e-27);
}

TEST(AbelThermal, CoupledPhotoionizationAndRollback) {
    using namespace abel;
    Densities n{};
    n[H] = 1.e-8;
    double u = 1.5 * n[H] * PhysicalConstants::boltzmann<double>() * 500.;
    double const start = u;
    auto const field = environment(std::array{PhotonBin{20., 1.e9}}, 0., 3.);
    advanceThermal(n, u, 5. / 3., 0.1 / field.photo[0], field, 1.e-6);
    double const ionized = 1.e-8 * (-std::expm1(-0.1));
    EXPECT_NEAR(n[Hp], ionized, 2.e-15);
    EXPECT_NEAR(n[electron], ionized, 2.e-15);
    EXPECT_NEAR(u - start, 6.4 * PhysicalConstants::electronVolt<double>() * ionized, 2.e-26);
    auto const previous = n;
    double const saved = u;
    EXPECT_THROW(advanceThermal(n, u, 5. / 3., -1.), std::invalid_argument);
    EXPECT_EQ(n, previous);
    EXPECT_EQ(u, saved);
}

TEST(AbelThermal, RecombiningHeliumAtVariableTemperature) {
    // Reference from independent SciPy Radau integration of the He, He+,
    // He++ and energy equations with the current constants, rtol = 1e-11.
    // Reproduce with tests/reference_abel_helium.py.
    abel::Densities n{};
    n[abel::He] = n[abel::Hepp] = 0.25;
    n[abel::Hep] = 0.5;
    n[abel::electron] = 1.;
    double u = 3. * PhysicalConstants::boltzmann<double>() * 1.e5;
    abel::advanceThermal(n, u, 5. / 3., 3.e10, {}, 1.e-6);
    EXPECT_NEAR(n[abel::He], 0.01947194208077629, 6.e-8);
    EXPECT_NEAR(n[abel::Hep], 0.7301664689564136, 6.e-8);
    EXPECT_NEAR(n[abel::Hepp], 0.2503615889628096, 5.e-9);
    EXPECT_NEAR(u, 2.525775273245792e-11, 4.e-18);
    EXPECT_NEAR(n[abel::He] + n[abel::Hep] + n[abel::Hepp], 1., 2.e-13);
    EXPECT_NEAR(n[abel::Hep] + 2. * n[abel::Hepp], n[abel::electron], 2.e-13);
}
