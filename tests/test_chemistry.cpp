#include <array>
#include <cstddef>
#include <experimental/simd>
#include <limits>
#include <stdexcept>
#include <string>

#include <gtest/gtest.h>

#include "chemistry.hpp"
#include "euler_state.hpp"
#include "stellar_composition.hpp"

namespace {

using chemistry::Composition;
using chemistry::Nuclide;
using chemistry::Particle;

TEST(Chemistry, MixturesUseMassFractionsAndKeepFieldOrder) {
    auto const c =
        Composition::parse(" { {{0.25, Oxygen}, {0.5,C}, {0.25,o}, {0,iron}}, {HELIUM}, H2, Og } ");
    ASSERT_EQ(c.size(), 4u);
    ASSERT_EQ(c[0].size(), 2u);
    EXPECT_EQ(c[0][0].massFraction, .5);
    EXPECT_EQ(c[0][0].particle.nuclide(), (Nuclide{6, 0}));
    EXPECT_EQ(c[0][1].particle.nuclide(), (Nuclide{8, 0}));
    EXPECT_EQ(c[1][0].particle.nuclide(), (Nuclide{2, 0}));
    EXPECT_EQ(c[2][0].particle.symbol(), "H2");
    EXPECT_EQ(c[3][0].particle.nuclide(), (Nuclide{118, 0}));
    EXPECT_EQ(c.format(), "{{0.5,C},{0.5,O}},He,H2,Og");
    EXPECT_EQ(Composition::parse(c.format()), c);
    EXPECT_NE(Composition::parse("H,He"), Composition::parse("He,H"));
    EXPECT_EQ(Composition::parse("{{1,Aluminum}}"), Composition::parse("Al"));
    EXPECT_EQ(Composition::parse("{{1,H},{5.e-13,Hydrogen}}").format(), "H");
    EXPECT_THROW(c[4], std::out_of_range);
    EXPECT_THROW(c.metadata(3), std::invalid_argument);
    EXPECT_TRUE(Composition{}.metadata(3).empty());
}

TEST(Chemistry, RoundTripTraceAmountsAndManyFields) {
    std::string spec = "{{0.99999999999999,He},{1e-14,Fe}}";
    for (int i = 0; i < 256; ++i) {
        spec += ",H2";
    }
    auto const c = Composition::parse(spec);
    ASSERT_EQ(c.size(), 257u);
    EXPECT_EQ(c[0][1].massFraction, 1.e-14);
    EXPECT_EQ(Composition::parse(c.format()), c);
}

TEST(Chemistry, MoleculesAndIsotopesHaveDistinctIdentities) {
    auto const hydrogen = Particle::parse("H");
    auto const h2 = Particle::parse("H2");
    auto const d = Particle::parse("D");
    EXPECT_EQ(d, Particle::parse("H-2"));
    EXPECT_EQ(d.nuclide(), (Nuclide{1, 2}));
    EXPECT_EQ(hydrogen.nuclide(), (Nuclide{1, 0}));
    EXPECT_EQ(Particle::parse("H-1").nuclide(), (Nuclide{1, 1}));
    EXPECT_EQ(Particle::parse("neutron").nuclide(), (Nuclide{0, 1}));
    EXPECT_EQ(Particle::parse("Ni-56").nuclide(), (Nuclide{28, 56}));
    EXPECT_FALSE(h2.nuclide());
    EXPECT_FALSE(Particle::parse("H+").nuclide());
    EXPECT_EQ(Particle::parse("He++").charge(), 2);
    EXPECT_EQ(Particle::parse("H-").charge(), -1);
    EXPECT_EQ(Particle::parse("H2+").charge(), 1);
    EXPECT_EQ(Particle::parse("D-").charge(), -1);
    for (auto name : {"HD+", "D2+", "H2D+", "HD2+", "D3+", "HeH+", "HeD+", "LiH+", "LiD+",
             "CO+", "OH+", "H2O+", "H3O+", "OD+", "HDO+", "D2O+", "H2DO+", "HD2O+", "D3O+",
             "HCO+", "DCO+", "HOC+", "DOC+", "CH+", "CD+", "CH2+", "CHD+", "CD2+"}) {
        EXPECT_EQ(Particle::parse(name).charge(), 1);
        EXPECT_FALSE(Particle::parse(name).nuclide());
    }
    EXPECT_EQ(Particle::parse("LiD").charge(), 0);
    EXPECT_DOUBLE_EQ(Particle::parse("LiD").mass(), Particle::parse("Li").mass() + d.mass());
    EXPECT_DOUBLE_EQ(Particle::parse("LiD+").mass(), Particle::parse("LiD").mass());
    EXPECT_DOUBLE_EQ(Particle::parse("LiH+").mass(), Particle::parse("LiH").mass());
    EXPECT_DOUBLE_EQ(Particle::parse("HeD+").mass(), Particle::parse("He").mass() + d.mass());
    EXPECT_DOUBLE_EQ(Particle::parse("HD2+").mass(), hydrogen.mass() + 2 * d.mass());
    EXPECT_DOUBLE_EQ(h2.mass(), 2 * hydrogen.mass());
    EXPECT_DOUBLE_EQ(Particle::parse("HD").mass(), hydrogen.mass() + d.mass());
    EXPECT_DOUBLE_EQ(Particle::parse("HD").elementFraction(1), 1.);
    double const oxygen = Particle::parse("O").mass();
    EXPECT_DOUBLE_EQ(Particle::parse("OD").mass(), oxygen + d.mass());
    EXPECT_DOUBLE_EQ(Particle::parse("HDO").mass(), hydrogen.mass() + d.mass() + oxygen);
    EXPECT_DOUBLE_EQ(Particle::parse("D2O").mass(), 2 * d.mass() + oxygen);
    EXPECT_DOUBLE_EQ(Particle::parse("CO+").mass(), Particle::parse("CO").mass());
    EXPECT_DOUBLE_EQ(Particle::parse("OH+").mass(), Particle::parse("OH").mass());
    EXPECT_DOUBLE_EQ(Particle::parse("H2O+").mass(), Particle::parse("H2O").mass());
    EXPECT_DOUBLE_EQ(Particle::parse("H3O+").mass(), 3 * hydrogen.mass() + oxygen);
    EXPECT_DOUBLE_EQ(Particle::parse("OD+").mass(), Particle::parse("OD").mass());
    EXPECT_DOUBLE_EQ(Particle::parse("HDO+").mass(), Particle::parse("HDO").mass());
    EXPECT_DOUBLE_EQ(Particle::parse("D2O+").mass(), Particle::parse("D2O").mass());
    EXPECT_DOUBLE_EQ(Particle::parse("H2DO+").mass(), 2 * hydrogen.mass() + d.mass() + oxygen);
    EXPECT_DOUBLE_EQ(Particle::parse("HD2O+").mass(), hydrogen.mass() + 2 * d.mass() + oxygen);
    EXPECT_DOUBLE_EQ(Particle::parse("D3O+").mass(), 3 * d.mass() + oxygen);
    EXPECT_DOUBLE_EQ(Particle::parse("HCO+").mass(), hydrogen.mass() + Particle::parse("CO").mass());
    EXPECT_DOUBLE_EQ(Particle::parse("DCO+").mass(), d.mass() + Particle::parse("CO").mass());
    EXPECT_NE(Particle::parse("HOC+"), Particle::parse("HCO+"));
    EXPECT_NE(Particle::parse("DOC+"), Particle::parse("DCO+"));
    EXPECT_DOUBLE_EQ(Particle::parse("HOC+").mass(), Particle::parse("HCO+").mass());
    EXPECT_DOUBLE_EQ(Particle::parse("DOC+").mass(), Particle::parse("DCO+").mass());
    EXPECT_NE(Particle::parse("CD"), Particle::parse("Cd"));
    EXPECT_EQ(Particle::parse("Cd").nuclide(), (Nuclide{48, 0}));
    EXPECT_DOUBLE_EQ(Particle::parse("CH").mass(), Particle::parse("C").mass() + hydrogen.mass());
    EXPECT_DOUBLE_EQ(Particle::parse("CD").mass(), Particle::parse("C").mass() + d.mass());
    EXPECT_DOUBLE_EQ(Particle::parse("CH+").mass(), Particle::parse("CH").mass());
    EXPECT_DOUBLE_EQ(Particle::parse("CD+").mass(), Particle::parse("CD").mass());
    EXPECT_DOUBLE_EQ(Particle::parse("CH2").mass(), Particle::parse("CH").mass() + hydrogen.mass());
    EXPECT_DOUBLE_EQ(Particle::parse("CHD").mass(), Particle::parse("CH").mass() + d.mass());
    EXPECT_DOUBLE_EQ(Particle::parse("CD2").mass(), Particle::parse("CD").mass() + d.mass());
    EXPECT_NE(Particle::parse("CO"), Particle::parse("Co"));
    EXPECT_EQ(Particle::parse("Co").nuclide(), (Nuclide{27, 0}));
    auto const all = Composition::parse(
        "H,H-1,H+,H-,D,D+,He,He+,He++,H2,H2+,HD,D2,H3+,HeH+,LiH,CO,OH,H2O,neutron,Fe-56,"
        "D-,HD+,D2+,H2D+,HD2+,D3+,HeD+,LiD,LiH+,LiD+,OD,HDO,D2O,CO+,OH+,H2O+,H3O+,"
        "OD+,HDO+,D2O+,H2DO+,HD2O+,D3O+,HCO+,DCO+,HOC+,DOC+,CH,CD,CH+,CD+,CH2,CHD,CD2,CH2+,CHD+,CD2+");
    EXPECT_EQ(Composition::parse(all.format()), all);
}

TEST(Chemistry, MassNumbersRejectMoleculeWithoutChangingComposition) {
    auto c = Composition::parse("H-1,H2");
    auto const original = c;
    EXPECT_THROW(c.useMassNumbers(), std::invalid_argument);
    EXPECT_EQ(c, original);
}

TEST(Chemistry, MassNumbersRejectUnspecifiedIsotopeOrMixtureWithoutChangingComposition) {
    for (auto text : {"H-1,He", "H-1,{{0.5,D},{0.5,He-4}}"}) {
        SCOPED_TRACE(text);
        auto c = Composition::parse(text);
        auto const original = c;
        EXPECT_THROW(c.useMassNumbers(), std::invalid_argument);
        EXPECT_EQ(c, original);
    }
}

TEST(Chemistry, MassNumbersUsePureIsotopeWeights) {
    auto c = Composition::parse("H-1,D,He-4");
    auto const original = c;
    c.useMassNumbers();
    EXPECT_EQ(c.format(), original.format());
    ASSERT_EQ(c.size(), 3u);
    EXPECT_EQ(c.abundances(0), (chemistry::Abundances{1., 0., 1., 1.}));
    EXPECT_EQ(c.abundances(1), (chemistry::Abundances{0.5, 0., 0.5, 0.5}));
    EXPECT_EQ(c.abundances(2), (chemistry::Abundances{0.25, 0., 0.25, 0.5}));
}

TEST(Chemistry, MassNumbersConversionIsIdempotent) {
    auto c = Composition::parse("H-1,D,He-4");
    c.useMassNumbers();
    auto const converted = c;
    c.useMassNumbers();
    EXPECT_EQ(c, converted);
}

TEST(Chemistry, ProjectChemicalAndElementalMassOnSpeciesMajorPlanes) {
    auto const c = Composition::parse("{{.5,H},{.25,H2},{.25,He}},{{.5,H2},{.5,CO}},HD");
    // Each consecutive pair is one evolved field on a two-cell patch.
    std::array const partial{2., 4., 6., 2., 1., 3.};
    auto const molecular = c.particle("H2");
    auto const atomic = c.particle("H");
    auto const hydrogen = c.element("hydrogen");
    auto const helium = c.element("He");
    auto const carbon = c.element("C");
    auto const oxygen = c.element("O");
    EXPECT_DOUBLE_EQ(atomic(partial, 0), 1.);
    EXPECT_DOUBLE_EQ(molecular(partial, 0), 3.5);
    EXPECT_DOUBLE_EQ(molecular(partial, 1), 2.);
    EXPECT_DOUBLE_EQ(hydrogen(partial, 0), 5.5);
    EXPECT_DOUBLE_EQ(hydrogen(partial, 1), 7.);
    EXPECT_DOUBLE_EQ(carbon(partial, 0), 3. * 12.011 / (12.011 + 15.999));
    for (std::size_t i = 0; i < 2; ++i) {
        EXPECT_DOUBLE_EQ(
            hydrogen(partial, i) + helium(partial, i) + carbon(partial, i) + oxygen(partial, i),
            partial[i] + partial[i + 2] + partial[i + 4]);
    }
    EXPECT_DOUBLE_EQ(c.element("Fe")(partial, 0), 0.);
    EXPECT_THROW(c.element("CO"), std::invalid_argument);
    EXPECT_THROW(hydrogen(partial, 2), std::out_of_range);
    EXPECT_THROW(hydrogen(std::array{2., 1.}, 0), std::invalid_argument);
    EXPECT_THROW(Composition{}.particle("H"), std::invalid_argument);
}

TEST(Chemistry, MolecularWeightsUseLocalNumberAbundances) {
    auto const c = Composition::parse("{{0.5,H2},{0.5,He-4}},H+,CO");
    std::array const partial{4., 0., 0., 3., 0., 1.};
    double const h = Particle::parse("H").mass();
    double const co = Particle::parse("CO").mass();
    EXPECT_DOUBLE_EQ(c.meanMolecularWeight(partial, 0), 1. / (0.5 / (2 * h) + 0.5 / 4));
    EXPECT_DOUBLE_EQ(c.meanMolecularWeight(partial, 1), 4. / (6 / h + 1 / co));
    auto const plasma = c.plasma(partial, 0);
    EXPECT_DOUBLE_EQ(plasma.abar, 1. / (0.5 / h + 0.5 / 4));
    EXPECT_DOUBLE_EQ(plasma.zbar / plasma.abar, 0.5 / h + 1. / 4);
    EXPECT_DOUBLE_EQ(plasma.molecularWeight(), c.meanMolecularWeight(partial, 0, true));
    EXPECT_DOUBLE_EQ(c.meanMolecularWeight(partial, 1, true), 4. / (6 / h + 16 / co));
    EXPECT_DOUBLE_EQ(Composition::parse("H+,H-").meanMolecularWeight(std::array{1., 1.}, 0), h);
    auto const pure = Composition::parse("H2");
    EXPECT_DOUBLE_EQ(pure.meanMolecularWeight(std::array{std::numeric_limits<double>::denorm_min()}, 0), 2 * h);
    EXPECT_THROW(c.meanMolecularWeight(partial, 2), std::invalid_argument);
    EXPECT_THROW(c.meanMolecularWeight(std::array{0., 0., 0.}, 0), std::invalid_argument);
    EXPECT_THROW(c.meanMolecularWeight(std::array{0., -1., 2.}, 0), std::invalid_argument);
    EXPECT_THROW(c.meanMolecularWeight(std::array{1., 0.}, 0), std::invalid_argument);
}

TEST(Chemistry, MixedAbundancesAgreeAcrossScalarAndSimd) {
    auto& h = globalOptions.hydro;
    auto const saved = h;
    h.eos = "helmholtz";
    h.composition = Composition::parse("H+,H-,H2,He-4");
    h.useLocalSaha();
    using V = std::experimental::fixed_size_simd<double, 2>;
    std::array const x{0.13, 0.13, 0.27, 1.0};
    auto const scalar = stellar_eos::projectPlasma<double, 1>([&](int i) { return std::array{x[i]}; });
    auto const packed = stellar_eos::projectPlasma<V, 1>([&](int i) {
        return std::array{V([&](auto lane) { return lane ? 0.125 * x[i] : x[i]; })};
    });
    auto const plasma = h.composition.plasma(x, 0);
    double const mass = Particle::parse("H").mass();
    long double const hydrogen = 0.53L / mass;
    EXPECT_DOUBLE_EQ(plasma.abar, double(1.53L / (hydrogen + 0.25L)));
    EXPECT_DOUBLE_EQ(plasma.zbar, double((hydrogen + 0.5L) / (hydrogen + 0.25L)));
    EXPECT_DOUBLE_EQ(scalar[0].abar, plasma.abar);
    EXPECT_DOUBLE_EQ(scalar[0].zbar, plasma.zbar);
    for (std::size_t lane = 0; lane < 2; ++lane) {
        EXPECT_EQ(scalar[0].abar, packed[0].abar[lane]);
        EXPECT_EQ(scalar[0].zbar, packed[0].zbar[lane]);
        for (std::size_t i = 0; i < scalar.elements.size(); ++i)
            EXPECT_EQ(scalar.elements[i], packed.elements[lane * scalar.elements.size() + i]);
    }
    h = saved;
}

TEST(Chemistry, IdealTemperatureCountsHydrogenMolecules) {
    auto& h = globalOptions.hydro;
    auto const saved = h;
    h.composition = Composition::parse("H,H2");
    EulerState<double, 2> u(0.);
    u.setDensity(1.);
    u.setEnergy(1.);
    u.setTau(u.entropyTracer(1.));
    std::array const partial{1., 0., 0., 1.};
    double const atomic = u.temperature(partial, 0);
    EXPECT_GT(atomic, 0.);
    EXPECT_DOUBLE_EQ(u.temperature(partial, 1), 2 * atomic);
    h = saved;
}

TEST(Chemistry, RejectInvalidDefinitions) {
    for (auto text : {"", " ", "{}", "H,", ",H", "H,,He", "{H", "C}", "unobtainium", "H2O2", "C-5",
             "C-0", "C-12x", "C-65536", "H,{{0.5,H}}", "{{0,H},{0,He}}", "{{-0.5,H},{1.5,He}}",
             "{{NaN,H}}", "{{inf,H}}", "{{1e999,H}}", "{{1abc,H}}", "{{0.5,H},{0.7,He}}",
             "{{1,H,He}}", "{{1,H},{0,Xx}}", "{{1,}}", "{{,H}}"}) {
        EXPECT_THROW(Composition::parse(text), std::invalid_argument) << text;
    }
}

}    // namespace
