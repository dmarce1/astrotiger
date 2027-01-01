#include <algorithm>
#include <cmath>
#include <numeric>
#include <stdexcept>
#include <string>
#include <string_view>

#include <gtest/gtest.h>
#include <helmholtz/eos.hpp>
#include <mathlib/physics/periodic_table.hpp>

#include "nuclear.hpp"
#include "physical_constants.hpp"
#ifdef OCTOII_REACTIVE_HYDRO
#include "nuclear_hydro.hpp"
#include "options.hpp"
#endif

namespace {

using chemistry::Composition;
using chemistry::Nuclide;
using namespace nuclear;

constexpr double rho = 1.e7;
constexpr double temperature = 1.e9;
constexpr double dt = 1.e-8;
constexpr Nuclide helium{2, 4}, carbon{6, 12}, oxygen{8, 16}, nickel{28, 56};
constexpr Nuclide proton{1, 1}, neutron{0, 1};

std::size_t indexOf(Nuclide id) {
    auto const& nuclei = isotopes();
    auto const it = std::ranges::find(nuclei, id);
    if (it == nuclei.end()) {
        throw std::logic_error("Unexpected network inventory");
    }
    return it - nuclei.begin();
}

TEST(Nuclear, Inventory) {
    auto const& nuclei = isotopes();
    for (auto const& id : nuclei) {
        EXPECT_GT(id.A, 0u);
        EXPECT_LE(id.Z, id.A);
        EXPECT_EQ(std::ranges::count(nuclei, id), 1);
    }
    for (auto id : {helium, carbon, oxygen, nickel}) {
        EXPECT_LT(indexOf(id), count);
    }
    EXPECT_EQ(std::ranges::count(nuclei, proton), name == "aprox13" ? 0 : 1);
    EXPECT_EQ(std::ranges::count(nuclei, neutron), name == "net90" || name == "ase-iron" ? 1 : 0);
    if (name == "aprox13") {
        for (auto id : nuclei) {
            EXPECT_EQ(2 * id.Z, id.A);
        }
    }
}

TEST(Nuclear, IdentityAndInvalidSlots) {
    auto const x = fuel(Composition::parse("{{0.4,C-12},{0.6,O-16}}"));
    EXPECT_EQ(x[indexOf(carbon)], 0.4);
    EXPECT_EQ(x[indexOf(oxygen)], 0.6);
    EXPECT_THROW(fuel(Composition::parse("He-4,C-12")), std::invalid_argument);
    for (auto const* invalid : {"U-238", "He", "H2", "H+"}) {
        EXPECT_THROW(fuel(Composition::parse(invalid)), std::invalid_argument);
    }
    auto order = isotopes();
    order[0] = order[1];
    EXPECT_THROW(Network{order}, std::invalid_argument);
    EXPECT_THROW(Network{std::span(order).first(count - 1)}, std::invalid_argument);
    for (auto const* invalid : {"He", "H2", "H+", "{{0.5,C-12},{0.5,O-16}}"}) {
        std::string slots(invalid);
        for (std::size_t i = 1; i < count; ++i) {
            slots += ",He-4";
        }
        EXPECT_THROW(Network{Composition::parse(slots)}, std::invalid_argument);
    }
    if (name == "ase-iron" || name == "net90") {
        auto const pn = fuel(Composition::parse("{{0.25,neutron},{0.75,H-1}}"));
        EXPECT_DOUBLE_EQ(pn[indexOf(proton)], 0.75);
        EXPECT_DOUBLE_EQ(pn[indexOf(neutron)], 0.25);
    }
}

TEST(Nuclear, ZeroDurationAndFailureAreAtomic) {
    auto x = fuel(Composition::parse("He-4"));
    auto const before = x;
    Network const network;
    auto const result = network.burn(rho, temperature, 0, x);
    EXPECT_EQ(result.specificHeatRelease, 0);
    EXPECT_EQ(result.temperature, temperature);
    EXPECT_EQ(x, before);
    EXPECT_THROW((void) network.burn(rho, temperature, -dt, x), std::invalid_argument);
    EXPECT_THROW((void) network.burn(rho, 1.e11, dt, x), std::out_of_range);
    EXPECT_EQ(x, before);
    x[indexOf(helium)] = 0.5;
    double internal = 3.e24, total = 5.e24;
    auto const bad = x;
    EXPECT_THROW((void) network.burnConserved(rho, dt, x, internal, total), std::invalid_argument);
    EXPECT_EQ(x, bad);
    EXPECT_EQ(internal, 3.e24);
    EXPECT_EQ(total, 5.e24);
}

TEST(Nuclear, TripleAlphaHeatAndMass) {
    auto x = fuel(Composition::parse("He-4"));
    auto const result = Network{}.burn(rho, temperature, dt, x);
    EXPECT_GT(result.temperature, temperature);
    EXPECT_GT(x[indexOf(carbon)], 1.e-18);
    EXPECT_LT(x[indexOf(helium)], 1);
    EXPECT_NEAR(result.electronFraction, 0.5, 1.e-9);
    EXPECT_NEAR(std::accumulate(x.begin(), x.end(), 0.), 1, 1.e-12);
    EXPECT_GE(std::ranges::min(x), 0);
    // 7.275 MeV per carbon nucleus. A short step keeps secondary
    // captures and neutrino losses small compared with triple alpha.
    double const q = 7.275 * PhysicalConstants::molarEnergyPerMev<double>() / 12;
    EXPECT_NEAR(result.specificHeatRelease / (1 - x[indexOf(helium)]), q, 0.05 * q);
}

TEST(Nuclear, ConservedUpdatePermutedTransport) {
    auto order = isotopes();
    std::ranges::reverse(order);
    std::string slots;
    for (auto id : order) {
        if (!slots.empty()) {
            slots += ',';
        }
        if (!id.Z) {
            slots += "neutron";
        } else {
            auto const* element = mathlib::physics::PeriodicTable::find(id.Z);
            ASSERT_NE(element, nullptr);
            slots += element->symbol;
            slots += '-' + std::to_string(id.A);
        }
    }
    Network const mapped(Composition::parse(slots));
    auto x = fuel(Composition::parse("He-4"));
    Fractions partial{};
    partial[count - 1 - indexOf(helium)] = rho;
    helmholtz::Eos const eos;
    double internal = rho * eos.evaluate({temperature, rho, 4, 2}).total.energy.value;
    double total = internal + 1.e23;
    double const kinetic = total - internal;
    auto const reference = Network{}.burn(rho, temperature, dt, x);
    auto const result = mapped.burnConserved(rho, dt, partial, internal, total);
    EXPECT_NEAR(total - internal, kinetic, 1.e-13 * total);
    EXPECT_NEAR(result.specificHeatRelease, reference.specificHeatRelease,
        1.e-6 * reference.specificHeatRelease);
    double ions = 0;
    for (std::size_t i = 0; i < count; ++i) {
        EXPECT_NEAR(partial[i] / rho, x[count - 1 - i], 1.e-11);
        ions += partial[i] / (rho * order[i].A);
    }
    auto const after =
        eos.evaluate({result.temperature, rho, 1 / ions, result.electronFraction / ions});
    EXPECT_NEAR(internal, rho * after.total.energy.value, 1.e-9 * internal);
}

#ifdef OCTOII_REACTIVE_HYDRO
TEST(Nuclear, PhysicalHydroUnits) {
    auto const saved = globalOptions;
    auto& h = globalOptions.hydro;
    h.densityUnit = 2 * rho;
    h.velocityUnit = 2.e8;
    globalOptions.burn.timeUnit = 0.25;
    auto x = fuel(Composition::parse("He-4"));
    auto partial = x;
    partial[indexOf(helium)] = 0.5;
    helmholtz::Eos const eos;
    double const v2 = h.velocityUnit * h.velocityUnit;
    double const e = eos.evaluate({temperature, rho, 4, 2}).total.energy.value;
    auto const reference = Network{}.burn(rho, temperature, dt, x);
    double const heat = burnNode(0.5, 0.5 * e / v2, 4 * dt, partial);
    EXPECT_NEAR(heat * 2 * v2 / reference.specificHeatRelease, 1., 1.e-6);
    for (std::size_t s = 0; s < count; ++s)
        EXPECT_NEAR(2 * partial[s], x[s], 1.e-11);
    globalOptions = saved;
}
#endif

TEST(Nuclear, NetworkSpecificReactions) {
    Network const network;
    if (name == "cno_he_burn_34am") {
        // The ReacLib wc12w fit is constant with ln(lambda) = -5.17053.
        auto x = fuel(Composition::parse("O-15"));
        auto const result = network.burn(1.e4, 1.e8, 1., x);
        double const remaining = std::exp(-std::exp(-5.17053));
        EXPECT_NEAR(x[indexOf({8, 15})], remaining, 1.e-6);
        EXPECT_NEAR(x[indexOf({7, 15})], 1 - remaining, 1.e-6);
        EXPECT_LT(result.electronFraction, 8. / 15);
    } else if (name == "he-burn-19am") {
        auto x = fuel(Composition::parse("{{0.01,H-1},{0.99,C-12}}"));
        auto const result = network.burn(1.e5, 3.e8, 1.e-7, x);
        EXPECT_GT(x[indexOf({7, 13})], 1.e-18);
        EXPECT_LT(x[indexOf(proton)], 0.01);
        EXPECT_NEAR(result.electronFraction, 0.505, 1.e-10);
    } else if (name == "ase-iron") {
        auto x = fuel(Composition::parse("Ni-56"));
        auto const result = network.burn(2.e9, 1.e9, 1.e-5, x);
        // Converged with VODE mass-fraction tolerances 1e-14 through 1e-17.
        // Check the weak branch even when host and device agree with each other.
        EXPECT_NEAR(x[indexOf({27, 56})], 1.18296644e-4, 2.e-10);
        EXPECT_NEAR(result.specificHeatRelease, -1.42365495e12, 2.e6);
        EXPECT_LT(result.electronFraction, 0.5);
    } else if (name == "net90") {
        auto x = fuel(Composition::parse("H-1"));
        // Table node log10(T)=log10(rho Ye)=9, record 1051. In the short-step
        // limit the only loss is free-proton capture and its escaping neutrino.
        constexpr double rate = 6.741889602134124;
        constexpr double loss = 4.044586484219056e19 + 0.782 * PhysicalConstants::molarEnergyPerMev<double>() * rate;
        auto const result = network.burn(1.e9, 1.e9, dt, x);
        EXPECT_NEAR(x[indexOf(neutron)] / dt, rate, 1.e-5 * rate);
        EXPECT_NEAR(result.electronFraction, 1 - x[indexOf(neutron)], 1.e-12);
        EXPECT_NEAR(result.specificHeatRelease / dt, -loss, 1.e-5 * loss);
        auto const before = x;
        EXPECT_THROW((void) network.burn(1.e4, 1.e9, dt, x), std::out_of_range);
        EXPECT_EQ(x, before);
        // Positron capture converts neutrons to protons in a hot, neutron-rich cell.
        x = fuel(Composition::parse("{{0.9,neutron},{0.1,H-1}}"));
        auto const hot = network.burn(2.e7, 1.e10, 1.e-6, x);
        EXPECT_GT(hot.electronFraction, 0.1);
    } else {
        auto x = fuel(Composition::parse("C-12"));
        auto const result = network.burn(1.e7, 1.5e9, 1.e-8, x);
        EXPECT_GT(x[indexOf({10, 20})] + x[indexOf({12, 24})], 1.e-18);
        EXPECT_LT(x[indexOf(carbon)], 1);
        EXPECT_NEAR(result.electronFraction, 0.5, 1.e-12);
    }
}

}    // namespace
