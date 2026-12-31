#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <span>
#include <vector>

#include <gtest/gtest.h>

#include "physical_constants.hpp"
#include "compton_gas.hpp"
#include "constants.hpp"
#include "grrad_cuda_exchange.hpp"
#include "grrad_parallel.hpp"
#include "grrad_spectrum.hpp"

namespace {

using namespace grrad;
using Model = radiation::PairModel;
using Band = radiation::FrequencyGroup;
constexpr double infinity = std::numeric_limits<double>::infinity();
constexpr double mu = .5, adiabatic = 4. / 3, theta = .5, seed = .01;

struct Bath {
    Constants const c = getCodeConstants();
    double const b = radiation::pairMassUnit(mu, c);
    double const rest = radiation::electronMass() * c.c * c.c / c.kB;
    double const density = .025 * c.aR * std::pow(theta * rest, 4) / (b * c.c * c.c);
    double const unit = b * density * c.c * c.c;

    std::array<Band, 4> groups(double chi, double first = .4) const {
        return {Band{2 * first * rest, 0, chi}, Band{1.2 * rest, 0, chi},
            Band{2 * rest, 0, chi}, Band{infinity, 0, chi}};
    }

    Cell cell(Model const &model, std::span<double const> z) const {
        Cell result{};
        double energy = 6 * theta;
        if (model.gammas.empty()) {
            energy += (2 + 6 * theta) * z[0];
        } else {
            for (std::size_t i = 0; i < model.freeBins(); ++i) {
                energy += 2 * model.gammas[i] * z[i];
            }
        }
        energy += radiation::boundMass(z.subspan(model.freeBins(), model.boundBins()),
            model.relativisticPositronium);
        result.gas = {0, 0, 0, density, energy * unit};
        return result;
    }
};

Model levels(bool relativistic) {
    Model model;
    model.positronium = model.excitedPositronium = model.higherPositronium = true;
    model.relativisticPositronium = relativistic;
    return model;
}

template <int rank>
using Solver = radiation::MultigroupExchange<rank>;

// At rest in Minkowski space each packed radiation component is its
// physical moment. Compare the entire vector, including lepton tensors.
template <int rank>
void compareRate(Bath const &bath, Solver<rank> &solver, std::vector<double> &z, double photon,
    bool pencil = false) {
    using Moments = typename Solver<rank>::Moments;
    constexpr int fields = (rank + 1) * (rank + 1);
    std::array cells{bath.cell(solver.pairModel(), z)};
    std::array<valencia::Conserved, 1> gas{};
    std::array<Moments, 4> u{};
    if (pencil) {
        for (int l = 0; l <= rank; ++l) {
            u[0][l*l] = photon;
        }
    } else {
        u[0][0] = photon;
        if constexpr (rank > 1) {
            u[0][4] = u[0][7] = photon / 3;
        }
        if constexpr (rank == 4) {
            u[0][16] = u[0][23] = photon / 5;
            u[0][19] = photon / 15;
        }
    }
    std::array<double, fields * 4> packed{};
    std::copy(u[0].begin(), u[0].end(), packed.begin());
    auto reference = z;
    auto const expected = spectrumRate(Frame(cells[0].geometry), solver, u, cells[0].gas, mu,
        adiabatic, 0., reference);
    gpu::spectrumRate(cells, packed, gas, solver, mu, adiabatic, 0., z);
    double scale = 0;
    for (int i = 0; i < 4 * fields; ++i) {
        scale = std::max(scale, std::abs(u[i / fields][i % fields]));
    }
    for (int i = 0; i < 4 * fields; ++i) {
        auto const value = u[i / fields][i % fields];
        EXPECT_NEAR(packed[i], value, 3.e-9 * std::abs(value) + 3.e-12 * scale) << i;
    }
    for (std::size_t i = 0; i < expected.size(); ++i) {
        EXPECT_NEAR(gas[0][i], expected[i], 5.e-9 * scale) << i;
    }
    double angularScale = 0;
    for (std::size_t i = 0; i < solver.pairModel().freeBins(); ++i) {
        angularScale += std::abs(reference[i]);
    }
    for (std::size_t i = 0; i < z.size(); ++i) {
        double const floor = i < solver.pairModel().counts() ? 1.e-32 : 1.e-10 * angularScale;
        EXPECT_NEAR(z[i], reference[i], 5.e-8 * std::abs(reference[i]) + floor) << i;
    }
}

TEST(GrRadCudaPs, CaptureSpansAllSpinAndOrbitalChannels) {
    if (!gpu::available()) {
        GTEST_SKIP();
    }
    Bath const bath;
    auto thermal = levels(false);
    Solver<1> reference(bath.groups(1.), radiation::Redistribution::none,
        radiation::Compton::full, thermal);
    std::vector<double> counts(thermal.bins());
    counts[0] = seed;
    compareRate(bath, reference, counts, 0.);
    for (std::size_t k = 1; k < counts.size(); k += 2) {
        ASSERT_GT(counts[k], 0.);
        EXPECT_NEAR(counts[k + 1] / counts[k], 3., 2.e-12);
    }

    auto kinetic = levels(true);
    kinetic.gammas = {1., 1.2, 2.};
    Solver<2> solver(bath.groups(1.), radiation::Redistribution::none,
        radiation::Compton::full, kinetic);
    std::vector<double> z(kinetic.bins());
    z[2] = seed;
    compareRate(bath, solver, z, 0.);
    for (std::size_t k = kinetic.freeBins(); k < z.size(); ++k) {
        EXPECT_GT(z[k], 0.) << k;
    }
}

TEST(GrRadCudaPs, IonizationReturnsResolvedChargesAndAngularMoments) {
    if (!gpu::available()) {
        GTEST_SKIP();
    }
    Bath const bath;
    auto model = levels(true);
    model.gammas = {1., 1.15, 1.3, 1.6};
    model.photoionization = true;
    Solver<3> solver(bath.groups(1.), radiation::Redistribution::none,
        radiation::Compton::full, model);
    std::vector<double> z(model.counts());
    std::size_t const free = model.freeBins();
    z[free + 10] = seed;
    compareRate(bath, solver, z, .02 * .4 * bath.unit);
    double count = 0, energy = 0;
    for (std::size_t i = 0; i < free; ++i) {
        count += z[i];
        energy += z[i] * model.gammas[i];
    }
    ASSERT_GT(count, 0.);
    namespace ps = radiation::angular::pairs::ps;
    double const defect = ps::energyDefect(ps::channel(10, true));
    EXPECT_NEAR(energy / count, 1 + .5 * (.4 - defect), 2.e-11);

    model.leptonTransport = true;
    Solver<4> angular(bath.groups(1.), radiation::Redistribution::none,
        radiation::Compton::full, model);
    z.assign(angular.pairModel().bins(), 0.);
    z[free + 11] = seed;
    compareRate(bath, angular, z, .02 * .4 * bath.unit, true);
    double momentum = 0;
    for (std::size_t i = 0; i < free; ++i) {
        double const g = model.gammas[i];
        momentum += z[model.index(i, 1)] * std::sqrt((g - 1) * (g + 1));
    }
    EXPECT_GT(momentum, 0.);
}

TEST(GrRadCudaPs, LowEnergyIonizationRespectsEdge) {
    if (!gpu::available()) {
        GTEST_SKIP();
    }
    Bath const bath;
    auto model = levels(false);
    model.photoionization = true;
    for (double x : {1.e-5, 2.e-5}) {
        Solver<1> solver(bath.groups(1., x), radiation::Redistribution::none,
            radiation::Compton::full, model);
        std::vector<double> z(model.counts());
        z[2] = seed;
        compareRate(bath, solver, z, 1.e-10 * x * bath.unit);
        if (x < 1.5e-5) {
            EXPECT_EQ(z[0], 0.);
        } else {
            EXPECT_GT(z[0], 0.);
        }
    }
}

TEST(GrRadCudaPs, VacuumCascadesAndExtraPhotonMultiplicity) {
    if (!gpu::available()) {
        GTEST_SKIP();
    }
    Bath const bath;
    auto const model = levels(true);
    Solver<1> solver(bath.groups(0.), radiation::Redistribution::none,
        radiation::Compton::full, model);
    constexpr int zones = 12, bins = 13, fields = 16;
    std::array<Cell, zones> cells{};
    std::array<double, bins * zones> z{};
    std::array<double, fields * zones> packed{};
    std::array<valencia::Conserved, zones> rates{};
    for (int i = 0; i < zones; ++i) {
        auto counts = std::span(z).subspan(i * bins, bins);
        counts[1 + i] = seed;
        cells[i] = bath.cell(model, counts);
    }
    gpu::spectrumRate(cells, packed, rates, solver, mu, adiabatic, 0., z);
    for (int i = 0; i < zones; ++i) {
        SCOPED_TRACE(i);
        std::array<Solver<1>::Moments, 4> expected{};
        std::array<double, bins> reference{};
        reference[1 + i] = seed;
        auto const gas = spectrumRate(Frame(cells[i].geometry), solver, expected,
            cells[i].gas, mu, adiabatic, 0., reference);
        double const loss = -z[i * bins + 1 + i];
        ASSERT_GT(loss, 0.);
        for (int k = 0; k < bins; ++k) {
            EXPECT_NEAR(z[i * bins + k], reference[k], 4.e-11 * loss);
        }
        double photons = 0;
        constexpr double energy[]{.4, 1., 1.6, 2.4};
        for (int g = 0; g < 4; ++g) {
            int const base = fields * i + 4 * g;
            photons += packed[base] / energy[g];
            for (int f = 0; f < 4; ++f) {
                EXPECT_NEAR(packed[base + f], expected[g][f], 4.e-11 * bath.unit * loss);
            }
        }
        EXPECT_NEAR(rates[i][valencia::tau], gas[valencia::tau], 4.e-11 * bath.unit * loss);
        // A cascade emits one photon. Annihilation emits two or three.
        // The 3S state has both branches, with the 2P gain measuring E1.
        double const cascade = i == 6 || i == 7 ? z[i * bins + 5 + i % 2] :
            i == 4 || i == 5 || i >= 8 ? loss : 0.;
        double const multiplicity = (cascade + (loss - cascade) * (2 + i % 2)) / loss;
        EXPECT_NEAR(photons / (bath.unit * loss), multiplicity, 5.e-10);
    }
}

TEST(GrRadCudaPs, FiniteStepParaDecayConservesEnergy) {
    if (!gpu::available()) {
        GTEST_SKIP();
    }
    Bath const bath;
    Model model;
    model.positronium = true;
    Solver<1> solver(bath.groups(0.), radiation::Redistribution::none,
        radiation::Compton::full, model);
    std::array<double, 3> z{0, seed, 0};
    std::array cells{bath.cell(model, z)};
    auto gas = cells[0].gas;
    auto reference = z;
    std::array<Solver<1>::Moments, 4> u{};
    std::array<double, 16> packed{};
    double const dt = PhysicalConstants::paraPositroniumLifetime<double>() * getUnits().s2code();
    exchangeSpectrum(Frame(cells[0].geometry), solver, u, gas, mu, adiabatic, dt, reference);
    ASSERT_GT(gpu::exchangeSpectrum(cells, packed, solver, mu, adiabatic, dt, z), 0);
    EXPECT_NEAR(z[1], .5 * seed, 3.e-12);
    EXPECT_NEAR(z[1], reference[1], 3.e-12);
    double total = cells[0].gas[valencia::tau];
    for (int i = 0; i < 16; ++i) {
        if (i % 4 == 0) {
            EXPECT_GE(packed[i], 0.);
            total += packed[i];
        }
        EXPECT_NEAR(packed[i], u[i / 4][i % 4], 4.e-11 * bath.unit);
    }
    EXPECT_NEAR(cells[0].gas[valencia::tau], gas[valencia::tau], 4.e-11 * bath.unit);
    EXPECT_NEAR(total, (6 * theta + seed * radiation::positroniumMass) * bath.unit, 4.e-11 * bath.unit);
}

} // namespace
