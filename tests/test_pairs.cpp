#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <numbers>
#include <stdexcept>
#include <string>
#include <vector>

#include <gtest/gtest.h>

#include "physical_constants.hpp"
#include "../src/inverse_three.hpp"
#include "../src/photon_pairs.hpp"
#include "../src/positronium.hpp"
#include "../src/ps_radial.hpp"
#include "../src/three_photon.hpp"
#include "compton_gas.hpp"
#include "constants.hpp"
#include "lepton_dg.hpp"
#include "lepton_stream.hpp"
#include "multigroup.hpp"
#include "util.hpp"

namespace {

using radiation::MultigroupExchange;

template <typename Solver>
struct PairExchange : testing::Test {
    using Gas = typename Solver::Gas;
    using Moments = typename Solver::Moments;
    using Spectrum = std::array<Moments, 4>;
    static constexpr double gamma = 4. / 3, mu = .5, ratio = 2.5, theta = .5;
    static constexpr std::array epsilon{.4, 1., 1.6, 2.4};    // h nu / (m_e c²)
    Constants const c = getCodeConstants();
    double const electron = PhysicalConstants::electronMass<double>() * getUnits().g2code();
    double const b = electron / (2 * mu * c.amu);
    double const rest = electron * c.c * c.c / c.kB;
    double const bb = c.aR * std::pow(theta * rest, 4);
    double const rho = .025 * bb / (b * c.c * c.c);
    std::array<radiation::FrequencyGroup, 4> const bands{{{.8 * rest, 0, 1}, {1.2 * rest, 0, 1},
        {2 * rest, 0, 1}, {std::numeric_limits<double>::infinity(), 0, 1}}};
    Solver solver{bands, radiation::Redistribution::none, radiation::Compton::full};

    // Charge neutrality gives one net electron and 2z extra leptons per ion.
    // Boost their common rest frame and subtract only the fixed lab mass D.
    Gas gasAt(double z, double beta = 0) const {
        double const w = 1 / std::sqrt(1 - beta * beta);
        double const p = 2 * b * (1 + z) * theta / w;
        double const wp = w * (1 + 2 * b * z) + w * w * gamma * p / (gamma - 1);
        return {rho * c.c * wp * beta, 0., 0., rho * c.c * c.c * (wp - p - 1)};
    }

    static Moments isotropic(double e) {
        Moments u{e};
        if constexpr (u.size() >= 9) {
            u[4] = u[7] = e / 3;
        }
        if constexpr (u.size() == 25) {
            u[16] = u[23] = e / 5;
            u[19] = e / 15;
        }
        return u;
    }
};

using PairSolvers = testing::Types<MultigroupExchange<1>, MultigroupExchange<2>,
    MultigroupExchange<3>, MultigroupExchange<4>>;
TYPED_TEST_SUITE(PairExchange, PairSolvers);

TYPED_TEST(PairExchange, CreationRequiresSufficientCenterOfMomentumEnergy) {
    // Poutanen & Svensson (1996), A.5. A head-on collision needs ε1 ε2 > 1.
    // Evaluate the instantaneous source before scattering broadens either beam.
    auto const rate = [&](int first, double direction) {
        typename TestFixture::Spectrum u{};
        double const e = .003 * this->bb;
        for (std::size_t k = 0; k * k < u.front().size(); ++k) {
            u[first][k * k] = e;
            u.back()[k * k] = k % 2 ? direction * e : e;
        }
        double z = 0;
        this->solver.stageRate(
            u, this->gasAt(z), this->rho, this->mu, this->gamma, 0, this->ratio, true, &z);
        return z / this->c.c;
    };
    EXPECT_NEAR(rate(2, 1), 0, 1e-14);     // Parallel
    EXPECT_NEAR(rate(0, -1), 0, 1e-14);    // 0.4 × 2.4 < 1
    // The ordered double sum has a half, canceled by exchanging beams.
    double const s = 1.6 * 2.4;
    double const v = std::sqrt(1 - 1 / s);
    double const cross =
        3 / (16 * s) * ((3 - std::pow(v, 4)) * std::log((1 + v) / (1 - v)) - 2 * v * (2 - v * v));
    double const photons = .003 * this->bb / (this->rho * this->b * sqr(this->c.c));
    double const expected = 2 * cross * sqr(photons) / s;
    EXPECT_NEAR(rate(2, -1), expected, 5e-14 * expected);
}

TYPED_TEST(PairExchange, IsotropicSingleBandIncludesCollisionsOnTheSameRing) {
    // Average q sigma over the relative cosine independently of the slab
    // quadrature. Both photons now come from one band, with symmetry factor 1/2.
    typename TestFixture::Spectrum u{};
    double const e = .003 * this->bb;
    u.back() = this->isotropic(e);
    double z = 0;
    this->solver.stageRate(
        u, this->gasAt(0), this->rho, this->mu, this->gamma, 0, this->ratio, true, &z);
    double const eps = this->epsilon.back();
    double average = 0;
    constexpr int samples = 4096;
    for (int k = 0; k < samples; ++k) {
        double const q = (2 * k + 1.) / samples;
        double const s = .5 * q * eps * eps;
        if (s > 1) {
            double const v = std::sqrt(1 - 1 / s);
            average += q * 3 / (8 * s) * ((3 - sqr(sqr(v))) * std::atanh(v) - v * (2 - v * v));
        }
    }
    double const photons = e / (eps * this->rho * this->b * sqr(this->c.c));
    double const expected = .5 * sqr(photons) * (average / samples);
    EXPECT_NEAR(z / this->c.c, expected, .025 * expected);
}

TYPED_TEST(PairExchange, AnnihilationPopulatesVacuumWithTwoPhotonsPerPair) {
    typename TestFixture::Spectrum u{};
    double const initial = .08, dt = .025 / this->c.c;
    double z = initial;
    auto gas = this->gasAt(z);
    double const before = gas[3];
    this->solver.solve(u, gas, this->rho, this->mu, this->gamma, dt, this->ratio, true, &z);
    EXPECT_GE(z, 0);
    EXPECT_LT(z, initial);
    double photons = 0, energy = 0;
    for (std::size_t g = 0; g < u.size(); ++g) {
        EXPECT_GE(u[g][0], 0);
        EXPECT_NEAR(u[g][1], 0, 1e-13 * this->bb);
        energy += u[g][0];
        photons += u[g][0] / this->epsilon[g];
    }
    double const mass = this->b * this->rho * this->c.c * this->c.c;
    EXPECT_GT(energy, 0);
    EXPECT_NEAR(this->ratio * photons, 2 * mass * (initial - z), 2e-12 * mass);
    EXPECT_NEAR(before - gas[3], this->ratio * energy, 2e-12 * this->bb);
    EXPECT_GT(gas[3], 2 * mass * z);
}

TYPED_TEST(PairExchange, BoostedImplicitStageConservesFourMomentumAndParticleCount) {
    double const dt = .025 / this->c.c;
    auto const before = this->gasAt(0, .6);
    auto gas = before;
    std::array const initial{this->isotropic(.001 * this->bb), this->isotropic(.002 * this->bb),
        this->isotropic(.003 * this->bb), this->isotropic(.004 * this->bb)};
    auto u = initial, stage = initial;
    double z = 0, stageZ = 0;
    this->solver.solve(u, gas, this->rho, this->mu, this->gamma, dt, this->ratio, true, &z);
    this->solver.stageRate(
        stage, before, this->rho, this->mu, this->gamma, dt, this->ratio, true, &stageZ);
    auto direct = u;
    double directZ = z;
    this->solver.stageRate(
        direct, gas, this->rho, this->mu, this->gamma, 0, this->ratio, true, &directZ);
    EXPECT_GT(z, 0);
    EXPECT_NEAR(z, dt * stageZ, 2e-12);
    EXPECT_NEAR(z, dt * directZ, 2e-12);
    typename TestFixture::Gas transfer{};
    double photons = 0;
    for (std::size_t g = 0; g < u.size(); ++g) {
        photons += (u[g][0] - initial[g][0]) / this->epsilon[g];
        for (std::size_t f = 0; f < u[g].size(); ++f) {
            double const change = u[g][f] - initial[g][f];
            EXPECT_NEAR(change, dt * stage[g][f], 2e-13 * this->bb) << g << ' ' << f;
            EXPECT_NEAR(change, dt * direct[g][f], 2e-13 * this->bb) << g << ' ' << f;
            if (f < 4) {
                transfer[(f + 3) % 4] += this->ratio * change / (f == 0 ? 1 : this->c.c);
            }
        }
    }
    EXPECT_NEAR(2 * this->b * z * this->rho * this->c.c * this->c.c, -this->ratio * photons,
        2e-13 * this->bb);
    EXPECT_GT(std::abs(transfer[0]), 1e-9 * this->bb / this->c.c);
    for (int d = 0; d < 4; ++d) {
        EXPECT_NEAR(gas[d] - before[d], -transfer[d], 2e-13 * this->bb);
    }
}

TYPED_TEST(PairExchange, InvalidAbundanceOrMissingRestEnergyLeavesStateIntact) {
    typename TestFixture::Spectrum u{};
    u.back() = this->isotropic(.002 * this->bb);
    auto const initial = u;
    auto const before = this->gasAt(0);
    for (double const invalid : {-.1, 2.}) {
        auto gas = before;
        double z = invalid;
        EXPECT_THROW(this->solver.solve(
                         u, gas, this->rho, this->mu, this->gamma, .01, this->ratio, true, &z),
            std::logic_error);
        EXPECT_EQ(z, invalid);
        EXPECT_EQ(gas, before);
        EXPECT_EQ(u, initial);
    }
}

TYPED_TEST(PairExchange, ColdAnnihilationLineAndThomsonRate) {
    // At threshold the event rate tends to 3 sigma_T c / 8, and the
    // energy per outgoing photon tends to m_e c². W dilates the decay.
    constexpr double cold = 1.e-6, initial = .015;
    for (double const beta : {0., .4}) {
        double const w = 1 / std::sqrt(1 - beta * beta);
        double const p = 2 * this->b * (1 + initial) * cold / w;
        double const h = w * (1 + 2 * this->b * initial) + 4 * w * w * p;
        double const unit = this->rho * sqr(this->c.c);
        typename TestFixture::Gas gas{h * beta * unit / this->c.c, 0, 0, (h - p - 1) * unit};
        typename TestFixture::Spectrum u{};
        double z = initial;
        this->solver.stageRate(u, gas, this->rho, this->mu, this->gamma, 0, this->ratio, true, &z);
        double const expected = .375 * this->c.c * initial * (1 + initial) / w;
        EXPECT_NEAR(-z, expected, 4e-6 * expected);
        double energy = 0, flux = 0;
        for (auto const& band : u) {
            energy += band[0];
            flux += band[1];
        }
        double const emitted = 2 * unit * this->b * expected * w / this->ratio;
        EXPECT_NEAR(energy, emitted, 5e-6 * emitted);
        EXPECT_NEAR(flux, beta * emitted, 5e-6 * emitted);
        if (beta == 0) {
            EXPECT_GT(u[1][0], .998 * emitted);
        }
    }
}

TYPED_TEST(PairExchange, NonAxialAnnihilationRecoversIsotropicMoments) {
    typename TestFixture::Spectrum u{};
    double z = .2;
    this->solver.stageRate(
        u, this->gasAt(z), this->rho, this->mu, this->gamma, 0, this->ratio, false, &z);
    // Independent Maxwellian rate fit, Poutanen & Svensson A28 (2%).
    double const fit = .375 / (1 + .5 / std::log(1.3 + .5615));
    EXPECT_NEAR(-z / (.2 * 1.2 * this->c.c), fit, .02 * fit);
    for (auto const& band : u) {
        auto const expected = this->isotropic(band[0]);
        ASSERT_GT(band[0], 0);
        for (std::size_t f = 1; f < band.size(); ++f) {
            EXPECT_NEAR(band[f], expected[f], 2e-13 * band[0]);
        }
    }
}

TYPED_TEST(PairExchange, TrueAbsorptionIsNotPairCreation) {
    auto bands = this->bands;
    for (auto& band : bands) {
        band.absorption = .5;
    }
    TypeParam solver(bands, radiation::Redistribution::none, radiation::Compton::full);
    typename TestFixture::Spectrum u{};
    u[0] = this->isotropic(.001 * this->bb);
    double z = 0;
    solver.stageRate(u, this->gasAt(z), this->rho, this->mu, this->gamma, 0, this->ratio, true, &z);
    EXPECT_DOUBLE_EQ(z, 0);
    EXPECT_GT(u.back()[0], 0);
}

TYPED_TEST(PairExchange, UnequalBeamsInjectAResolvedLeptonSpectrum) {
    TypeParam solver(this->bands, radiation::Redistribution::none, radiation::Compton::full,
        {{1., 1.5, 2., 2.5, 4.}});
    typename TestFixture::Spectrum u{};
    for (std::size_t k = 0; k * k < u.front().size(); ++k) {
        u[2][k * k] = .003 * this->bb;
        u[3][k * k] = k % 2 ? -u[2][0] : u[2][0];
    }
    auto thermal = u;
    double total = 0;
    auto const gas = this->gasAt(0);
    this->solver.stageRate(
        thermal, gas, this->rho, this->mu, this->gamma, 0, this->ratio, true, &total);
    std::array<double, 5> bins{};
    solver.stageRate(u, gas, this->rho, this->mu, this->gamma, 0, this->ratio, true, bins);
    ASSERT_GT(total, 0);
    EXPECT_NEAR(bins[1] + bins[2] + bins[3], total, 2e-12 * total);
    EXPECT_NEAR(bins[0] + bins[4], 0, 2e-12 * total);
    // For these head-on beams gamma = 2 +/- 0.4 v mu. Integrate the
    // invariant matrix element directly in mu to predict the linear split.
    double const s = 1.6 * 2.4, v = std::sqrt(1 - 1 / s);
    double norm = 0, wing = 0;
    for (int i = 0; i < 1024; ++i) {
        double const mu = (i + .5) / 1024;
        double const a = s * (1 - v * mu), b = s * (1 + v * mu);
        double const r = 1 / a + 1 / b;
        double const weight = a / b + b / a + r * (2 - r);
        norm += weight;
        wing += weight * .4 * v * mu;
    }
    EXPECT_NEAR(bins[1] / total, wing / norm, 2e-5);
    EXPECT_NEAR(bins[3], bins[1], 2e-12 * total);
}

TYPED_TEST(PairExchange, MonoenergeticPositronsAnnihilateOnColdElectrons) {
    auto bands = this->bands;
    constexpr std::array eps{.25, 1., 2., 3.};
    for (int g = 0; g < 3; ++g) {
        bands[g].upper = (g + .5) * this->rest;
    }
    TypeParam solver(bands, radiation::Redistribution::none, radiation::Compton::full, {{1., 2.}});
    constexpr double cold = 1.e-6, seed = 1.e-9;
    double const unit = this->rho * this->b * sqr(this->c.c);
    typename TestFixture::Gas const gas{0., 0., 0., 2 * unit * (3 * cold + 2 * seed)};
    typename TestFixture::Spectrum u{};
    std::array bins{0., seed};
    solver.stageRate(u, gas, this->rho, this->mu, this->gamma, 0, this->ratio, true, bins);
    // Dirac cross section times incident speed at gamma=2, in sigma_T c.
    double const p = std::sqrt(3.);
    double const rate = p / 16 * (13. / 3 * std::acosh(2.) - 5 / p);
    EXPECT_NEAR(-bins[1] / (seed * this->c.c), rate, 5e-6 * rate);
    double energy = 0, photons = 0;
    for (std::size_t g = 0; g < u.size(); ++g) {
        energy += u[g][0];
        photons += u[g][0] / eps[g];
    }
    ASSERT_GT(photons, 0);
    EXPECT_NEAR(this->ratio * photons / unit, -2 * bins[1], 1e-12 * seed * this->c.c);
    EXPECT_NEAR(energy / photons, 1.5, 4e-6);
    EXPECT_GT(u.back()[0], 0);
}

TYPED_TEST(PairExchange, DifferentLeptonBinsAnnihilateWithEachOther) {
    TypeParam solver(this->bands, radiation::Redistribution::none, radiation::Compton::full,
        {{1., 2.}});
    double const unit = this->rho * this->b * sqr(this->c.c);
    auto const rates = [&](double slow, double fast) {
        // Fix the background temperature as we change the excess densities.
        typename TestFixture::Gas const gas{
            0., 0., 0., 2 * unit * (3 * this->theta + slow + 2 * fast)};
        typename TestFixture::Spectrum u{};
        std::array bins{slow, fast};
        solver.stageRate(u, gas, this->rho, this->mu, this->gamma, 0, this->ratio, false, bins);
        double count = 0;
        for (std::size_t g = 0; g < u.size(); ++g) {
            count += u[g][0] / this->epsilon[g];
            auto const expected = this->isotropic(u[g][0]);
            for (std::size_t f = 1; f < u[g].size(); ++f) {
                EXPECT_NEAR(u[g][f], expected[f], 2e-13 * u[g][0]);
            }
        }
        EXPECT_NEAR(this->ratio * count / unit, -2 * (bins[0] + bins[1]), 1e-13 * this->c.c);
        return bins;
    };
    // Subtraction isolates the Dirac rate for collisions between unlike
    // bins. Both charge assignments give the same cross term.
    constexpr double slow = .3, fast = .2;
    auto const both = rates(slow, fast);
    double const p = std::sqrt(3.);
    double const cross = slow * fast * p / 16 * (13. / 3 * std::acosh(2.) - 5 / p);
    EXPECT_NEAR((rates(slow, 0)[0] - both[0]) / this->c.c, cross, 2e-12 * cross);
    EXPECT_NEAR((rates(0, fast)[1] - both[1]) / this->c.c, cross, 2e-12 * cross);
}

TYPED_TEST(PairExchange, KineticPressureAndCombinedImplicitExchange) {
    TypeParam solver(this->bands, radiation::Redistribution::none, radiation::Compton::full,
        {{1., 2., 5.}, .01});
    constexpr double beta = .35, seed = .06;
    std::array const initialBins{0., seed, 0.};
    // Construct the total stress tensor independently. Each gamma=2 lepton
    // contributes p²/(3 gamma) = 1/2 to the isotropic pressure.
    double const w = 1 / std::sqrt(1 - beta * beta);
    double const heat = 2 * this->b * this->theta, pressure = this->b * seed;
    double const h = w * (1 + 4 * this->b * seed + pressure + 4 * heat);
    double const unit = this->rho * sqr(this->c.c);
    typename TestFixture::Gas const before{h * beta * unit / this->c.c, 0., 0.,
        (h - (pressure + heat) / w - 1) * unit};
    auto const material = radiation::pairMaterial(
        initialBins, solver.pairGammas(), this->b, this->gamma);
    auto const state = radiation::comptonGas(before, this->rho, this->c.c, material.mass);
    auto const fluid = state.primitive(this->gamma);
    EXPECT_NEAR(material.pressure, pressure, 1e-14);
    EXPECT_NEAR(fluid.pressure, (pressure + heat) / w, 1e-14);
    double const temperature = radiation::comptonTemperature(
        fluid, this->c, this->mu, state[3], material.thermal, material.pressure);
    EXPECT_NEAR(temperature / this->rest, this->theta, 1e-10);

    double const dt = .01 / this->c.c;
    std::array const initial{this->isotropic(.001 * this->bb), this->isotropic(.002 * this->bb),
        this->isotropic(.003 * this->bb), this->isotropic(.004 * this->bb)};
    auto gas = before;
    auto u = initial, stage = initial;
    auto bins = initialBins, rates = initialBins;
    solver.solve(u, gas, this->rho, this->mu, this->gamma, dt, this->ratio, true, bins);
    solver.stageRate(stage, before, this->rho, this->mu, this->gamma, dt, this->ratio, true, rates);
    typename TestFixture::Gas transfer{};
    double surplus = 0;
    for (std::size_t i = 0; i < bins.size(); ++i) {
        EXPECT_GE(bins[i], 0);
        EXPECT_NEAR(bins[i] - initialBins[i], dt * rates[i], 2e-12);
        surplus += 2 * this->b * unit * (bins[i] - initialBins[i]);
    }
    for (std::size_t g = 0; g < u.size(); ++g) {
        surplus += this->ratio * (u[g][0] - initial[g][0]) / this->epsilon[g];
        for (std::size_t f = 0; f < u[g].size(); ++f) {
            double const change = u[g][f] - initial[g][f];
            EXPECT_NEAR(change, dt * stage[g][f], 2e-13 * this->bb);
            if (f < 4) {
                transfer[(f + 3) % 4] += this->ratio * change / (f == 0 ? 1 : this->c.c);
            }
        }
    }
    EXPECT_GT(surplus, 0);    // One extra photon for each three-photon event.
    for (int d = 0; d < 4; ++d) {
        EXPECT_NEAR(gas[d] - before[d], -transfer[d], 2e-13 * this->bb);
    }
}

TYPED_TEST(PairExchange, InvalidKineticGridOrStateLeavesInputsIntact) {
    auto const mode = radiation::Compton::full;
    auto const redistribution = radiation::Redistribution::none;
    for (auto const& model : {radiation::PairModel{{1.}}, radiation::PairModel{{2., 3.}},
             radiation::PairModel{{1., 1.}}, radiation::PairModel{{1., 3., 2.}}}) {
        EXPECT_THROW(TypeParam(this->bands, redistribution, mode, model), std::invalid_argument);
    }
    TypeParam solver(this->bands, redistribution, mode, {{1., 2.}});
    auto const reject = [&](auto bins) {
        typename TestFixture::Spectrum u{};
        u.back() = this->isotropic(.002 * this->bb);
        auto gas = this->gasAt(0);
        auto const initial = u;
        auto const seed = bins;
        EXPECT_THROW(solver.solve(
                         u, gas, this->rho, this->mu, this->gamma, .01, this->ratio, true, bins),
            std::logic_error);
        EXPECT_EQ(bins, seed);
        EXPECT_EQ(gas, this->gasAt(0));
        EXPECT_EQ(u, initial);
    };
    reject(std::array{.01});
    reject(std::array{.01, -.01});
    reject(std::array{0., 1.});    // Pair kinetic pressure exceeds total pressure.
}

constexpr double alpha = PhysicalConstants::fineStructure<double>(), pi = std::numbers::pi;
constexpr double coldThreeRate = alpha * (pi * pi - 9) / (2 * pi);

double threeRate(double s, double cutoff) {
    double count = 0, energy = 0;
    radiation::angular::pairs::threePhoton(s, cutoff, [&](double x, double weight) {
        EXPECT_GE(x, cutoff);
        EXPECT_LE(x, 1);
        EXPECT_GT(weight, 0);
        count += weight;
        energy += weight * x;
    });
    EXPECT_GT(count, 0);
    EXPECT_NEAR(energy, 2 * count / 3, 2e-13 * count);
    return count / 3;
}

TEST(ThreePhoton, OrePowellThresholdAndPositivePhaseSpace) {
    // The unresolved fraction at threshold starts at 5 cutoff²/(2 (pi² - 9)).
    EXPECT_NEAR(threeRate(1, 1e-5), coldThreeRate, 1e-7 * coldThreeRate);
    EXPECT_NEAR(threeRate(1 + 1e-9, 1e-5), coldThreeRate, 1e-7 * coldThreeRate);
    EXPECT_GT(threeRate(25, .01), 0);
}

TEST(ThreePhoton, SoftSlopeDependsOnCollisionSpeed) {
    // Lee (2020), Eqs. 1–2. Differencing two small cutoffs isolates the
    // infrared logarithm. Include gamma_cm² times the Møller speed 2 beta.
    for (double const beta : {.4, .8}) {
        double const v2 = beta * beta, s = 1 / (1 - v2);
        double const y = std::atanh(beta) / beta;
        double const born = .375 * ((3 - v2 * v2) * y - (2 - v2));
        double const delta = born * 2 * alpha / pi * ((1 + v2) * y - 1) * std::log(10.);
        EXPECT_NEAR(threeRate(s, 1e-4) - threeRate(s, 1e-3), delta, .01 * delta);
    }
}

TYPED_TEST(PairExchange, ThermalThreePhotonContinuumAndMultiplicity) {
    TypeParam both(this->bands, radiation::Redistribution::none, radiation::Compton::full,
        radiation::PairModel{{}, .01});
    constexpr double seed = .015, cold = 1e-6;
    double const unit = this->rho * this->b * sqr(this->c.c);
    typename TestFixture::Gas const gas{0., 0., 0., 2 * unit * (seed + 3 * cold * (1 + seed))};
    typename TestFixture::Spectrum line{}, total{};
    double z2 = seed, z = seed;
    this->solver.stageRate(line, gas, this->rho, this->mu, this->gamma, 0, this->ratio, true, &z2);
    both.stageRate(total, gas, this->rho, this->mu, this->gamma, 0, this->ratio, true, &z);
    double const events = z2 - z;
    double const expected = coldThreeRate * this->c.c * seed * (1 + seed);
    ASSERT_NEAR(events, expected, .001 * expected);    // Finite cutoff and temperature
    double photons = 0;
    for (std::size_t g = 0; g < total.size(); ++g) {
        photons += (total[g][0] - line[g][0]) / this->epsilon[g];
    }
    EXPECT_NEAR(this->ratio * photons / unit, 3 * events, 1e-9 * events);
    EXPECT_GT(total[0][0] - line[0][0], .1 * photons);
    EXPECT_GT(total[1][0] - line[1][0], .1 * photons);
}

TEST(ThreePhoton, InverseThresholdAndLeptonEnergies) {
    auto const total = [](double a, double b, double c, double cutoff) {
        double sum = 0, moment = 0;
        radiation::angular::pairs::inverseThree(a, b, c, cutoff, [&](double g, double weight) {
            EXPECT_GE(g, 1.);
            EXPECT_GE(weight, 0.);
            sum += weight;
            moment += g * weight;
        });
        EXPECT_NEAR(moment, .5 * (a + b + c) * sum, 1e-13 * sum);
        return sum;
    };
    EXPECT_EQ(total(.66, .66, .66, .01), 0.);
    EXPECT_EQ(total(.001, 2., 2., .1), 0.);
    EXPECT_GT(total(.5, .9, 1., .01), 0.);
    EXPECT_EQ(total(.5, .9, 1., .01), total(1., .5, .9, .01));
    // At equal energies and P < e the resultant momentum has density
    // P²/(2e³). Integrate the threshold matrix X=27 and v≈sqrt(L²-P²)/2.
    constexpr double e = 2. / 3 + 1e-6;
    double const expected = 27 * pi * sqr(9 * e * e - 4) / (64 * std::pow(e, 6));
    EXPECT_NEAR(total(e, e, e, .01), expected, 1.e-4 * expected);
}

TEST(ThreePhoton, DiluteThermalRatesAgree) {
    // In a classical bath of unit fugacities, n_e/n_gamma=K2(1/theta)/(2 theta²)
    // per charge and n_gamma (hbar/m_e c)^3 = 2 theta³/pi². Compare event
    // rates in c sigma_T n_gamma², integrating the two different entrance
    // phase spaces independently (before projection onto transport bins).
    constexpr double theta = .5, cutoff = .1;
    double forward = 0;
    auto const pair = [&](double q, double weight) {
        double const s = 1 + q * q;
        double photons = 0;
        radiation::angular::pairs::threePhoton(s, cutoff,
            [&](double, double value) { photons += value; });
        forward += weight * q * q * std::cyl_bessel_k(1., 2 * std::sqrt(s) / theta) * photons / 3;
    };
    radiation::kn::integrate<10>(0., 1., pair);
    radiation::kn::integrate<10>(1., 7., pair);
    forward /= std::pow(theta, 5);

    // Draw three independent Wien photon energies with density y² exp(-y)/2.
    std::array<std::array<double, 2>, 16> gas;
    int index = 0;
    auto const photon = [&](double y, double weight) {
        gas[index++] = {theta * y, .5 * weight * y * y * std::exp(-y)};
    };
    radiation::kn::integrate<8>(0., 4., photon);
    radiation::kn::integrate<8>(4., 18., photon);
    double inverse = 0;
    for (int i = 0; i < index; ++i) {
        for (int j = 0; j <= i; ++j) {
            for (int k = 0; k <= j; ++k) {
                double const weight = gas[i][1] * gas[j][1] * gas[k][1] *
                    (i == k ? 1 : i == j || j == k ? 3 : 6);
                radiation::angular::pairs::inverseThree(gas[i][0], gas[j][0], gas[k][0],
                    cutoff, [&](double, double value) { inverse += weight * value; });
            }
        }
    }
    inverse *= alpha * std::pow(theta, 3) / (16 * pi);
    ASSERT_GT(forward, 0.);
    EXPECT_NEAR(inverse, forward, .03 * forward);
}

TEST(ThreePhoton, RadiativeCaptureColdLimitAndRecoil) {
    auto const capture = [](double a, double b) {
        double sum = 0, energy = 0;
        radiation::angular::pairs::ps::capture(1.e-12, a, b, [&](double x, double weight) {
            EXPECT_GT(x, 0.);
            EXPECT_GE(weight, 0.);
            sum += weight;
            energy += x * weight;
        });
        return std::array{sum, energy};
    };
    // Average the 1/v Coulomb limit over the relative Maxwell distribution.
    double const asymptote = 128 * std::sqrt(pi) * alpha * std::exp(-4.) * 1e6;
    EXPECT_NEAR(capture(0, 0)[0], asymptote, 1.e-5 * asymptote);
    EXPECT_EQ(capture(1, 2)[0], 0.);    // Beyond the slow relative momentum domain.
    EXPECT_GT(capture(2, 2)[0], 0.);    // Slow co-propagating pairs.
    constexpr double q = .005, s = 1 + q * q, g = 2 * s - 1;
    double const zeta = alpha * std::sqrt(s) / (2 * q);
    double const rate = 128 * pi * std::pow(zeta, 5) / sqr(1 + zeta * zeta) *
        std::exp(-4 * zeta * std::atan(1 / zeta)) / (1 - std::exp(-2 * pi * zeta)) * s / g;
    auto const [events, energy] = capture(1, g);
    EXPECT_NEAR(events, rate, 1e-10 * rate);
    double const binding = sqr(alpha) / 4;
    EXPECT_NEAR(energy / events, q * q + binding * (1 - binding / 4), 1e-15);
}

TYPED_TEST(PairExchange, PositroniumFormationBranchesAndCapturePhoton) {
    TypeParam both(this->bands, radiation::Redistribution::none, radiation::Compton::full,
        {{}, 0., true});
    constexpr double seed = .02;
    double const unit = this->b * this->rho * sqr(this->c.c);
    typename TestFixture::Gas const gas{0., 0., 0., 2 * unit * (seed + 3.e-5 * (1 + seed))};
    typename TestFixture::Spectrum bare{}, ps{};
    double direct = seed;
    this->solver.stageRate(bare, gas, this->rho, this->mu, this->gamma, 0, this->ratio, true, &direct);
    std::array z{seed, 0., 0.};
    both.stageRate(ps, gas, this->rho, this->mu, this->gamma, 0, this->ratio, true, z);
    double const formed = z[1] + z[2];
    EXPECT_GT(formed, 0.);
    EXPECT_NEAR(z[2], 3 * z[1], 1.e-13 * formed);
    EXPECT_NEAR(direct - z[0], formed, 1.e-12 * formed);
    double photons = 0;
    for (std::size_t i = 0; i < ps.size(); ++i) {
        photons += (ps[i][0] - bare[i][0]) / this->epsilon[i];
    }
    EXPECT_NEAR(this->ratio * photons / unit, formed, 1.e-12 * formed);
}

TYPED_TEST(PairExchange, BoundVacuumLifetimeMultiplicityAndBulkDilation) {
    auto bands = this->bands;
    for (auto& band : bands) {
        band.scattering = 0;
    }
    TypeParam solver(bands, radiation::Redistribution::none, radiation::Compton::full,
        {{}, 0., true});
    constexpr double seed = .025, beta = .6;
    double const unit = this->rho * sqr(this->c.c);
    double const mass = seed * this->b * (2 - sqr(alpha) / 4);
    for (int k : {1, 2}) {
        double const life = (k == 1 ? PhysicalConstants::paraPositroniumLifetime<double>() :
            PhysicalConstants::orthoPositroniumLifetime<double>()) * getUnits().s2code();
        double const w = 1 / std::sqrt(1 - beta * beta);
        auto gas = this->gasAt(0, beta);
        gas[0] += unit * mass * w * beta / this->c.c;
        gas[3] += unit * mass * w;
        typename TestFixture::Spectrum u{};
        std::array<double, 3> z{};
        z[k] = seed;
        solver.stageRate(u, gas, this->rho, this->mu, this->gamma, 0, this->ratio, true, z);
        EXPECT_EQ(z[0], 0.);
        EXPECT_EQ(z[3 - k], 0.);
        EXPECT_NEAR(-z[k] * life / seed, 1 / w, 2.e-12);
        double photons = 0;
        for (std::size_t i = 0; i < u.size(); ++i) {
            photons += u[i][0] / this->epsilon[i];
        }
        EXPECT_NEAR(this->ratio * photons / (unit * this->b), -(k + 1) * z[k], -1.e-12 * z[k]);

        // In a resting bath, backward Euler at one proper lifetime
        // leaves half of the atoms, even with no Thomson opacity.
        gas = this->gasAt(0);
        gas[3] += unit * mass;
        z[k] = seed;
        u = {};
        solver.solve(u, gas, this->rho, this->mu, this->gamma, life, this->ratio, true, z);
        EXPECT_NEAR(z[k], .5 * seed, 1e-13);
        if (k == 1) {
            EXPECT_GT(u[1][0], 10000 * u[0][0]);
        } else {
            EXPECT_GT(u[0][0], .1 * u[1][0]);
        }
    }
}

TYPED_TEST(PairExchange, InverseTripleRateCountsThresholdAndCubicScaling) {
    // One line at 0.8 m_e c² lies below the two-photon threshold.
    auto bands = this->bands;
    bands[0].upper = 1.6 * this->rest;
    bands[1].upper = 2. * this->rest;
    bands[2].upper = 2.4 * this->rest;
    TypeParam inverse(bands, radiation::Redistribution::none, radiation::Compton::full,
        {{1., 1.5, 2.}, .01, false, true});
    TypeParam direct(bands, radiation::Redistribution::none, radiation::Compton::full,
        {{1., 1.5, 2.}, .01});
    double integral = 0;
    radiation::angular::pairs::inverseThree(.8, .8, .8, .01,
        [&](double, double weight) { integral += weight; });
    double previous = 0;
    for (double f : {.02, .04}) {
        typename TestFixture::Spectrum u{};
        u[0] = this->isotropic(f * this->bb);
        auto before = u;
        std::array<double, 3> z{}, off{};
        auto const gas = this->gasAt(0);
        direct.stageRate(before, gas, this->rho, this->mu, this->gamma, 0, this->ratio, true, off);
        inverse.stageRate(u, gas, this->rho, this->mu, this->gamma, 0, this->ratio, true, z);
        double const pairs = z[0] + z[1] + z[2];
        double const count = f * this->bb / (.8 * this->electron * sqr(this->c.c));
        double const background = this->rho * this->b / this->electron;
        double const wave = this->c.hbar / (this->electron * this->c.c);
        double const expected = pi * alpha / 32 * integral * sqr(count / background) *
            count * std::pow(wave, 3) * this->c.c;
        ASSERT_GT(pairs, 0);
        EXPECT_EQ(off[0] + off[1] + off[2], 0.);
        EXPECT_NEAR(pairs, expected, 1e-11 * expected);
        EXPECT_NEAR(z[0] + 1.5 * z[1] + 2 * z[2], 1.2 * pairs, 1e-11 * pairs);
        double const lost = (before[0][0] - u[0][0]) * this->ratio /
            (.8 * this->rho * sqr(this->c.c) * this->b);
        EXPECT_NEAR(lost, 3 * pairs, 1e-8 * pairs);
        if (previous > 0) {
            EXPECT_NEAR(pairs, 8 * previous, 1e-12 * pairs);
        }
        previous = pairs;
    }
}

TYPED_TEST(PairExchange, KineticComptonCoolingAndRecoil) {
    // Put the soft incident line on an interior node and resolve all
    // Thomson shifts for gamma=1.25, from 1/4 to 4 times the line energy.
    for (bool cold : {false, true}) {
        double const x = cold ? .3 : .0001;
        std::array<radiation::FrequencyGroup, 5> bands{};
        std::array const edges{.25, .75, 1.25, 4., std::numeric_limits<double>::infinity()};
        constexpr std::array centers{.125, .5, 1., 2.625, 5.375};
        for (std::size_t i = 0; i < bands.size(); ++i) {
            bands[i] = {edges[i] * x * this->rest, 0., 1.};
        }
        radiation::PairModel model{{1., 1.25, 2.}};
        TypeParam off(bands, radiation::Redistribution::none, radiation::Compton::full, model);
        model.cooling = true;
        TypeParam on(bands, radiation::Redistribution::none, radiation::Compton::full, model);
        constexpr double seed = .02;
        double const rho = 1.e-16 * this->rho, line = 1.e-17 * this->bb;
        double const unit = rho * sqr(this->c.c) * this->b;
        typename TestFixture::Gas const gas{0., 0., 0.,
            2 * unit * (3 * this->theta + (cold ? 1 : 1.25) * seed)};
        std::array<typename TestFixture::Moments, 5> u{};
        u[2] = this->isotropic(line);
        auto baseline = u;
        std::array<double, 3> z{};
        z[cold ? 0 : 1] = seed;
        auto initial = z;
        on.updateTransport(this->theta * this->rest, 0., z);
        off.updateTransport(this->theta * this->rest);
        double const extra = on.transportExtinction(2) - off.transportExtinction(2);
        EXPECT_GT(extra, 0.);
        EXPECT_LE(extra, 2 * seed);
        if (!cold) {
            EXPECT_NEAR(extra, 2 * seed, .001 * seed);
        }
        on.stageRate(u, gas, rho, this->mu, this->gamma, 0, this->ratio, true, z);
        off.stageRate(baseline, gas, rho, this->mu, this->gamma, 0, this->ratio, true, initial);
        double gain = 0, count = 0, recoil = 0, leptons = 0;
        for (std::size_t i = 0; i < u.size(); ++i) {
            double const diff = (u[i][0] - baseline[i][0]) * this->ratio / (line * this->c.c);
            gain += diff;
            count += diff / centers[i];
        }
        for (std::size_t i = 0; i < z.size(); ++i) {
            double const change = (z[i] - initial[i]) * 2 * unit / (line * this->c.c);
            leptons += change;
            recoil += change * model.gammas[i];
        }
        EXPECT_NEAR(count, 0., 2e-12);
        EXPECT_NEAR(leptons, 0., 2e-12);
        EXPECT_NEAR(gain, -recoil, 2e-12);
        if (cold) {
            EXPECT_GT(recoil, 0.);
        } else {
            double const thomson = 2 * seed * (4. / 3) * (sqr(1.25) - 1);
            EXPECT_NEAR(gain, thomson, .01 * thomson);
        }
    }
}

TYPED_TEST(PairExchange, ExtendedProcessesReflectWithTransverseBulkVelocity) {
    TypeParam solver(this->bands, radiation::Redistribution::none, radiation::Compton::full,
        {{1., 2.}, .01, true, true, true});
    // Exercise the streamed 3D scattering path and all three new reactions.
    // The free shell starts at rest, so the entire excess is cold mass.
    constexpr double beta = .35;
    double const w = 1 / std::sqrt(1 - beta * beta);
    double const mass = this->b * (.03 + .003 * radiation::positroniumMass);
    typename TestFixture::Spectrum previous{};
    std::array<double, 4> first{};
    for (double sign : {-1., 1.}) {
        auto gas = this->gasAt(0, sign * beta);
        gas[1] = gas[0] + this->rho * this->c.c * mass * w * sign * beta;
        gas[0] = 0;
        gas[3] += this->rho * sqr(this->c.c) * mass * w;
        std::array z{.015, 0., .001, .002};
        typename TestFixture::Spectrum u{};
        for (auto& band : u) {
            band = this->isotropic(.002 * this->bb);
        }
        solver.stageRate(u, gas, this->rho, this->mu, this->gamma, 0, this->ratio, false, z);
        EXPECT_GT(z[1], 0.);
        if (sign < 0) {
            previous = u;
            first = z;
            continue;
        }
        for (std::size_t k = 0; k < z.size(); ++k) {
            EXPECT_NEAR(z[k], first[k], 5e-12 * this->c.c);
        }
        double flux = 0;
        double const scale = this->bb * this->c.c;
        for (std::size_t i = 0; i < u.size(); ++i) {
            EXPECT_NEAR(u[i][0], previous[i][0], 5e-12 * scale);
            EXPECT_NEAR(u[i][1], 0., 5e-12 * scale);
            EXPECT_NEAR(u[i][2], -previous[i][2], 5e-12 * scale);
            EXPECT_NEAR(u[i][3], 0., 5e-12 * scale);
            flux += u[i][2];
        }
        EXPECT_GT(flux, 0.);
    }
}

namespace ps = radiation::angular::pairs::ps;

TEST(Positronium, PhotoionizationEdgeAndMilneBalance) {
    double const threshold = 256 * pi * std::exp(-4.) / std::pow(alpha, 3);
    for (auto level : {ps::Level::ground, ps::Level::twoS, ps::Level::twoP}) {
        double const edge = ps::ionizationEdge(level);
        EXPECT_EQ(ps::photoCrossSection(level, std::nextafter(edge, 0.)), 0.);
        double const ratio = level == ps::Level::ground ? 1 :
            std::exp(-4.) * (level == ps::Level::twoS ? 128 : 352. / 3);
        EXPECT_NEAR(ps::photoCrossSection(level, edge), ratio * threshold, 1e-12 * threshold);
        double const b = ps::energyDefect(level);
        double const energy = edge + b;
        double const q2 = (energy - edge) * (1 - .5 * b);
        double const root = std::sqrt(1 + q2);
        double const occupation = level == ps::Level::twoP ? 3 : 1;
        // Milne relation in the nonrelativistic dipole approximation.
        double const expected = 4 * occupation * sqr(b + q2) *
            ps::photoCrossSection(level, energy);
        EXPECT_NEAR(ps::detail::weightedRate(std::sqrt(q2), root, level), expected, 4e-5 * expected);
        double probability = 0, mean = 0;
        ps::dissociate(level, energy, [&](double gamma, double w) {
            EXPECT_GE(gamma, 1.);
            EXPECT_GE(w, 0.);
            probability += w;
            mean += gamma * w;
        });
        EXPECT_NEAR(probability, 1., 1e-14);
        EXPECT_NEAR(2 * mean, 2 - b + energy, 3e-14);
    }
}

TYPED_TEST(PairExchange, ExcitedCaptureAndSpinConservingCascade) {
    radiation::PairModel model{{}, 0., true};
    model.excitedPositronium = true;
    TypeParam capture(this->bands, radiation::Redistribution::none, radiation::Compton::full, model);
    constexpr double seed = .02;
    double const unit = this->b * this->rho * sqr(this->c.c);
    typename TestFixture::Gas gas{0., 0., 0., 2 * unit * (seed + 3.e-5 * (1 + seed))};
    typename TestFixture::Spectrum u{};
    std::array<double, 7> z{seed};
    capture.stageRate(u, gas, this->rho, this->mu, this->gamma, 0, this->ratio, true, z);
    for (int i : {1, 3, 5}) {
        EXPECT_GT(z[i], 0.);
        EXPECT_NEAR(z[i + 1], 3 * z[i], 1e-12 * z[i]);
    }
    auto bands = this->bands;
    for (auto& group : bands) {
        group.scattering = 0;
    }
    TypeParam vacuum(bands, radiation::Redistribution::none, radiation::Compton::full, model);
    for (int k : {3, 4, 5, 6}) {
        bool const cascade = k >= 5;
        int const spin = (k - 1) % 2;
        double const life = getUnits().s2code() *
            (cascade ? radiation::angular::pairs::ps::decay_rates::twoPLifetime :
                8 * (spin == 0 ? PhysicalConstants::paraPositroniumLifetime<double>() :
                                PhysicalConstants::orthoPositroniumLifetime<double>()));
        gas = this->gasAt(0);
        gas[3] += unit * seed * radiation::excitedPsMass;
        z = {};
        z[k] = seed;
        u = {};
        vacuum.stageRate(u, gas, this->rho, this->mu, this->gamma, 0, this->ratio, true, z);
        EXPECT_NEAR(-z[k] * life, seed, 1e-13);
        EXPECT_NEAR(z[1 + spin] * life, cascade ? seed : 0., 1e-13);
        EXPECT_EQ(z[2 - spin], 0.);
        double count = 0;
        for (std::size_t i = 0; i < u.size(); ++i) {
            count += u[i][0] / this->epsilon[i];
        }
        EXPECT_NEAR(this->ratio * count * life / unit, seed * (cascade ? 1 : 2 + spin), 1e-12);
        u = {};
        z = {};
        z[k] = seed;
        vacuum.solve(u, gas, this->rho, this->mu, this->gamma, life, this->ratio, true, z);
        EXPECT_NEAR(z[k], .5 * seed, 1e-13);
        if (cascade) {
            double const decay = (spin == 0 ? ps::paraSeconds : ps::orthoSeconds) *
                getUnits().s2code();
            EXPECT_NEAR(z[1 + spin], .5 * seed / (1 + life / decay), 1e-13);
        }
    }
}

TYPED_TEST(PairExchange, PhotoionizationConsumesOnePhotonAndReleasesBothCharges) {
    auto bands = this->bands;
    // The first representative is above the n=2 edge and below 1S.
    double const x = .5 * ps::binding;
    bands[0].upper = 2 * x * this->rest;
    radiation::PairModel model{{1., 1.0001, 2.}, 0., true};
    model.excitedPositronium = true;
    TypeParam off(bands, radiation::Redistribution::none, radiation::Compton::full, model);
    model.photoionization = true;
    TypeParam on(bands, radiation::Redistribution::none, radiation::Compton::full, model);
    double const unit = this->b * this->rho * sqr(this->c.c);
    double const energy = .02 * x * unit;
    double const seed = .01;
    for (int k : {3, 4, 5, 6, 7, 8}) {
        typename TestFixture::Spectrum u{};
        u[0] = this->isotropic(energy);
        auto reference = u;
        std::array<double, 9> z{};
        z[k] = seed;
        auto base = z;
        auto gas = this->gasAt(0);
        gas[3] += unit * seed * (k < 5 ? radiation::positroniumMass : radiation::excitedPsMass);
        off.stageRate(reference, gas, this->rho, this->mu, this->gamma, 0, this->ratio, true, base);
        on.stageRate(u, gas, this->rho, this->mu, this->gamma, 0, this->ratio, true, z);
        double const rate = z[0] + z[1] + z[2];
        if (k < 5) {
            EXPECT_EQ(rate, 0.);
            EXPECT_EQ(u, reference);
            continue;
        }
        EXPECT_GT(z[0], 0.);
        EXPECT_GT(z[1], 0.);
        EXPECT_EQ(z[2], 0.);
        auto const level = k < 7 ? ps::Level::twoS : ps::Level::twoP;
        double const expected = seed * .02 * ps::photoCrossSection(level, x) * this->c.c;
        EXPECT_NEAR(rate, expected, 1e-11 * expected);
        EXPECT_NEAR(base[k] - z[k], rate, 1e-9 * rate);
        double const lost = (reference[0][0] - u[0][0]) * this->ratio / (x * unit);
        EXPECT_NEAR(lost, rate, 1e-9 * rate);
        EXPECT_NEAR((z[0] + 1.0001 * z[1]) / rate, 1 + .5 * (x - ps::binding / 4), 1e-12);
    }
}

TEST(ThreePhoton, DirectionalKernelMatchesDirectMatrix) {
    using namespace radiation::angular::pairs;
    std::vector<double> values;
    DirectionalMatrix matrix(values, .01, 6.);
    for (double s : {1.001, 1.47, 3.17, 8.8, 40.}) {
        for (std::array<double, 3> x : {std::array{.018, .985, .997},
                 std::array{.34, .78, .88}, std::array{.59, .68, .73}}) {
            double const exact = three_detail::AxisRule(s).average(s, x);
            EXPECT_NEAR(matrix(s, x), exact, .012 * exact) << s << " " << x[0];
            EXPECT_EQ(matrix(s, x), matrix(s, {x[2], x[0], x[1]}));
        }
    }
    auto const impossible = [](double, double, double, auto const&) { FAIL() << "forbidden event"; };
    directionalThree(1., .5, .5, .01, matrix, impossible);    // threshold
    directionalThree(3., .01, .01, .01, matrix, impossible);  // COM cutoff
    EXPECT_LE(values.size() * sizeof(double), 4u << 20);
}

TYPED_TEST(PairExchange, DirectionalThreePhotonIsotropicLimit) {
    // In the comoving isotropic limit compare with the independent
    // threshold-resolved continuum integral, below the binary threshold.
    auto bands = this->bands;
    bands[0].upper = 1.6 * this->rest;
    bands[1].upper = 1.8 * this->rest;
    radiation::PairModel model{{}, .01, false, true};
    TypeParam integral(bands, radiation::Redistribution::none, radiation::Compton::full, model);
    model.anisotropicThreePhoton = true;
    TypeParam angular(bands, radiation::Redistribution::none, radiation::Compton::full, model);
    auto const gas = this->gasAt(0);
    auto rate = [&](auto& solver, bool slab) {
        double z = 0;
        typename TestFixture::Spectrum u{};
        u[0] = this->isotropic(.02 * this->bb);
        solver.stageRate(u, gas, this->rho, this->mu, this->gamma, 0, this->ratio, slab, &z);
        return z;
    };
    double const reference = rate(integral, true);
    ASSERT_GT(reference, 0.);
    EXPECT_NEAR(rate(angular, true), reference, .03 * reference);
    EXPECT_NEAR(rate(angular, false), reference, .08 * reference);
}

TYPED_TEST(PairExchange, DirectionalThreePhotonImplicitMovingBath) {
    auto const& c = this->c;
    std::array<radiation::FrequencyGroup, 2> const bands{{{.6 * this->rest, 0, 1},
        {std::numeric_limits<double>::infinity(), 0, 1}}};
    // At representatives .3 and .9, no two rays can make a free pair.
    radiation::PairModel model{{}, .01, false, true};
    model.anisotropicThreePhoton = true;
    TypeParam solver(bands, radiation::Redistribution::none, radiation::Compton::full, model);
    auto gas = this->gasAt(0, .3);
    auto const initial = gas;
    std::array u{this->isotropic(.001 * this->bb), this->isotropic(.01 * this->bb)};
    auto const before = u;
    double z = 0;
    solver.solve(u, gas, this->rho, this->mu, this->gamma, .0001 / c.c, this->ratio, true, &z);
    EXPECT_GT(z, 0.);
    for (int i : {0, 1}) {
        double const radiation = u[0][i] + u[1][i] - before[0][i] - before[1][i];
        double const material = i ? (gas[0] - initial[0]) * c.c : gas[3] - initial[3];
        EXPECT_NEAR(material + this->ratio * radiation, 0., 2e-13 * this->rho * sqr(c.c));
    }
}

TYPED_TEST(PairExchange, DirectionalThreePhotonParallelAndOpposedPencils) {
    using namespace radiation::angular::pairs;
    // At the two representatives 0.8 and 1.7, two photons of either
    // energy and a third from the opposite beam give s=2ab.
    auto bands = this->bands;
    bands[0].upper = 1.6 * this->rest;
    bands[1].upper = 1.8 * this->rest;
    // Span the full boosted spectrum, including the abb endpoint above 3.
    radiation::PairModel model{{1., 1.5, 3.5}, .01};
    TypeParam off(bands, radiation::Redistribution::none, radiation::Compton::full, model);
    model.inverseThreePhoton = model.anisotropicThreePhoton = true;
    TypeParam on(bands, radiation::Redistribution::none, radiation::Compton::full, model);
    model.anisotropicLeptons = true;
    TypeParam resolved(bands, radiation::Redistribution::none, radiation::Compton::full, model);
    double const a = .8, b = 1.7;
    double const e = .04 * this->bb;
    double const count = e / (this->electron * sqr(this->c.c));
    double const background = this->rho * this->b / this->electron;
    double const wave = this->c.hbar / (this->electron * this->c.c);
    double const s = 2 * a * b;
    double const matrix = three_detail::AxisRule(s).average(s, {.5, .5, 1.});
    double const scale = 3 * pi * alpha / 32 * std::sqrt(1 - 1 / s) * matrix *
        sqr(count / background) * count * std::pow(wave, 3) * this->c.c;
    double const aab = scale / (a * a * b), abb = scale / (a * b * b);
    for (bool slab : {true, false}) {
        for (double sign : {1., -1.}) {
            typename TestFixture::Spectrum u{};
            for (std::size_t f = 0; f * f < u[0].size(); ++f) {
                u[0][f * f] = a * e;
                u[1][f * f] = (f % 2 ? sign : 1.) * b * e;
            }
            auto reference = u;
            auto const gas = this->gasAt(0);
            std::array<double, 3> z{}, base{}, angular{};
            auto differential = u;
            resolved.stageRate(differential, gas, this->rho, this->mu, this->gamma, 0,
                this->ratio, slab, angular);
            off.stageRate(reference, gas, this->rho, this->mu, this->gamma, 0, this->ratio, slab, base);
            on.stageRate(u, gas, this->rho, this->mu, this->gamma, 0, this->ratio, slab, z);
            if (sign > 0) {
                EXPECT_EQ(angular, base);
                EXPECT_EQ(u, reference);
                EXPECT_EQ(z, base);
                continue;
            }
            double const produced = z[0] + z[1] + z[2] - base[0] - base[1] - base[2];
            EXPECT_NEAR(produced, aab + abb, 2e-9 * (aab + abb));
            double number = 0, energy = 0;
            for (int l = 0; l < 3; ++l) {
                number += angular[l] - base[l];
                energy += model.gammas[l] * (angular[l] - base[l]);
            }
            EXPECT_NEAR(number, produced, 2e-9 * produced);
            EXPECT_NEAR(energy, .5 * ((2 * a + b) * aab + (a + 2 * b) * abb), 3e-9 * produced);
            EXPECT_GT(std::abs(angular[0] - z[0]), .001 * produced);
            double const factor = this->ratio / (this->b * this->rho * sqr(this->c.c));
            for (std::size_t f = 0; f * f < u[0].size(); ++f) {
                double const left = factor * (reference[0][f * f] - u[0][f * f]) / a;
                double const right = factor * (reference[1][f * f] - u[1][f * f]) / b;
                EXPECT_NEAR(left, 2 * aab + abb, 1e-8 * produced);
                EXPECT_NEAR(right, (f % 2 ? -1 : 1) * (aab + 2 * abb), 1e-8 * produced);
            }
        }
    }
}

TEST(Positronium, ThirdShellCoulombFactors) {
    double const threshold = ps::photoCrossSection(ps::Level::ground, ps::ionizationEdge(ps::Level::ground));
    // Direct Coulomb radial integrals at threshold and w=1.
    constexpr std::array edgeRatio{3.994353510435, 4.130215874736, 2.869413134027};
    constexpr std::array doubleRatio{.929399989908, .684038392572, .237926397416};
    constexpr std::array asymmetry{2., 31. / 23, 7. / 8};
    for (int i = 0; i < 3; ++i) {
        auto const level = static_cast<ps::Level>(i + 3);
        double const b = ps::energyDefect(level);
        double const edge = ps::ionizationEdge(level);
        EXPECT_EQ(ps::photoCrossSection(level, std::nextafter(edge, 0.)), 0.);
        EXPECT_NEAR(ps::photoCrossSection(level, edge) / threshold, edgeRatio[i], 1e-10);
        double const q2 = b / (1 - b);
        double const energy = edge + q2 / (1 - .5 * b);
        EXPECT_NEAR(ps::photoCrossSection(level, energy) / threshold, doubleRatio[i], 1e-10);
        double const polar = ps::detail::polarWeight(level, std::sqrt(q2), std::sqrt(1 + q2), 1.);
        EXPECT_NEAR(polar, .5 - .25 * asymmetry[i], 1e-14);
    }
}

TEST(Positronium, RelativisticSpinTracesAndIntegratedCrossSections) {
    // Independent spin-projector traces at mu=.9 and the integrated
    // expressions (7.7)-(7.8) in arXiv:2510.26773.
    for (double q : {1., 5.}) {
        double const r = std::sqrt(1 + q * q);
        for (bool ortho : {false, true}) {
            double const expected = q == 1 ? (ortho ? 4.52079314329542 : 2.197029286736783) :
                                             (ortho ? 14.7208852862822 : 1.81318553887093);
            double const point = q == 1 ? (ortho ? 3.72217348922978 : 1.97498330029295) :
                                          (ortho ? 15.5927032183559 : 1.15069092452824);
            ps::detail::AngularDensity const angular(q, r, ortho);
            EXPECT_NEAR(angular(.19), point, 1e-12);
            double const ratio = ps::detail::continuumRatio(q, r, ortho);
            EXPECT_NEAR(ratio * (ortho ? 16. : 16. / 3) / (r * r), expected, 1e-12);
            double sum = 0;
            for (int i = 0; i < 32; ++i) {
                radiation::kn::integrate<12>(i / 32., (i + 1) / 32., [&](double mu, double w) {
                    double const d = angular(1 - mu * mu);
                    EXPECT_GT(d, 0.);
                    sum += 2 * w * d;
                });
            }
            EXPECT_NEAR(sum, expected, 1e-11);
        }
    }
}

TEST(Positronium, OrbitalRelativisticSpinProjections) {
    // P reference from the massive e+e- results in 2607.26739 (6.3)-(6.6).
    // D reference from a separate spinor calculation, differentiating all
    // eight diagrams numerically and removing the spatial Hessian trace.
    struct Ref {
        int l;
        double q, singlet, triplet, mu, paraDensity, orthoDensity;
    };
    for (auto const& test : {
             Ref{1, 1., 3.362497256929242, 2.6570554440001424, .5, 4.46328910573, 8.17798416629},
             Ref{2, .5, 1.49113234481, 1.53106310684, .5, .38163596841, .37715507237},
             Ref{2, 1., 7.14050839267, 7.80342039081, .5, .217658630494, .166960720094},
             Ref{2, 3., 1577.92656790, 2011.01757273, .5, .02087798233, .01015235056}}) {
        double const q = test.q, r = std::sqrt(1 + q * q);
        for (bool triplet : {false, true}) {
            double const expected = triplet ? test.triplet : test.singlet;
            double const ratio = ps::detail::continuumRatio(q, r, triplet, test.l);
            EXPECT_NEAR(ratio, expected, 1e-9 * expected);
            double const total = (triplet ? 3 : 1) * (test.l == 1 ? 16. : 1280. / 3) *
                ratio / std::pow(r, 2 * test.l + 2);
            ps::detail::OrbitalDensity const kernel(q, r, triplet, test.l);
            auto const angular = [&](double mu) {
                return kernel(1 - mu * mu) / (1 - kernel.x * mu * mu);
            };
            double const ref = triplet ? test.orthoDensity : test.paraDensity;
            EXPECT_NEAR(angular(test.mu) / (test.l == 1 ? 1 : total), ref, 1e-9 * ref);
            double integral = 0;
            for (int i = 0; i < 32; ++i) {
                radiation::kn::integrate<12>(i / 32., (i + 1) / 32., [&](double mu, double w) {
                    double const value = angular(mu);
                    EXPECT_GT(value, 0.);
                    integral += 2 * w * value;
                });
            }
            EXPECT_NEAR(integral, total, 3e-12 * total);
            EXPECT_NEAR(ps::detail::continuumRatio(0., 1., triplet, test.l), 1., 1e-14);
        }
    }
}

TEST(Positronium, FiniteMassProjectorAgainstComplexSpinors) {
    // Independent complex 4x4 trace with 9 by 18 angular nodes, projected
    // before squaring. Use 1S, 2P and 3D at cos(theta) = .6. These are
    // bare dG/dmu before the external state and overlap factors.
    constexpr double reference[2][3][2] = {
        {{2.06213274400984834, 3.76751572709119416},
            {6.45757356530287112, 17.11868879500674988},
            {150.08610538435549, 459.69956503913622}},
        {{1.16088868676581392, 2.2453986346643654},
            {5.14435721117697321, 11.08645713886298517},
            {107.75952901032834, 288.46156901678869}}};
    for (int i : {0, 1}) {
        double const q = i == 0 ? .5 : 1.;
        double const root = std::hypot(1., q);
        auto const leading = ps::projection::Reaction(q, .6, 0.).project();
        for (int l = 0; l <= 2; ++l) {
            int const n = l + 1;
            double const b = ps::binding / (n * n);
            ps::projection::Reaction const reaction(q, .6, b * (1 - b/4));
            auto const projected = reaction.project();
            auto const reversed = ps::projection::Reaction(q, -.6, b * (1 - b/4)).project();
            for (int s = 0; s < 2; ++s) {
                double const expected = reference[i][l][s];
                EXPECT_NEAR(projected[l][s], expected, 3.e-12 * expected);
                EXPECT_NEAR(reversed[l][s], expected, 3.e-12 * expected);
                double const zero = l == 0 ? ps::detail::AngularDensity(q, root, s)(.64) :
                    ps::detail::OrbitalDensity(q, root, s, l)(.64) / (1 - .36*sqr(q/root));
                EXPECT_NEAR(leading[l][s], zero, 2.e-12 * zero);
                EXPECT_GT(std::abs(projected[l][s] - zero), 1.e-8 * zero);
            }
        }
    }
}

TEST(Positronium, RelativisticSpectrumAndRadialCurrent) {
    // Independent high precision roots of k(n-l+lambda) = alpha*epsilon(M).
    constexpr double k[]{.003648797729306756, .0018243776108749331, .0018243452248934272,
        .0012162443187645627, .0012162299250455773, .0012162270465307131};
    std::array<double, 12> atoms{};
    for (int i = 0; i < 6; ++i) {
        auto const& a = ps::radial::bound(ps::Level(i));
        EXPECT_NEAR(a.k, k[i], 2.e-18);
        double const energy = ps::energyDefect(ps::channel(2*i, true));
        EXPECT_NEAR(energy*(1-energy/4), k[i]*k[i], 2.e-20);
        EXPECT_NE(energy, ps::energyDefect(ps::Level(i)));
        atoms[2*i+1] = 1.;
        EXPECT_DOUBLE_EQ(radiation::boundMass(atoms, true), 2-energy);
        EXPECT_DOUBLE_EQ(radiation::boundMass(atoms), 2-ps::energyDefect(ps::Level(i)));
        atoms[2*i+1] = 0.;
        for (int j = 0; j <= i; ++j) {
            auto const& b = ps::radial::bound(ps::Level(j));
            if (a.l != b.l) {
                continue;
            }
            double scalar = 0.;
            double const tau = ps::radial::current(a.mass, b.mass);
            // r = t²/(ka+kb) resolves the fractional near-origin powers.
            for (int m = 0; m < 16; ++m) {
                radiation::kn::integrate<12>(.5*m, .5*(m+1), [&](double t, double w) {
                    double const r = t*t/(a.k+b.k);
                    scalar += w*2*t/(a.k+b.k) * a(r)*b(r) * (1 + tau/r);
                });
            }
            EXPECT_NEAR(scalar, i == j ? 1. : 0., 2.e-12);
        }
    }
}

TEST(Positronium, RelativisticCascadeAndSContact) {
    using L = ps::Level;
    // Direct coordinate quadrature. Ground-state rates are calibrated.
    double const rate = ps::radial::cascade(L::twoP, L::ground);
    EXPECT_NEAR(rate/313431290.91163472, 1., 2.e-13);
    double const ratio = ps::projection::contactFactor(L::twoS) /
        (8*ps::projection::contactFactor(L::ground));
    EXPECT_NEAR(ratio, .12499861882676073, 1.e-15);
}

TEST(Positronium, RadialCoulombIntegralsAgainstQuadrature) {
    // Direct 38-digit integration of F_nu(-alpha*epsilon/q,qr)/sqrt(q)
    // against the L2-normalized Laguerre wave. At zero use sqrt(pi*r)
    // times J_(2nu+1)(2 sqrt(alpha*r)). No hypergeometric recurrence.
    struct Case {
        int index, j;
        double q, length, unit;
    };
    constexpr Case cases[]{
        {0, 1, 0., 203842.16903399801, 371.88501978923661},
        {1, 1, 0., 624226.61335061943, 284.68096313176740},
        {2, 0, 0., 180236.11341099869, -82.17052428805998},
        {2, 2, 0., 720828.06115077797, 657.52063738926773},
        {3, 1, 0., 1222197.3343470377, 247.71217391936289},
        {4, 0, 0., 493931.46686397121, -100.08041945014436},
        {4, 2, 0., 1481596.5330702507, 600.65029723783488},
        {5, 1, 0., 220874.67648523380, -89.53694976500806},
        {5, 3, 0., 1325182.520243794, 805.8632694074585},
        {0, 1, .001, 178434.33794277784, 349.98239604791695},
        {1, 1, .001, 413880.65315967104, 245.46469599250215},
        {2, 0, .001, 115249.47333207805, -68.33137757751321},
        {2, 2, .001, 419087.94871142935, 497.14193863523013},
        {3, 1, .001, 551006.85426094503, 187.17836948212776},
        {4, 0, .001, 204034.54244740020, -69.29319435917040},
        {4, 2, .001, 590584.18485243214, 401.28924193710880},
        {5, 1, .001, 77206.24231294022, -52.45531511573776},
        {5, 3, .001, 408020.80396894993, 415.86556835393009},
        {0, 1, .005, 27315.32161158490, 143.41018304508453},
        {1, 1, .005, 15864.50326305914, 61.58234242259919},
        {2, 0, .005, 2700.428218523133, -10.47805351294634},
        {2, 2, .005, 6278.283474601283, 48.74702611052686},
        {3, 1, .005, 9658.706827219018, 35.04538218802086},
        {4, 0, .005, 1851.878768496652, -6.716623119781267},
        {4, 2, .005, 4143.279664406547, 30.07007457751737},
        {5, 1, .005, 211.7881651078725, -1.536419583057145},
        {5, 3, .005, 875.8397753324225, 9.535151586489327}};
    for (auto const& v : cases) {
        auto const result = ps::radial::integrate(ps::radial::bound(ps::Level(v.index)),
            v.j, v.q, std::hypot(1., v.q));
        EXPECT_NEAR(result.length/v.length, 1., 3.e-13);
        EXPECT_NEAR(result.unit/v.unit, 1., 3.e-13);
    }
}

TEST(Positronium, MatchedRatesAndDirectionsUseSameProjection) {
    for (int i = 0; i < 12; ++i) {
        auto const state = ps::channel(i, true);
        double const k = ps::spectrum(state.level).kappa;
        auto const threshold = ps::radial::dipole(state.level, 0., 1.);
        EXPECT_DOUBLE_EQ(ps::detail::weightedRate(0., 1., state), threshold.rate);
        EXPECT_NEAR(ps::detail::weightedRate(1.e-30, 1., state)/threshold.rate, 1., 1.e-13);
        for (double q : {.125, .5, 1., 4.}) {
            double const r = std::hypot(1., q);
            auto const pole = ps::projection::calculate(q, state.level)[state.ortho];
            auto const correction = ps::projection::Interpolation(q, state);
            EXPECT_NEAR(correction.total(), pole.total, 2.e-14);
            EXPECT_GT(std::abs(correction.total() - 1), 1.e-10);
            double const unbound = ps::projection::hardRate(state, q, r);
            EXPECT_NEAR(ps::detail::weightedRate(q, r, state) / unbound, pole.total, 2.e-14);
            int j = 0;
            double total = 0.;
            ps::dissociationAngles(state, q, r, [&](double mu, double sine, double w) {
                EXPECT_NEAR(correction.angular(j), pole.angular[j], 2.e-14);
                EXPECT_NEAR(mu*mu + sine*sine, 1., 1.e-14);
                EXPECT_GT(w, 0.);
                total += w;
                ++j;
            });
            EXPECT_EQ(j, 12);
            EXPECT_NEAR(total, 1., 2.e-14);
        }
        for (double x : {0., .5, 1., 2.5, 4., 6.}) {
            // Solve k_gamma = x kappa for q², allowing the threshold.
            double const r = x ? .5*x*k + std::sqrt(1+k*k*(.25*x*x-1)) : 1.;
            double const q = x ? std::sqrt(x*k*r-k*k) : 0.;
            auto const match = ps::projection::match(state, q, r);
            EXPECT_GT(match.total(), 0.);
            if (x <= 1) {
                EXPECT_NEAR(match.hard, 0., 1.e-14*match.total());
            } else if (x >= 4) {
                EXPECT_NEAR(match.soft, 0., 1.e-14*match.total());
            } else {
                EXPECT_NEAR(match.soft, .5*ps::radial::dipole(state.level, q, r).rate,
                    1.e-13*match.total());
                EXPECT_GT(match.hard, 0.);
                EXPECT_NEAR(match.hard / match.soft, 1., .025);
            }
            double total = 0., second = 0.;
            ps::dissociationAngles(state, q, r, [&](double mu, double, double w) {
                EXPECT_GT(w, 0.);
                total += w;
                second += mu*mu*w;
            });
            EXPECT_NEAR(total, 1., 2.e-14);
            if (x <= 1) {
                EXPECT_NEAR(second, (5-match.beta)/15, 1.e-12);
            }
            if (x == 1 || x == 4) {
                for (double scale : {1-1.e-8, 1+1.e-8}) {
                    double const y = q*scale;
                    EXPECT_NEAR(ps::detail::weightedRate(y, std::hypot(1., y), state)/match.total(),
                        1., 1.e-7);
                }
            }
        }
    }
}

TEST(Positronium, RelativisticMilneAndRecoil) {
    for (int i = 0; i < 12; ++i) {
        auto const state = ps::channel(i, true);
        double const b = ps::energyDefect(state);
        double const edge = ps::ionizationEdge(state);
        EXPECT_EQ(ps::photoCrossSection(state, std::nextafter(edge, 0.)), 0.);
        for (double q : {0., 1e-4, .1, .5, 2., 30.}) {
            double const r = std::sqrt(1 + q * q);
            double const energy = edge + q * q / (1 - .5 * b);
            double const k = (q * q + b * (1 - b / 4)) / r;
            double const sigma = ps::photoCrossSection(state, energy);
            EXPECT_GT(sigma, 0.);
            double const expected = 4 * ps::multiplicity(state.level) * k * k * sigma / r;
            EXPECT_NEAR(ps::detail::weightedRate(q, r, state), expected, 2e-12 * expected);
            double count = 0, mean = 0;
            ps::dissociate(state, energy, [&](double gamma, double weight) {
                EXPECT_GE(gamma, 1. - 1e-13);
                EXPECT_GE(weight, 0.);
                count += weight;
                mean += gamma * weight;
            });
            EXPECT_NEAR(count, 1., 2e-14);
            EXPECT_NEAR(2 * mean, 2 - b + energy, 2e-14 * mean);
            if (q < .5) {
                continue;
            }
            double const g = 1 + 2 * q * q;    // One free partner at rest.
            double rate = 0, emitted = 0;
            ps::capture(.1, g, 1., [&](double x, double w) {
                EXPECT_GT(x, 0.);
                EXPECT_GE(w, 0.);
                rate += w;
                emitted += w * x;
            }, state);
            EXPECT_NEAR(rate, expected * r * r / (q * g), 2e-11 * rate);
            EXPECT_NEAR(emitted / rate, r * k, 2e-13 * r * k);
        }
    }
}

TEST(AnisotropicLeptons, CollinearThreePhotonTrace) {
    // For s=4 and x=(.5,.5,1) the crossed matrix becomes a polynomial
    // in 1/(1-.75 mu²). Its analytic second moment is .49634417037665.
    using namespace radiation::angular::pairs;
    double parallel = 0, transverse = 0;
    three_detail::AxisRule const axis(4.);
    double const norm = axis.directions(4., {.5, .5, 1.}, [&](auto const& v, double w) {
        EXPECT_NEAR(sqr(v[0]) + sqr(v[1]) + sqr(v[2]), .75, 1e-14);
        parallel += sqr(v[0]) * w;
        transverse += (sqr(v[1]) - sqr(v[2])) * w;
    });
    EXPECT_NEAR(parallel / (.75 * norm), .49634417037665, 1e-12);
    EXPECT_NEAR(transverse / norm, 0., 1e-13);
    double count = 0, first = 0, second = 0;
    double const total = leptonDistribution(4., {.5, .5, 1.}, {2., 2., 1.}, 2.5,
        [&](double gamma, double w) {
            EXPECT_GE(w, 0.);
            EXPECT_GE(gamma, 1.);
            count += w;
            first += gamma * w;
            second += sqr(gamma - 2.5) * w;
        });
    EXPECT_NEAR(total, 84.4340654565361, 1e-10);
    EXPECT_NEAR(count, total, 1e-11);
    EXPECT_NEAR(first / total, 2.5, 2e-13);
    EXPECT_NEAR(second / total, 2.25 * .75 * .49634417037665, 2e-13);
}

TEST(AnisotropicLeptons, OpposedThreePhotonBeamsPreserveTransverseMoments) {
    using namespace radiation::angular;
    constexpr double e = .8, s = 2 * e * e;
    constexpr std::array gammas{1., 2.};
    // Two +axis photons and one -axis photon. The exact transverse boost
    // vanishes, but its squared magnitude rounds slightly positive.
    auto const run = [&](int axis, bool slab) {
        Ray a{}, c{};
        a.lab[axis] = 1.;
        c.lab[axis] = -1.;
        std::array<double, 100> row{};
        pairs::transportThree<24>(gammas, row, s, {.5, .5, 1.}, {e, e, e}, a, a, c, slab, 1.);
        EXPECT_NEAR(row[0] + row[1], 1., 1.e-13);
        EXPECT_NEAR(row[0] + 2 * row[1], 1.5 * e, 1.e-13);
        return row;
    };
    auto const ref = run(0, true);
    for (int d = 0; d < 3; ++d) {
        auto const row = run(d, false);
        for (int i = 0; i < 2; ++i) {
            int const j = 2 + 24 * i;
            double const xx = row[j + 3], yy = row[j + 6];
            std::array const second{xx, yy, row[i] - xx - yy};
            double const xxxx = row[j + 15], yyyy = row[j + 22];
            double const zzzz = row[i] - 2 * (xx + yy) + xxxx + 2 * row[j + 18] + yyyy;
            std::array const fourth{xxxx, yyyy, zzzz};
            EXPECT_NEAR(second[d], ref[j + 3], 1.e-13);
            EXPECT_NEAR(fourth[d], ref[j + 15], 1.e-13);
            for (int k = 0; k < 3; ++k)
                if (k != d) EXPECT_NEAR(second[k], ref[j + 6], 1.e-13);
        }
    }
}

TEST(AnisotropicLeptons, CoplanarTripleRetainsNormalVariance) {
    using namespace radiation::angular;
    // Boost an equilateral COM triangle along the first ray (beta=.6).
    // A few ulps in the invariant cannot destroy its normal axis.
    double const y = std::sqrt(48.) / 7, x = 2. / 3.;
    Ray a{}, b{}, c{};
    a.lab = {1., 0., 0.};
    b.lab = {1. / 7, y, 0.};
    c.lab = {1. / 7, -y, 0.};
    auto const run = [&](double s) {
        std::array<double, 36> row{};
        pairs::transportThree<8>(std::array{1., 4.}, row, s, {x, x, x},
            {8. / 3, 7. / 6, 7. / 6}, a, b, c, false, 1.);
        return 1. - row[5] - row[8] - row[13] - row[16];
    };
    double const expected = run(4.);
    EXPECT_GT(expected, 0.);
    EXPECT_NEAR(run(4. - 0x1p-49), expected, 1.e-13);
}

TEST(AnisotropicLeptons, OutOfPlaneBoostAndExchangeSymmetry) {
    using namespace radiation::angular::pairs;
    // Equilateral COM photon triangle. A boost normal to the plane
    // gives equal energies, while a boost along one ray breaks symmetry.
    constexpr double s = 4., mean = 2.5, x = 2. / 3;
    auto const moment = [&](std::array<double, 3> const& energies) {
        double count = 0, first = 0, second = 0;
        double const total = leptonDistribution(s, {x, x, x}, energies, mean,
            [&](double gamma, double w) {
                EXPECT_GE(w, 0.);
                EXPECT_GE(gamma, 1.);
                count += w;
                first += w * gamma;
                second += w * sqr(gamma - mean);
            });
        EXPECT_NEAR(count, total, 1e-11);
        EXPECT_NEAR(first / total, mean, 2e-13);
        return second / total;
    };
    double const normal = moment({x * mean, x * mean, x * mean});
    double const along = moment({4 * x, 1.75 * x, 1.75 * x});
    EXPECT_NEAR(along, moment({1.75 * x, 4 * x, 1.75 * x}), 1e-12);
    EXPECT_GT(normal, 0.);
    EXPECT_GT(std::abs(normal - along), .01);
    // Equal in-plane eigenvalues. Trace is beta² times boost momentum².
    EXPECT_NEAR(normal + 2 * along, .75 * 2.25, 1e-12);
}

TYPED_TEST(PairExchange, ThirdShellCascadeAndAnnihilation) {
    radiation::PairModel model{{}, 0., true};
    model.excitedPositronium = model.higherPositronium = true;
    model.relativisticPositronium = true;
    auto bands = this->bands;
    for (auto& group : bands) {
        group.scattering = 0;
    }
    TypeParam vacuum(bands, radiation::Redistribution::none, radiation::Compton::full, model);
    double const unit = this->b * this->rho * sqr(this->c.c);
    constexpr double seed = .02;
    for (int k = 7; k < 13; ++k) {
        int const spin = (k - 7) % 2;
        int const l = (k - 7) / 2;
        // Independent coordinate quadrature of the two bound waves
        // with spectral current, recoil and CODATA conversion.
        double const e1 = l == 0 ? 3159689.5546736061 :
            l == 1 ? 83678086.83460947 + 11229850.105388789 : 32343399.158812288;
        double const decay = l == 0 ?
            .037036111047665665 / (spin ? ps::orthoSeconds : ps::paraSeconds) : 0.;
        double const life = getUnits().s2code() / (e1 + decay);
        auto gas = this->gasAt(0.);
        gas[3] += unit * seed * (2 - ps::energyDefect(ps::channel(k - 1, true)));
        typename TestFixture::Spectrum u{};
        std::array<double, 13> z{};
        z[k] = seed;
        vacuum.stageRate(u, gas, this->rho, this->mu, this->gamma, 0., this->ratio, true, z);
        EXPECT_NEAR(-z[k] * life, seed, 2e-13);
        if (l == 1) {
            EXPECT_NEAR(z[3 + spin] * life / seed, 11229850.105388789 / e1, 1e-12);
            EXPECT_NEAR((z[1 + spin] + z[3 + spin]) * life, seed, 1e-13);
        } else {
            EXPECT_NEAR(z[5 + spin] * life, seed * e1 / (e1 + decay), 1e-13);
        }
        for (int dest = 2 - spin; dest <= 6; dest += 2) {
            EXPECT_EQ(z[dest], 0.);
        }
        double count = 0;
        for (std::size_t i = 0; i < u.size(); ++i) {
            count += u[i][0] / this->epsilon[i];
        }
        EXPECT_NEAR(this->ratio * count * life / unit,
            seed * (e1 + (2 + spin) * decay) / (e1 + decay), 2e-12);
        z = {};
        z[k] = seed;
        u = {};
        vacuum.solve(u, gas, this->rho, this->mu, this->gamma, life, this->ratio, true, z);
        EXPECT_NEAR(z[k], .5 * seed, 2e-13);
        EXPECT_GT(z[1 + spin], 0.);
    }
}

TYPED_TEST(PairExchange, RelativisticPhotoionizationAndCapture) {
    radiation::PairModel model{{1., 1.2, 2.}, 0., true};
    model.excitedPositronium = model.higherPositronium = true;
    model.relativisticPositronium = model.photoionization = true;
    TypeParam solver(this->bands, radiation::Redistribution::none, radiation::Compton::full, model);
    double const unit = this->b * this->rho * sqr(this->c.c);
    double const x = this->epsilon[0];
    constexpr double seed = .01;
    for (int k : {3, 4, 9, 10, 11, 12, 13, 14}) {
        std::array<double, 15> z{};
        z[k] = seed;
        typename TestFixture::Spectrum u{};
        u[0] = this->isotropic(.02 * x * unit);
        auto const state = ps::channel(k - 3, true);
        auto gas = this->gasAt(0);
        double const b = ps::energyDefect(state);
        gas[3] += unit * seed * (2 - b);
        solver.stageRate(u, gas, this->rho, this->mu, this->gamma, 0., this->ratio, true, z);
        double const rate = z[0] + z[1] + z[2];
        double const expected = seed * .02 * ps::photoCrossSection(state, x) * this->c.c;
        EXPECT_GT(rate, 0.);
        EXPECT_NEAR(rate, expected, 1e-10 * expected);
        EXPECT_NEAR((z[0] + 1.2 * z[1] + 2 * z[2]) / rate, 1 + .5 * (x - b), 1e-12);
    }
    std::array<double, 15> z{};
    z[2] = seed;
    typename TestFixture::Spectrum u{};
    auto gas = this->gasAt(0);
    gas[3] += 4 * unit * seed;
    solver.stageRate(u, gas, this->rho, this->mu, this->gamma, 0., this->ratio, true, z);
    for (int k = 3; k < 15; ++k) {
        EXPECT_GT(z[k], 0.);
    }
}

TEST(LeptonTransport, OppositePencilsRemainDistinctAboveM1) {
    auto const check = []<int rank>() {
        using Shell = typename MultigroupExchange<rank>::Moments;
        std::array<Shell, 3> before{}, after{};
        // M1 can resolve a single ray. For M2--M4 use a 3:1 mixture
        // propagating on opposite poles, including the periodic seam.
        for (int j = 0; j <= rank; ++j) {
            before[0][j * j] = 3 + (rank == 1 ? 0 : j % 2 ? -1 : 1);
        }
        radiation::leptons::streamRank<1, rank>(before, after, 3, 1.);
        for (int j = 0; j <= rank; ++j) {
            EXPECT_NEAR(after[1][j * j], 3., 1e-13);
            EXPECT_NEAR(after[2][j * j], rank == 1 ? 0. : j % 2 ? -1. : 1., 1e-13);
        }
        for (std::size_t f = 0; f < before[0].size(); ++f) {
            EXPECT_EQ(after[0][f], 0.);
            EXPECT_NEAR(after[1][f] + after[2][f], before[0][f], 1e-13);
        }
        // With two periodic cells both faces must accumulate into the same neighbor.
        std::array<Shell, 2> pair{before[0], before[1]}, moved{};
        radiation::leptons::streamRank<1, rank>(pair, moved, 2, 1.);
        EXPECT_EQ(moved[0], Shell{});
        for (std::size_t f = 0; f < pair[0].size(); ++f) {
            EXPECT_NEAR(moved[1][f], pair[0][f], 1e-13);
        }
    };
    check.template operator()<1>();
    check.template operator()<2>();
    check.template operator()<3>();
    check.template operator()<4>();
}

TEST(LeptonTransport, CartesianSplitUsesFullAngularFlux) {
    auto const check = []<int dimensions, int rank>() {
        using Shell = typename MultigroupExchange<rank>::Moments;
        constexpr int cells = dimensions == 3 ? 27 : 9;
        std::array<Shell, cells> before{}, after{};
        auto const iso = PairExchange<MultigroupExchange<rank>>::isotropic(1.);
        before[0] = iso;
        radiation::leptons::streamRank<dimensions, rank>(before, after, 3, .25);
        int stride = 1;
        for (int d = dimensions - 1; d >= 0; --d) {
            // For an isotropic donor each neighbor gets (1 +/- n_d)/8
            // times the original density. Integrate each monomial directly.
            for (int sign : {-1, 1}) {
                auto const& u = after[sign > 0 ? stride : 2 * stride];
                auto weight = iso;
                weight[1 + d] = sign / 3.;
                if constexpr (rank >= 3) {
                    weight[9] = d == 0 ? sign / 5. : 0.;
                    weight[10] = d == 1 ? sign / 15. : 0.;
                    weight[11] = d == 2 ? sign / 15. : 0.;
                    weight[12] = d == 0 ? sign / 15. : 0.;
                    weight[14] = d == 1 ? sign / 5. : 0.;
                    weight[15] = d == 2 ? sign / 15. : 0.;
                }
                for (std::size_t f = 0; f < u.size(); ++f) {
                    EXPECT_NEAR(u[f], .125 * weight[f], 2.e-13);
                }
            }
            stride *= 3;
        }
        for (std::size_t f = 0; f < iso.size(); ++f) {
            double total = 0;
            for (auto const& cell : after) {
                total += cell[f];
            }
            EXPECT_NEAR(total, iso[f], 2.e-13);
        }
        EXPECT_THROW((radiation::leptons::streamRank<dimensions, rank>(before, after, 3, .51)),
            std::invalid_argument);
        EXPECT_THROW((radiation::leptons::streamRank<dimensions, rank>(before, after, 4, .25)),
            std::invalid_argument);
    };
    check.template operator()<2, 1>();
    check.template operator()<2, 2>();
    check.template operator()<2, 3>();
    check.template operator()<2, 4>();
    check.template operator()<3, 1>();
    check.template operator()<3, 2>();
    check.template operator()<3, 3>();
    check.template operator()<3, 4>();
}

TEST(LeptonTransport, BoostUsesResolvedPressureAndRejectsUnphysicalMoments) {
    using namespace radiation::leptons;
    radiation::PairModel model{{1., 2.}};
    model.leptonTransport = true;
    struct {
        std::array<double, 2> abundance{0., .01};
        std::vector<double> flux;
    } cache;
    double const beta = .8, w = 1 / std::sqrt(1 - beta*beta);
    for (int rank = 2; rank <= 4; ++rank) {
        model.leptonOrder = rank;
        std::vector<double> bins(model.bins());
        bins[1] = .01;
        // Equal beams along +/- x have zero dipole but unit xx pressure.
        bins[model.index(1, 4)] = .01;
        if (rank == 4) {
            bins[model.index(1, 16)] = .01;
        }
        EXPECT_TRUE(admissible(bins, model, true));
        cache.flux.assign(bins.begin() + model.counts(), bins.end());
        auto const along = fluidShell(cache, model, 1, {beta, 0., 0.}, w);
        auto const across = fluidShell(cache, model, 1, {0., beta, 0.}, w);
        EXPECT_NEAR(along.gamma, 2*w*(1 + .75*beta*beta), 2.e-14);
        EXPECT_NEAR(across.gamma, 2*w, 2.e-14);
        bins[model.index(1, rank*rank)] = rank == 3 ? .009 : -.001;
        EXPECT_FALSE(admissible(bins, model, true));
        bins[model.index(1, rank*rank)] = std::numeric_limits<double>::quiet_NaN();
        EXPECT_FALSE(admissible(bins, model, true));
    }
}

TEST(LeptonTransport, TransversePairBoostPreservesAzimuthalVariance) {
    using namespace radiation::leptons;
    PairBoost const frame({}, 2., 2., {0., 1., 0.}, 2., 2., false);
    std::array<double, 24> moments{};
    frame.azimuth(std::sqrt(.75), 0., 1., 1., [&](double g, double p, Vector const& dir) {
        EXPECT_EQ(g, 2.);
        deposit(moments, dir, p, false);
    });
    // A uniform ring about y has no dipole. Its x moments are 1/2 and 3/8.
    EXPECT_NEAR(moments[0], 0., 1.e-15);
    EXPECT_NEAR(moments[3], .5, 1.e-15);
    EXPECT_EQ(moments[6], 0.);
    EXPECT_NEAR(moments[8], 0., 1.e-15);
    EXPECT_NEAR(moments[15], .375, 1.e-15);
}

TEST(LeptonTransport, BoostNumberAndEnergy) {
    using namespace radiation::leptons;
    radiation::PairModel model{{1., 2.}};
    model.leptonTransport = true;
    struct {
        std::array<double, 2> abundance{0., .01};
        std::array<double, 6> flux{};
    } cache;
    double const beta = .8, w = 1 / std::sqrt(1 - beta * beta);
    for (double f : {0., 1., -1.}) {
        cache.flux[3] = f * cache.abundance[1];
        auto const shell = fluidShell(cache, model, 1, {beta, 0., 0.}, w);
        double const d = 1 - beta * f * std::sqrt(.75);
        EXPECT_NEAR(shell.density, w * w * d, 1e-14);
        EXPECT_NEAR(shell.gamma, 2 * w * (f == 0 ? 1 + .25 * beta * beta : d), 1e-14);
    }
}

TEST(LeptonTransport, PeriodicStreamingChecksFluxPressureAndCone) {
    using namespace radiation::leptons;
    std::array<State, 9> a{}, b{};
    a[4] = {1., 0., -1., 0.};
    stream<2>(a, b, 3, .5);
    EXPECT_EQ(b[3], (State{.5, 0., -.5, 0.}));
    EXPECT_EQ(b[5], State{});
    EXPECT_EQ(b[1], (State{.25, 0., -.25, 0.}));
    EXPECT_EQ(b[7], b[1]);
    a[4] = {1., 0., 0., 0.};
    stream<2>(a, b, 3, .5);
    EXPECT_DOUBLE_EQ(b[1][1], -1. / 12);
    EXPECT_DOUBLE_EQ(b[5][2], 1. / 12);
    a[4] = {1., .4, -.7, .25};
    stream<2>(a, b, 3, .3);
    State sum{};
    for (auto const& v : b) {
        EXPECT_LE(std::hypot(v[1], v[2], v[3]), v[0]);
        for (int i = 0; i < 4; ++i) {
            sum[i] += v[i];
        }
    }
    for (int i = 0; i < 4; ++i) {
        EXPECT_NEAR(sum[i], a[4][i], 1e-15);
    }
    EXPECT_THROW(stream<2>(a, b, 3, .51), std::invalid_argument);

    // x, y, z strides in a 3^3 HyperSubgrid are 9, 3, 1 respectively.
    std::array<State, 27> initial{}, next{};
    initial[0] = {1., -1., 0., 0.};
    stream<3>(initial, next, 3, .25);
    EXPECT_EQ(next[18], (State{.25, -.25, 0., 0.}));
    EXPECT_EQ(next[9], State{});
    EXPECT_EQ(next[6], (State{.125, -.125, 0., 0.}));
    EXPECT_EQ(next[2], next[6]);
}

TYPED_TEST(PairExchange, LeptonTransportDipoleRelaxationAndMomentum) {
    auto bands = this->bands;
    for (auto& band : bands) {
        band.scattering = 0.;
    }
    radiation::PairModel model{{1., 2.}};
    model.leptonTransport = true;
    model.leptonScattering = .5;
    TypeParam solver(bands, radiation::Redistribution::none, radiation::Compton::full, model);
    auto const& layout = solver.pairModel();
    std::vector<double> z(layout.bins());
    z[1] = .02;
    // Independently integrate an isotropic component and three orthogonal
    // beams. The first moment is (.01, -.004, .005).
    auto shell = TestFixture::isotropic(.001);
    for (int f : {1, 4, 9, 16}) {
        if (f < int(shell.size())) {
            shell[f] += .01;
        }
    }
    shell[2] = -.004;
    shell[3] = .005;
    if constexpr (shell.size() >= 9) {
        shell[7] += .004;
    }
    if constexpr (shell.size() >= 16) {
        shell[14] -= .004;
    }
    if constexpr (shell.size() == 25) {
        shell[23] += .004;
    }
    for (std::size_t f = 1; f < shell.size(); ++f) {
        z[layout.index(1, f)] = shell[f];
    }
    auto const before = z;
    auto gas = this->gasAt(0.);
    double const unit = 2 * this->b * this->rho * this->c.c;
    gas[3] += unit * this->c.c * z[1] * 2;
    for (int i = 0; i < 3; ++i) {
        gas[i] += unit * std::sqrt(3.) * z[5 + i];
    }
    auto const conserved = gas;
    typename TestFixture::Spectrum u{};
    solver.solve(u, gas, this->rho, this->mu, this->gamma, .5 / this->c.c, this->ratio, false, z);
    EXPECT_NEAR(z[1], before[1], 1e-15);
    for (int d = 0; d < 3; ++d) {
        EXPECT_NEAR(z[5 + d], before[5 + d] / 1.25, 1e-15);
    }
    for (int d = 0; d < 4; ++d) {
        EXPECT_NEAR(gas[d], conserved[d], 1e-13 * std::abs(conserved[d]));
    }
    auto const equilibrium = TestFixture::isotropic(before[1]);
    for (std::size_t f = 4; f < shell.size(); ++f) {
        auto const i = layout.index(1, f);
        EXPECT_NEAR(z[i], (before[i] + .25 * equilibrium[f]) / 1.25, 1.e-15);
    }
    for (int k : {2, 5}) {
        z[k] = .1;
        EXPECT_THROW(solver.stageRate(u, gas, this->rho, this->mu, this->gamma, 0.,
                         this->ratio, false, z), std::invalid_argument);
        z[k] = 0.;
    }
}

TYPED_TEST(PairExchange, LeptonTransportTwoAndThreePhotonPencils) {
    for (bool triple : {false, true}) {
        radiation::PairModel model{{1., 1.5, 2., 2.5, 4., 6.}, triple ? .01 : 0.};
        model.leptonTransport = true;
        model.inverseThreePhoton = model.anisotropicThreePhoton = model.anisotropicLeptons = triple;
        auto bands = this->bands;
        if (triple) {
            // Two .55 photons against one 1.15 can produce a pair. Two cannot.
            bands[0].upper = 1.1 * this->rest;
            bands[1].upper = 1.2 * this->rest;
        }
        TypeParam test(bands, radiation::Redistribution::none, radiation::Compton::full, model);
        auto const run = [&](double sign) {
            typename TestFixture::Spectrum u{};
            for (std::size_t j = 0; j * j < u[0].size(); ++j) {
                double const x = (j % 2 ? sign : 1.);
                u[triple ? 0 : 2][j * j] = x * .02 * this->bb;
                u[triple ? 1 : 3][j * j] = (j % 2 ? -x : 1.) * .04 * this->bb;
            }
            std::vector<double> z(test.pairModel().bins());
            test.stageRate(u, this->gasAt(0.), this->rho, this->mu, this->gamma, 0.,
                this->ratio, true, z);
            return z;
        };
        auto const a = run(1.), b = run(-1.);
        double hx = 0.;
        for (std::size_t k = 0; k < model.freeBins(); ++k) {
            auto const i = model.counts() + 3 * k;
            EXPECT_NEAR(a[k], b[k], 1e-10 * a[k]);
            EXPECT_NEAR(a[i], -b[i], 1e-10 * a[k]);
            EXPECT_LE(std::abs(a[i]), a[k] * (1 + 1e-12));
            EXPECT_EQ(a[i + 1], 0.);
            EXPECT_EQ(a[i + 2], 0.);
            hx += a[i] * radiation::leptons::momentum(model.gammas[k]);
            if (k != 0) {
                for (int j = 2; j <= test.pairModel().leptonOrder; ++j) {
                    auto const slot = model.index(k, j * j);
                    EXPECT_NEAR(a[slot], j % 2 ? -b[slot] : b[slot], 1.e-10 * a[k]);
                    EXPECT_LE(std::abs(a[slot]), (1 + 1.e-12) * a[k]);
                    if (j % 2 == 0 && a[k] > 0) {
                        EXPECT_GT(a[slot], 0.);
                    }
                }
            }
        }
        EXPECT_LT(hx, 0.);
    }
}

TYPED_TEST(PairExchange, LeptonTransportOrbitalPhotoionization) {
    radiation::PairModel model{{1., 1.15, 1.3, 1.6}, 0., true};
    model.excitedPositronium = model.higherPositronium = true;
    model.leptonTransport = model.relativisticPositronium = model.photoionization = true;
    TypeParam solver(this->bands, radiation::Redistribution::none, radiation::Compton::full, model);
    double const unit = this->b * this->rho * sqr(this->c.c);
    double const x = this->epsilon[0];
    constexpr double seed = .01;
    for (int k : {4, 5, 8, 9, 10, 11}) {
        auto const state = ps::channel(k, true);
        auto gas = this->gasAt(0.);
        double const b = ps::energyDefect(state);
        gas[3] += unit * seed * (2 - b);
        double const expected = seed * .02 * ps::photoCrossSection(state, x) * this->c.c;
        for (double sign : {-1., 1.}) {
            std::vector<double> z(solver.pairModel().bins());
            z[k + model.freeBins()] = seed;
            typename TestFixture::Spectrum u{};
            for (std::size_t f = 0; f * f < u[0].size(); ++f) {
                u[0][f * f] = (f % 2 ? sign : 1.) * .02 * x * unit;
            }
            solver.stageRate(u, gas, this->rho, this->mu, this->gamma, 0., this->ratio, true, z);
            double count = 0, energy = 0, momentum = 0;
            for (std::size_t j = 0; j < model.freeBins(); ++j) {
                auto const h = z[model.counts() + 3 * j];
                EXPECT_LE(std::abs(h), z[j] * (1 + 1e-12));
                count += z[j];
                energy += z[j] * model.gammas[j];
                momentum += h * radiation::leptons::momentum(model.gammas[j]);
            }
            EXPECT_NEAR(count, expected, 1e-10 * expected);
            EXPECT_NEAR(energy / count, 1 + .5 * (x - b), 1e-12);
            EXPECT_GT(sign * momentum, 0.);
        }
    }
}

TYPED_TEST(PairExchange, ExtendedModelRejectsInconsistentStates) {
    for (auto const& model : {radiation::PairModel{{}, 0., false, true},
             radiation::PairModel{{}, .01, false, false, true}}) {
        EXPECT_THROW(TypeParam(this->bands, radiation::Redistribution::none,
                         radiation::Compton::full, model), std::invalid_argument);
    }
    for (int i = 0; i < 6; ++i) {
        radiation::PairModel model;
        model.excitedPositronium = i == 0;
        model.photoionization = i == 1;
        model.anisotropicThreePhoton = i == 2;
        model.higherPositronium = i == 3;
        model.relativisticPositronium = i == 4;
        model.anisotropicLeptons = i == 5;
        EXPECT_THROW(TypeParam(this->bands, radiation::Redistribution::none,
                         radiation::Compton::full, model), std::invalid_argument);
    }
    TypeParam solver(this->bands, radiation::Redistribution::none,
        radiation::Compton::full, {{1., 2.}, .01, true, true, true});
    auto gas = this->gasAt(0);
    typename TestFixture::Spectrum u{};
    auto const reject = [&](auto bins) {
        auto const before = bins;
        EXPECT_THROW(solver.solve(u, gas, this->rho, this->mu, this->gamma, .01, this->ratio,
                         true, bins), std::invalid_argument);
        EXPECT_EQ(before, bins);
    };
    reject(std::array{0., 0.});
    reject(std::array{0., 0., 0., -.01});
}

// A periodic +x pencil is scalar advection for every retained moment.
// The analytic Legendre coefficients of exp(i h x) are (2m+1)i^m j_m(h).
template <int rank, int order>
double leptonWaveError(int n) {
    using Scheme = radiation::leptons::StreamingDG<1, rank, order>;
    using Cell = typename Scheme::Cell;
    std::vector<Cell> state(n), next(n), work(n);
    constexpr double pi = std::numbers::pi;
    double const h = pi / n;
    std::array<double, order> amplitude{};
    for (int m = 0; m < order; ++m) {
        amplitude[m] = .2 * (2 * m + 1) * std::sph_bessel(m, h);
    }
    auto const exact = [&](int i, int m, double time) {
        return (m == 0 ? 1. : 0.) +
            amplitude[m] * std::sin((2 * i + 1) * h + .5 * pi * m - 2 * pi * time);
    };
    for (int i = 0; i < n; ++i) {
        for (int j = 0; j <= rank; ++j) {
            for (int m = 0; m < order; ++m) {
                state[i][j * j][m] = exact(i, m, 0.);
            }
        }
    }
    for (int step = 0; step < n; ++step) {
        auto const evolved = Scheme::advance(state, next, work, n, .25);
        if (evolved.data() == next.data()) {
            state.swap(next);
        }
    }
    double total = 0., error = 0.;
    for (int i = 0; i < n; ++i) {
        total += state[i][0][0];
        double norm = 0.;
        for (int m = 0; m < order; ++m) {
            double const diff = state[i][0][m] - exact(i, m, .25);
            norm += diff * diff / (2 * m + 1);
            for (int j = 1; j <= rank; ++j) {
                EXPECT_NEAR(state[i][j * j][m], state[i][0][m], 1.e-12);
            }
        }
        error += std::sqrt(norm);
    }
    EXPECT_NEAR(total / n, 1., 1.e-13);
    return error / n;
}

TEST(LeptonTransport, PeriodicWaveSpatialRefinement) {
    auto const check = []<int rank, int order>() {
        double const coarse = leptonWaveError<rank, order>(16);
        double const fine = leptonWaveError<rank, order>(32);
        testing::Test::RecordProperty("M" + std::to_string(rank) + "_DG" +
            std::to_string(order), std::to_string(std::log2(coarse/fine)));
        EXPECT_GT(coarse, fine * (order == 1 ? 2.9 : order == 2 ? 3.5 : 6.))
            << "M" << rank << " DG" << order << " errors " << coarse << ", " << fine;
    };
    check.template operator()<1, 1>();
    check.template operator()<1, 2>();
    check.template operator()<2, 1>();
    check.template operator()<2, 2>();
    check.template operator()<3, 1>();
    check.template operator()<3, 2>();
    check.template operator()<3, 3>();
    check.template operator()<4, 1>();
    check.template operator()<4, 2>();
    check.template operator()<4, 4>();
}

TEST(LeptonTransport, CartesianDGControlsAndConservation) {
    auto const check = []<int dimensions, int rank>() {
        using Scheme = radiation::leptons::StreamingDG<dimensions, rank, 2>;
        using Cell = typename Scheme::Cell;
        constexpr int cells = dimensions == 2 ? 9 : 27;
        std::vector<Cell> state(cells), next(cells), work(cells);
        // This polynomial undershoots vacuum at the negative x face.
        // Scaling it into the cone must preserve every cell mean.
        constexpr int x = DgModeTable<double, dimensions, 2>::pairs[0][0].high;
        for (int j = 0; j <= rank; ++j) {
            state[0][j * j][0] = 1.;
            state[0][j * j][x] = 1.5;
        }
        auto const final = Scheme::advance(state, next, work, 3, .25);
        typename Scheme::Shell total{};
        for (auto const& cell : final) {
            for (int f = 0; f < Scheme::fields; ++f) {
                total[f] += cell[f][0];
            }
            auto const count = dgSynthesize<double, dimensions, 2, Scheme::rule>(cell[0]);
            for (double n : count) {
                EXPECT_GE(n, 0.);
            }
            for (int j = 1; j <= rank; ++j) {
                for (int m = 0; m < Scheme::modes; ++m) {
                    EXPECT_NEAR(cell[j * j][m], cell[0][m], 1.e-13);
                }
            }
        }
        for (int j = 0; j <= rank; ++j) {
            total[j * j] -= 1.;
        }
        for (double change : total) {
            EXPECT_NEAR(change, 0., 1.e-13);
        }
        EXPECT_GT(final[cells / 3][0][0], final[2 * cells / 3][0][0]);
        EXPECT_THROW(Scheme::advance(state, next, work, 3, .51), std::invalid_argument);
        EXPECT_THROW(Scheme::advance(state, next, work, 4, .25), std::invalid_argument);
    };
    check.template operator()<2, 2>();
    check.template operator()<3, 4>();
}

}    // namespace
