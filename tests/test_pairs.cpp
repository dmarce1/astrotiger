#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <numbers>
#include <stdexcept>

#include <gtest/gtest.h>

#include "../src/three_photon.hpp"
#include "compton_gas.hpp"
#include "constants.hpp"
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
    double const electron = 9.1093837139e-28 * getUnits().g2code();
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

constexpr double alpha = 7.2973525643e-3, pi = std::numbers::pi;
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

}    // namespace
