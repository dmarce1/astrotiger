#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <stdexcept>

#include <gtest/gtest.h>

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

}    // namespace
