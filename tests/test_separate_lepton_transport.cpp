#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <numeric>
#include <span>
#include <stdexcept>
#include <vector>

#include <gtest/gtest.h>

#include "separate_lepton_transport.hpp"

namespace {

using namespace radiation;
using namespace radiation::leptons;

template <class Solver>
struct SeparateLeptons : testing::Test {
    using Moments = typename Solver::Moments;
    using Spectrum = std::array<Moments, 4>;
    static constexpr int rank = Moments{}.size() == 4 ? 1 : Moments{}.size() == 9 ? 2 :
        Moments{}.size() == 16 ? 3 : 4;
    static constexpr double mu = .5, gamma = 4. / 3, ratio = 2.5;
    Constants const c = getCodeConstants();
    double const b = pairMassUnit(mu, c);
    double const rest = electronMass() * c.c * c.c / c.kB;
    double const unit = .025 * c.aR * std::pow(.5 * rest, 4);
    double const rho = unit / (b * c.c * c.c);
    std::array<FrequencyGroup, 4> bands{{{.8 * rest, 0, 1}, {1.2 * rest, 0, 1},
        {2 * rest, 0, 1}, {std::numeric_limits<double>::infinity(), 0, 1}}};
    PairModel model{{1., 2., 4.}};

    SeparateLeptons() {
        model.leptonTransport = true;
        model.leptonOrder = rank;
    }

    Solver make() const {
        return Solver(bands, Redistribution::none, Compton::full, model);
    }

    MultigroupStep step(double length) const {
        return {rho, mu, gamma, length / c.c, ratio};
    }

    void fill(std::span<double> a, int k, double n, double f) const {
        for (std::size_t i = 0; i < Moments{}.size(); ++i) {
            a[model.index(k, i)] = n * initialMoment(i, f);
        }
    }

    State gas(std::span<double const> e, std::span<double const> p) const {
        State u{0., 0., 0., 3 * unit};
        addKineticStress(u, model, rho, mu, e, p);
        return u;
    }

    double total(std::span<double const> z) const {
        return std::accumulate(z.begin(), z.begin() + model.freeBins(), 0.);
    }

    double photons(Spectrum const &u) const {
        constexpr std::array eps{.4, 1., 1.6, 2.4};
        double sum = 0;
        for (int g = 0; g < 4; ++g) {
            sum += u[g][0] / eps[g];
        }
        return ratio * sum / unit;
    }
};

using Orders = testing::Types<MultigroupExchange<1>, MultigroupExchange<2>,
    MultigroupExchange<3>, MultigroupExchange<4>>;
TYPED_TEST_SUITE(SeparateLeptons, Orders);

TYPED_TEST(SeparateLeptons, NeutralCounterstreamCrossesPeriodicSeam) {
    SeparateTransport<1, TestFixture::rank> grid(5, this->bands, this->model);
    this->fill(grid.electrons(0), 2, .03, -1.);
    this->fill(grid.positrons(0), 2, .03, 1.);
    auto const before = grid.diagnose(0);
    double const speed = std::sqrt(15.) / 4;
    EXPECT_EQ(before.charge, 0.);
    EXPECT_NEAR(before.current[0], .06 * speed, 1e-16);
    for (std::size_t i = 0; i < grid.size(); ++i) {
        grid.gas(i) = this->gas(grid.electrons(i), grid.positrons(i));
    }
    EXPECT_NEAR(grid.gas(0)[3] / this->unit, 3.24, 2e-15);
    EXPECT_EQ(grid.gas(0)[0], 0.);
    EXPECT_THROW(grid.stream(this->step(1.01 / speed), 1.), std::invalid_argument);
    grid.stream(this->step(1 / speed), 1.);
    for (std::size_t i = 0; i < grid.size(); ++i) {
        auto const a = grid.diagnose(i);
        EXPECT_NEAR(a.charge, i == 1 ? .03 : i == 4 ? -.03 : 0, 1e-15);
        for (int j = 0; j <= TestFixture::rank; ++j) {
            auto const slot = grid.model().index(2, j * j);
            EXPECT_NEAR(grid.positrons(i)[slot], i == 1 ? .03 : 0., 1e-15);
            EXPECT_NEAR(grid.electrons(i)[slot], i == 4 ? (j % 2 ? -.03 : .03) : 0., 1e-15);
        }
        EXPECT_NEAR(grid.gas(i)[0] * this->c.c / this->unit, std::sqrt(15.) * a.charge, 1e-15);
        EXPECT_NEAR(grid.gas(i)[3] / this->unit, 3 + 4 * (a.electrons + a.positrons), 2e-15);
    }
}

TYPED_TEST(SeparateLeptons, CreationFromVacuumRestoresBothSigns) {
    auto solver = this->make();
    std::vector<double> e(this->model.bins()), p = e;
    typename TestFixture::Spectrum u{};
    for (int j = 0; j <= TestFixture::rank; ++j) {
        u[2][j * j] = .1 * this->unit;
        u[3][j * j] = (j % 2 ? -.2 : .2) * this->unit;
    }
    solver.stageRateSeparate(u, this->gas(e, p), this->step(0.), true, e, p);
    // Head-on collision, relative flux 2, two different bands.
    double const s = 1.6 * 2.4, v = std::sqrt(1 - 1 / s);
    double const cross = 3 / (8 * s) *
        ((3 - std::pow(v, 4)) * std::atanh(v) - v * (2 - v * v));
    double const rate = this->c.c * 2 * cross * .1 * .2 / s;
    EXPECT_NEAR(this->total(e), rate, 1e-12 * rate);
    EXPECT_EQ(e, p);
    EXPECT_LT(e[this->model.index(1, 1)], 0.);
    EXPECT_NEAR(this->photons(u), -2 * rate, 1e-11 * rate);
}

TYPED_TEST(SeparateLeptons, AnnihilationUsesOppositeSignAndCorrectShell) {
    auto solver = this->make();
    for (double ne : {0., .17}) {
        for (double np : {0., .04}) {
            std::vector<double> e(this->model.bins()), p = e;
            e[0] = ne;
            this->fill(p, 1, np, .75);
            typename TestFixture::Spectrum u{};
            solver.stageRateSeparate(u, this->gas(e, p), this->step(0.), true, e, p);
            // Stationary target, no shell overlap for thermal replacement.
            double const v = 1 / std::sqrt(3.);
            double const rate = ne * np * this->c.c * 3. / 16 *
                ((3 - std::pow(v, 4)) * std::atanh(v) / v - (2 - v * v));
            EXPECT_NEAR(e[0], -rate, 1e-14 * this->c.c);
            EXPECT_NEAR(p[1], -rate, 1e-14 * this->c.c);
            EXPECT_NEAR(p[this->model.index(1, 1)], -.75 * rate, 1e-14 * this->c.c);
            EXPECT_EQ(p[0], 0.);
            EXPECT_EQ(e[1], 0.);
            EXPECT_NEAR(this->photons(u), 2 * rate, 1e-14 * this->c.c);
        }
    }
}

TYPED_TEST(SeparateLeptons, SymmetricExchangeMatchesSharedWithScatteringAndCooling) {
    this->model.cooling = true;
    this->model.leptonScattering = .4;
    auto solver = this->make();
    std::vector<double> z(this->model.bins());
    z[0] = .03;
    this->fill(z, 1, .08, .35);
    this->fill(z, 2, .04, -.1);
    auto e = z, p = z;
    typename TestFixture::Spectrum u{};
    for (std::size_t f = 0; f < u[0].size(); ++f) {
        u[2][f] = .04 * this->unit * initialMoment(f, .15);
    }
    auto v = u;
    auto gas = this->gas(e, p), ref = gas;
    auto const step = this->step(.003);
    solver.solve(u, ref, step, true, z);
    solver.solveSeparate(v, gas, step, true, e, p);
    for (std::size_t i = 0; i < z.size(); ++i) {
        EXPECT_NEAR(e[i], z[i], 2e-13);
        EXPECT_NEAR(p[i], z[i], 2e-13);
    }
    for (int i = 0; i < 4; ++i) {
        EXPECT_NEAR(gas[i], ref[i], 2e-12 * this->unit);
        for (std::size_t f = 0; f < u[i].size(); ++f) {
            EXPECT_NEAR(v[i][f], u[i][f], 2e-13 * this->unit);
        }
    }
}

TYPED_TEST(SeparateLeptons, AsymmetricImplicitStageConservesChargeCountAndFourMomentum) {
    this->model.cooling = true;
    this->model.leptonScattering = .3;
    auto solver = this->make();
    std::vector<double> e(this->model.bins()), p = e;
    e[0] = .1;
    this->fill(e, 1, .07, -.5);
    this->fill(p, 1, .02, .75);
    this->fill(p, 2, .04, .3);
    auto de = e, dp = p;
    auto gas = this->gas(e, p);
    auto const initial = gas;
    typename TestFixture::Spectrum u{};
    for (std::size_t f = 0; f < u[0].size(); ++f) {
        u[0][f] = .06 * this->unit * initialMoment(f, -.15);
    }
    auto du = u;
    auto const step = this->step(.01);
    solver.solveSeparate(u, gas, step, true, e, p);
    EXPECT_TRUE(admissible(e, this->model, true));
    EXPECT_TRUE(admissible(p, this->model, true));
    double const lost = this->total(de) - this->total(e);
    EXPECT_GT(lost, 0);
    EXPECT_NEAR(this->total(dp) - this->total(p), lost, 5e-14);
    EXPECT_NEAR(this->photons(u) - this->photons(du), 2 * lost, 5e-14);
    for (int f = 0; f < 4; ++f) {
        auto const j = f == 0 ? 3 : f - 1;
        double change = (gas[j] - initial[j]) * (f == 0 ? 1. : this->c.c);
        for (int g = 0; g < 4; ++g) {
            change += this->ratio * (u[g][f] - du[g][f]);
        }
        EXPECT_NEAR(change, 0., 5e-14 * this->unit);
    }
    auto const e0 = de, p0 = dp;
    solver.stageRateSeparate(du, initial, step, true, de, dp);
    for (std::size_t i = 0; i < e.size(); ++i) {
        EXPECT_NEAR(step.dt * de[i], e[i] - e0[i], 5e-14);
        EXPECT_NEAR(step.dt * dp[i], p[i] - p0[i], 5e-14);
    }
}

TYPED_TEST(SeparateLeptons, IndependentPitchAngleRelaxationPreservesGasTotals) {
    for (auto &band : this->bands) {
        band.scattering = 0.;
    }
    this->model.leptonScattering = .5;
    auto solver = this->make();
    std::vector<double> e(this->model.bins()), p = e;
    this->fill(e, 1, .03, -.6);
    this->fill(p, 2, .01, .4);
    auto e0 = e, p0 = p;
    auto gas = this->gas(e, p);
    auto const old = gas;
    typename TestFixture::Spectrum u{};
    solver.solveSeparate(u, gas, this->step(.5), true, e, p);
    for (int k : {1, 2}) {
        for (std::size_t f = 0; f < u.front().size(); ++f) {
            auto const j = this->model.index(k, f);
            double const iso = initialMoment(f, 0.);
            EXPECT_NEAR(e[j], (e0[j] + .25 * iso * e0[k]) / 1.25, 1e-15);
            EXPECT_NEAR(p[j], (p0[j] + .25 * iso * p0[k]) / 1.25, 1e-15);
        }
    }
    for (int f = 0; f < 4; ++f) {
        EXPECT_NEAR(gas[f], old[f], 1e-14 * this->unit);
    }
}

TYPED_TEST(SeparateLeptons, CartesianCounterstreamAndReducedPhotonSpeed) {
    SeparateTransport<3, TestFixture::rank> grid(3, this->bands, this->model);
    // A pair of pencils on the y axis. Their stresses cancel in momentum.
    for (int j = 0; j <= TestFixture::rank; ++j) {
        constexpr std::array y{0, 2, 7, 14, 23};
        auto const slot = grid.model().index(1, y[j]);
        grid.electrons(0)[slot] = j % 2 ? -.01 : .01;
        grid.positrons(0)[slot] = .01;
        grid.photons(0)[0][y[j]] = .01 * this->unit;
    }
    grid.electrons(0)[0] = .07;
    auto const before = grid.diagnose(0);
    EXPECT_NEAR(before.charge, -.07, 1e-16);
    EXPECT_NEAR(before.current[1], .01 * std::sqrt(3.), 1e-16);
    for (std::size_t i = 0; i < grid.size(); ++i) {
        grid.gas(i) = this->gas(grid.electrons(i), grid.positrons(i));
    }
    grid.stream(this->step(.25), 1.);
    double const moved = .01 * .25 * std::sqrt(3.) / 2;
    EXPECT_EQ(grid.electrons(0)[0], .07);
    EXPECT_NEAR(grid.diagnose(3).charge, moved, 1e-15);
    EXPECT_NEAR(grid.diagnose(6).charge, -moved, 1e-15);
    EXPECT_NEAR(grid.photons(3)[0][0] / this->unit, .01 * .25 / this->ratio, 1e-15);
    EXPECT_NEAR(grid.photons(6)[0][0] / this->unit, 0., 1e-15);
    double sum = 0;
    for (std::size_t i = 0; i < grid.size(); ++i) {
        sum += grid.diagnose(i).current[1];
    }
    EXPECT_NEAR(sum, before.current[1], 1e-15);
}

TYPED_TEST(SeparateLeptons, RejectsSharedStorageBadStateAndBoundChannels) {
    auto solver = this->make();
    std::vector<double> e(this->model.bins()), p = e;
    typename TestFixture::Spectrum u{};
    auto gas = this->gas(e, p);
    auto const step = this->step(.01);
    EXPECT_THROW(solver.solveSeparate(u, gas, step, true, e, e), std::invalid_argument);
    p[0] = -.01;
    EXPECT_THROW(solver.solveSeparate(u, gas, step, true, e, p), std::invalid_argument);
    p[0] = 0;
    p[this->model.index(0, 1)] = .01;
    EXPECT_THROW(solver.solveSeparate(u, gas, step, true, e, p), std::invalid_argument);
    this->model.positronium = true;
    EXPECT_THROW(this->make().solveSeparate(u, gas, step, true, e, p), std::invalid_argument);
    this->model.positronium = false;
    this->model.cutoff = .01;
    EXPECT_THROW(this->make().solveSeparate(u, gas, step, true, e, p), std::invalid_argument);
}

}    // namespace
