#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <span>
#include <vector>

#include <gtest/gtest.h>

#include "compton_gas.hpp"
#include "constants.hpp"
#include "grrad_cuda_exchange.hpp"
#include "grrad_parallel.hpp"
#include "grrad_spectrum.hpp"

namespace {

using namespace grrad;
using Solver = radiation::MultigroupExchange<1>;

// Initially dark pair plasma, pair-free photons, and both species in motion.
struct Plasma {
    static constexpr double gamma = 4. / 3, mu = .5, theta = .5;
    static constexpr std::array epsilon{.43, 1.29, 2.15};
    static constexpr std::size_t count = 3, groups = epsilon.size();
    Constants const c = getCodeConstants();
    double const rest = radiation::electronMass() * c.c * c.c / c.kB;
    double const b = radiation::pairMassUnit(mu, c);
    double const bb = c.aR * std::pow(theta * rest, 4);
    double const density = .025 * bb / (b * c.c * c.c);
    std::array<radiation::FrequencyGroup, groups> const bands{{
        {.86 * rest, 0, 1}, {1.72 * rest, 0, 1}, {std::numeric_limits<double>::infinity(), 0, 1}}};
    std::array<Cell, count> cells{};
    std::array<double, 4 * groups * count> photons{};
    std::vector<double> bins;
    Transport tr{1, false};

    explicit Plasma(radiation::PairModel const &model) : bins(model.counts() * count) {
        for (std::size_t i = 0; i < count; ++i) {
            fo_ccz4::AdmData adm;
            adm.lapse = .6 + .12 * i;
            adm.shift = {-.1, .2, .06};
            adm.spatial = {1.5, -.4, .3, 2.1, .2, .9};
            cells[i].geometry = fo_ccz4::fromAdm(adm);
            Frame const frame(cells[i].geometry);
            auto z = std::span(bins).subspan(i * model.counts(), model.counts());
            for (std::size_t k = 0; k < z.size(); ++k) {
                z[k] = i == 1 ? 0. : .008 / (1 + k);
            }
            auto const mix = radiation::pairMaterial(z, model.gammas, b, gamma);
            Vec const v = i == 1 ? Vec{} : Vec{.28, -.17, .21};
            double const w = lorentz(v);
            double const p = (2 * b * (1 + mix.thermal) * theta + mix.pressure) / w;
            double const wp = w * (1 + mix.mass) + w * w * gamma * p / (gamma - 1);
            Vec const lower = frame.lower(v);
            double const d = frame.volume * density;
            double const scale = d * c.c * wp;
            cells[i].gas = {scale * lower[0], scale * lower[1], scale * lower[2],
                d, d * c.c * c.c * (wp - p - 1)};
            for (std::size_t g = 0; g < groups; ++g) {
                double const e = i ? .001 * (1 + g) * bb : 0.;
                Solver::Moments const radiation{e, .15 * e, -.06 * e, .08 * e};
                tr.pack(frame, radiation, std::span(photons).subspan(4 * (i * groups + g), 4));
            }
        }
    }

    void compare(radiation::PairModel const &model, bool rates, double dt) {
        SCOPED_TRACE(rates);
        SCOPED_TRACE(dt);
        Solver solver(bands, radiation::Redistribution::none, radiation::Compton::full, model);
        auto sites = cells;
        auto packed = photons;
        auto pairs = bins;
        std::array<valencia::Conserved, count> gasRates{};
        if (rates) {
            gpu::spectrumRate(sites, packed, gasRates, solver, mu, gamma, dt, pairs);
        } else {
            ASSERT_GT(gpu::exchangeSpectrum(sites, packed, solver, mu, gamma, dt, pairs), 0);
        }
        for (std::size_t i = 0; i < count; ++i) {
            SCOPED_TRACE(i);
            Frame const frame(cells[i].geometry);
            std::array<Solver::Moments, groups> reference{};
            for (std::size_t g = 0; g < groups; ++g) {
                tr.unpack(frame, std::span(photons).subspan(4 * (i * groups + g), 4), reference[g]);
            }
            auto const offset = i * model.counts();
            auto const initial = std::span(bins).subspan(offset, model.counts());
            std::vector<double> expected(initial.begin(), initial.end());
            auto gas = cells[i].gas;
            if (rates) {
                gas = grrad::spectrumRate(frame, solver, reference, gas, mu, gamma, dt, expected);
                EXPECT_EQ(sites[i].gas, cells[i].gas);
            } else {
                grrad::exchangeSpectrum(frame, solver, reference, gas, mu, gamma, dt, expected);
            }
            auto const &actual = rates ? gasRates[i] : sites[i].gas;
            EXPECT_EQ(actual[valencia::mass], gas[valencia::mass]);
            for (int f = 0; f < 5; ++f) {
                EXPECT_NEAR(actual[f], gas[f], 2.e-12 * bb * frame.volume);
            }

            double pairChange = 0, photonChange = 0;
            for (std::size_t k = 0; k < model.counts(); ++k) {
                double const value = pairs[offset + k];
                double const delta = value - (rates ? 0. : initial[k]);
                EXPECT_NEAR(value, expected[k], 2.e-10 * std::abs(expected[k]) + 1.e-17);
                if (i == 0) {
                    EXPECT_LT(delta, 0);
                }
                if (i == 1) {
                    EXPECT_GE(delta, 0);
                }
                pairChange += delta;
            }
            if (i == 1) {
                EXPECT_GT(pairChange, 0);
            }
            for (std::size_t g = 0; g < groups; ++g) {
                auto const start = 4 * (i * groups + g);
                Solver::Moments target;
                tr.pack(frame, reference[g], target);
                for (int f = 0; f < 4; ++f) {
                    EXPECT_NEAR(packed[start + f], target[f], 2.e-12 * bb * frame.volume);
                }
                photonChange += (packed[start] - (rates ? 0. : photons[start])) / epsilon[g];
            }
            // Compton conserves photon number. Each pair removes two photons.
            double const unit = frame.volume * density * c.c * c.c;
            EXPECT_NEAR(photonChange / unit + 2 * b * pairChange, 0., 2.e-14 * b);
        }
    }
};

TEST(GrRadCudaPairs, ThermalAnnihilationAndProduction) {
    if (!gpu::available()) {
        GTEST_SKIP();
    }
    radiation::PairModel const model{};
    Plasma plasma(model);
    plasma.compare(model, true, 0.);
    plasma.compare(model, false, .001);
}

TEST(GrRadCudaPairs, IsotropicKineticAnnihilationAndProduction) {
    if (!gpu::available()) {
        GTEST_SKIP();
    }
    radiation::PairModel const model{{1., 1.25, 1.75, 3.}};
    Plasma plasma(model);
    plasma.compare(model, true, 0.);
    plasma.compare(model, false, .001);
    plasma.compare(model, true, .001);
}

TEST(GrRadCudaPairs, BeamThresholdUsesRelativeAngleAndBothPhotonEnergies) {
    if (!gpu::available()) {
        GTEST_SKIP();
    }
    radiation::PairModel const model{};
    Plasma plasma(model);
    Solver solver(plasma.bands, radiation::Redistribution::none, radiation::Compton::full);
    auto sites = plasma.cells;
    sites.fill(plasma.cells[1]);
    Frame const frame(sites[0].geometry);
    std::array<double, 4 * Plasma::groups * Plasma::count> packed{};
    std::array<double, Plasma::count> pairs{};
    std::array<valencia::Conserved, Plasma::count> gasRates{};
    double const e = .001 * plasma.bb;
    for (std::size_t i = 0; i < Plasma::count; ++i) {
        auto const beam = [&](std::size_t g, double sign) {
            Solver::Moments const moments{e, e * sign, 0., 0.};
            std::size_t const offset = 4 * (i * Plasma::groups + g);
            plasma.tr.pack(frame, moments, std::span(packed).subspan(offset, 4));
        };
        beam(2, 1.);
        beam(i == 1 ? 0 : 1, i == 0 ? 1. : -1.);
    }
    gpu::spectrumRate(sites, packed, gasRates, solver, plasma.mu, plasma.gamma, 0., pairs);
    EXPECT_EQ(pairs[0], 0.); // Parallel beams
    EXPECT_EQ(pairs[1], 0.); // Opposing beams below threshold
    EXPECT_GT(pairs[2], 0.); // Opposing beams above threshold
}

} // namespace
