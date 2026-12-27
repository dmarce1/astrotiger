#include <algorithm>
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
using Model = radiation::PairModel;

enum class Case { emission, line, parallel, opposed };

template <int rank>
void compare(Model const &model, Case source, double dt = 0.) {
    using Solver = radiation::MultigroupExchange<rank>;
    constexpr double gamma = 4. / 3, mu = .5, theta = .5;
    constexpr std::size_t fields = (rank + 1) * (rank + 1);
    auto const c = getCodeConstants();
    double const rest = radiation::electronMass() * (c.c * c.c) / c.kB;
    double const b = radiation::pairMassUnit(mu, c);
    double const bb = c.aR * std::pow(theta * rest, 4);
    double const density = .025 * bb / (b * c.c * c.c);
    bool const beams = source == Case::parallel || source == Case::opposed;
    // A .8 line only permits three-photon production. For the beams use
    // .55 against 1.15. The harder beam cannot interact with itself.
    double const edge = beams ? 1.1 : 1.6, second = beams ? 1.2 : 2.;
    std::array<radiation::FrequencyGroup, 3> const bands{{
        {edge * rest, 0, 1}, {second * rest, 0, 1}, {std::numeric_limits<double>::infinity(), 0, 1}}};
    std::array const energy{edge * .5, (edge + second) * .5, second + .5 * (second - edge)};
    Solver solver(bands, radiation::Redistribution::none, radiation::Compton::full, model);
    Transport tr(rank, false);
    std::array<Cell, 1> cells{};
    auto &cell = cells[0];
    Frame const frame(cell.geometry);
    std::vector<double> bins(solver.pairModel().bins());
    if (source == Case::emission) {
        for (std::size_t k = 0; k < model.freeBins(); ++k) {
            bins[k] = .01 / (k + 1);
        }
    }
    auto const mix = radiation::pairMaterial(std::span(bins).first(model.freeBins()),
        model.gammas, b, gamma);
    Vec const v = source == Case::emission ? Vec{.21, -.11, .05} : Vec{};
    double const w = lorentz(v);
    double const p = (2 * b * (1 + mix.thermal) * theta + mix.pressure) / w;
    double const wp = w * (1 + mix.mass) + w * w * gamma * p / (gamma - 1);
    double const unit = density * c.c * c.c, s = density * c.c * wp;
    cell.gas = {s * v[0], s * v[1], s * v[2], density, unit * (wp - p - 1)};
    std::array<typename Solver::Moments, 3> local{};
    if (source == Case::line) {
        local[0][0] = .02 * bb;
        if constexpr (rank >= 2) {
            local[0][4] = local[0][7] = local[0][0] / 3;
        }
    } else if (beams) {
        for (int k = 0; k <= rank; ++k) {
            local[0][k * k] = .02 * bb;
            local[1][k * k] = ((k % 2 && source == Case::opposed) ? -.04 : .04) * bb;
        }
    }
    std::array<double, 3 * fields> packed;
    for (std::size_t g = 0; g < bands.size(); ++g) {
        tr.pack(frame, local[g], std::span(packed).subspan(g * fields, fields));
    }
    auto const initial = bins;
    auto const before = packed;
    auto reference = bins;
    auto material = cell.gas;
    std::array<valencia::Conserved, 1> gasRate{};
    if (dt == 0) {
        gpu::spectrumRate(cells, packed, gasRate, solver, mu, gamma, dt, bins);
        EXPECT_EQ(cell.gas, material);
        material = grrad::spectrumRate(frame, solver, local, material, mu, gamma, dt, reference);
    } else {
        ASSERT_GT(gpu::exchangeSpectrum(cells, packed, solver, mu, gamma, dt, bins), 0);
        grrad::exchangeSpectrum(frame, solver, local, material, mu, gamma, dt, reference);
    }

    auto const &gas = dt == 0 ? gasRate[0] : cell.gas;
    for (int j = 0; j < 5; ++j) {
        EXPECT_NEAR(gas[j], material[j], 2.e-11 * bb);
    }
    double photons = 0;
    for (std::size_t g = 0; g < bands.size(); ++g) {
        typename Solver::Moments expected;
        tr.pack(frame, local[g], expected);
        for (std::size_t f = 0; f < fields; ++f) {
            EXPECT_NEAR(packed[g * fields + f], expected[f], 2.e-11 * bb);
        }
        photons += (packed[g * fields] - (dt == 0 ? 0. : before[g * fields])) / energy[g];
    }
    double scale = 0, created = 0;
    for (std::size_t l = 0; l < model.freeBins(); ++l) {
        scale += std::abs(reference[l] - (dt == 0 ? 0. : initial[l]));
        created += bins[l] - (dt == 0 ? 0. : initial[l]);
    }
    for (std::size_t l = 0; l < bins.size(); ++l) {
        EXPECT_NEAR(bins[l], reference[l], 2.e-9 * scale + 2.e-17);
    }
    if (source == Case::emission) {
        EXPECT_LT(created, 0);
        EXPECT_GT(photons / (unit * b) + 2 * created, 0);
    } else if (source == Case::parallel) {
        EXPECT_EQ(created, 0);
    } else {
        ASSERT_GT(created, 0);
        EXPECT_NEAR(photons / (unit * b) + 3 * created, 0., 1.e-8 * created + 2.e-13);
        if (model.leptonTransport) {
            double dipole = 0;
            for (std::size_t l = 0; l < model.freeBins(); ++l) {
                dipole += std::abs(bins[model.index(l, 1)]);
            }
            EXPECT_GT(dipole, 0);
        }
    }
}

TEST(GrRadCudaThree, MovingThermalAndKineticEmission) {
    if (!gpu::available()) {
        GTEST_SKIP();
    }
    compare<1>(Model{{}, .01}, Case::emission);
    compare<1>(Model{{1., 1.5, 2.}, .01}, Case::emission, .0001);
}

TEST(GrRadCudaThree, IsotropicAndDirectionalInverseBelowBinaryThreshold) {
    if (!gpu::available()) {
        GTEST_SKIP();
    }
    Model model{{1., 1.2, 1.5, 2.}, .01, false, true};
    compare<1>(model, Case::line);
    model.anisotropicThreePhoton = true;
    compare<1>(model, Case::line);
}

TEST(GrRadCudaThree, ParallelAndOpposingBeamsWithAngularLeptons) {
    if (!gpu::available()) {
        GTEST_SKIP();
    }
    Model model{{1., 1.15, 1.5, 2., 2.5}, .01, false, true};
    model.anisotropicThreePhoton = model.anisotropicLeptons = true;
    compare<1>(model, Case::opposed);
    model.leptonTransport = true;
    compare<2>(model, Case::parallel);
    compare<2>(model, Case::opposed);
}

} // namespace
