#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <span>
#include <stdexcept>
#include <vector>

#include <gtest/gtest.h>

#include "compton_gas.hpp"
#include "constants.hpp"
#include "grrad_cuda_exchange.hpp"
#include "grrad_cuda_lepton_stream.hpp"
#include "grrad_parallel.hpp"
#include "grrad_spectrum.hpp"
#include "lepton_transport.hpp"

namespace {

using namespace grrad;
using Shell = radiation::leptons::State;

template <int dimensions>
void compareSweep(std::size_t width, double courant) {
    std::size_t count = 1;
    for (int d = 0; d < dimensions; ++d) {
        count *= width;
    }
    std::vector<Shell> before(count), expected(count), result(count);
    for (std::size_t i = 0; i < count; ++i) {
        double const n = .25 + .125 * (i % 13);
        switch (i % 5) {
        case 0: before[i] = {n, n, 0, 0}; break;
        case 1: before[i] = {n, .2 * n, -.7 * n, .5 * n}; break;
        case 2: before[i] = {n, 0, 0, -n}; break;
        case 3: before[i] = {n, 0, 0, 0}; break;
        default: break; // Vacuum
        }
    }
    radiation::leptons::stream<dimensions>(before, expected, width, courant);
    gpu::streamLeptons<dimensions>(before, result, width, courant);
    Shell difference{};
    for (std::size_t i = 0; i < count; ++i) {
        auto const &a = result[i];
        EXPECT_GE(a[0], 0.);
        EXPECT_LE(std::hypot(a[1], a[2], a[3]), a[0] + 2.e-15);
        for (int f = 0; f < 4; ++f) {
            EXPECT_NEAR(a[f], expected[i][f], 2.e-15);
            difference[f] += a[f] - before[i][f];
        }
    }
    for (double v : difference) {
        EXPECT_NEAR(v, 0., 2.e-15 * count);
    }
    gpu::streamLeptons<dimensions>(before, before, width, courant);
    EXPECT_EQ(before, result);
}

TEST(GrRadCudaLeptonStream, PeriodicSweepsPreserveMomentsAndCone) {
    if (!gpu::available()) {
        GTEST_SKIP();
    }
    compareSweep<1>(19, 1.);
    compareSweep<2>(7, .3);
    compareSweep<3>(7, 1. / 3);
    compareSweep<3>(1, .1);
    compareSweep<3>(3, 0.);
}

TEST(GrRadCudaLeptonStream, RejectsInvalidGridOrStepBeforeLaunch) {
    std::array<Shell, 8> a{}, b{};
    EXPECT_THROW(gpu::streamLeptons<3>(a, b, 2, .34), std::invalid_argument);
    EXPECT_THROW(gpu::streamLeptons<3>(a, b, 2, -.1), std::invalid_argument);
    EXPECT_THROW(gpu::streamLeptons<3>(a, b, 0, .1), std::invalid_argument);
    EXPECT_THROW(gpu::streamLeptons<2>(a, b, 2, .1), std::invalid_argument);
    EXPECT_THROW(gpu::streamLeptons<3>(a, b, std::numeric_limits<std::size_t>::max(), .1),
        std::invalid_argument);
    EXPECT_THROW(gpu::streamLeptons<3>(a, std::span(b).first(7), 2, .1), std::invalid_argument);
}

// Two geometries, one moving plasma and one at rest. The seven-group M4
// case spans more than one 16 MiB redistribution tile.
template <int rank, std::size_t groups>
void compareKinetic(bool lab, bool rate, double dt) {
    using Solver = radiation::MultigroupExchange<rank>;
    constexpr std::size_t count = 2, fields = (rank + 1) * (rank + 1);
    constexpr double mu = .5, gamma = 4. / 3, theta = .5;
    auto const c = getCodeConstants();
    double const rest = radiation::electronMass() * c.c * c.c / c.kB;
    double const b = radiation::pairMassUnit(mu, c);
    double const bb = c.aR * std::pow(theta * rest, 4);
    double const density = .025 * bb / (b * c.c * c.c);
    double const width = 2.38 / groups;
    std::array<radiation::FrequencyGroup, groups> bands;
    for (std::size_t g = 0; g < groups; ++g) {
        double const edge = g + 1 == groups ? std::numeric_limits<double>::infinity() :
            (g + 1) * width * rest;
        bands[g] = {edge, 0, 1};
    }
    radiation::PairModel model{{1., 1.16, 1.95, 3.4}};
    model.cooling = true;
    model.leptonTransport = lab;
    model.leptonScattering = lab ? .23 : 0.;
    model.leptonOrder = rank;
    Solver solver(bands, radiation::Redistribution::none, radiation::Compton::full, model);
    Transport tr(rank, false);
    std::array<Cell, count> initial{};
    std::array<double, count * fields * groups> start{};
    std::vector<double> bins(count * model.bins());
    for (std::size_t i = 0; i < count; ++i) {
        fo_ccz4::AdmData adm;
        adm.lapse = .73 + .12 * i;
        adm.spatial = {1.4, -.16, .07, 1.8, .1, 1.2};
        adm.shift = {-.13, .04, .12};
        initial[i].geometry = fo_ccz4::fromAdm(adm);
        Frame const frame(initial[i].geometry);
        auto z = std::span(bins).subspan(i * model.bins(), model.bins());
        for (std::size_t k = 0; k < model.freeBins(); ++k) {
            z[k] = k == 2 ? 0. : .005 * (k + 1);
            if (lab && k) {
                for (std::size_t f = 1; f < fields; ++f) {
                    z[model.index(k, f)] = z[k] * radiation::leptons::initialMoment(f, -.14);
                }
            }
        }
        auto const mix = radiation::leptons::mixture(z, model, b, gamma);
        auto const shell = lab ? radiation::leptons::stress(z, z.subspan(model.counts()), model, b)
                               : Shell{};
        Vec const v = i ? Vec{} : Vec{.31, -.19, .17};
        double const w = lorentz(v), p = (2 * b * theta + mix.pressure) / w;
        double const h = w * (1 + mix.mass) + w * w * gamma * p / (gamma - 1);
        double const d = frame.volume * density;
        Vec const s = frame.lower({h * v[0] + shell[0], h * v[1] + shell[1], h * v[2] + shell[2]});
        initial[i].gas = {d * c.c * s[0], d * c.c * s[1], d * c.c * s[2],
            d, d * c.c * c.c * (h - p - 1 + shell[3])};
        for (std::size_t g = 0; g < groups; ++g) {
            auto target = std::span(start).subspan((i * groups + g) * fields, fields);
            double const e = .001 * (1 + g) * bb;
            if constexpr (rank == 1) {
                State const u{e, .19 * e, -.09 * e, .13 * e};
                tr.pack(frame, u, target);
            } else {
                tr.isotropic(frame, e, target);
            }
        }
    }
    auto cells = initial;
    auto packed = start;
    auto z = bins;
    std::array<valencia::Conserved, count> gasRate{};
    if (rate) {
        gpu::spectrumRate(cells, packed, gasRate, solver, mu, gamma, dt, z);
        if (dt == 0) {
            auto again = start;
            auto lepton = bins;
            std::array<valencia::Conserved, count> second{};
            gpu::spectrumRate(cells, again, second, solver, mu, gamma, dt, lepton);
            EXPECT_EQ(again, packed);
            EXPECT_EQ(lepton, z);
            EXPECT_EQ(second, gasRate);
        }
    } else {
        ASSERT_GT(gpu::exchangeSpectrum(cells, packed, solver, mu, gamma, dt, z), 0);
    }
    for (std::size_t i = 0; i < count; ++i) {
        SCOPED_TRACE(i);
        Frame const frame(initial[i].geometry);
        auto gas = initial[i].gas;
        auto expected = std::span(bins).subspan(i * model.bins(), model.bins());
        std::vector<double> const old(expected.begin(), expected.end());
        std::array<typename Solver::Moments, groups> reference{};
        for (std::size_t g = 0; g < groups; ++g) {
            auto const offset = (i * groups + g) * fields;
            tr.unpack(frame, std::span(start).subspan(offset, fields), reference[g]);
        }
        if (rate) {
            gas = grrad::spectrumRate(frame, solver, reference, gas, mu, gamma, dt, expected);
        } else {
            grrad::exchangeSpectrum(frame, solver, reference, gas, mu, gamma, dt, expected);
        }
        auto const actual = std::span(z).subspan(i * model.bins(), model.bins());
        EXPECT_GT(actual[2], 0.); // Re-populate the empty interior shell.
        double number = 0.;
        for (std::size_t k = 0; k < model.bins(); ++k) {
            EXPECT_NEAR(actual[k], expected[k], 2.e-12 + 2.e-10 * std::abs(expected[k]));
            if (k < model.freeBins()) {
                number += 2 * b * initial[i].gas[valencia::mass] * c.c * c.c *
                    (actual[k] - (rate ? 0. : old[k]));
            }
        }
        double const scale = frame.volume * bb;
        for (std::size_t g = 0; g < groups; ++g) {
            typename Solver::Moments target;
            tr.pack(frame, reference[g], target);
            auto const offset = (i * groups + g) * fields;
            for (std::size_t f = 0; f < fields; ++f) {
                EXPECT_NEAR(packed[offset + f], target[f], 5.e-11 * scale);
            }
            number += (packed[offset] - (rate ? 0. : start[offset])) / ((g + .5) * width);
        }
        // Compton preserves photon number and free lepton number separately.
        // Each two-photon pair reaction changes them by opposite amounts.
        EXPECT_NEAR(number, 0., 2.e-12 * scale);
        auto const &material = rate ? gasRate[i] : cells[i].gas;
        EXPECT_EQ(material[valencia::mass], gas[valencia::mass]);
        for (int f = 0; f < 5; ++f) {
            EXPECT_NEAR(material[f], gas[f], 5.e-11 * scale);
        }
    }
}

TEST(GrRadCudaCooling, MovingAndStaticComovingShells) {
    if (!gpu::available()) {
        GTEST_SKIP();
    }
    compareKinetic<1, 3>(false, true, 0.);
    compareKinetic<1, 3>(false, false, .001);
}

TEST(GrRadCudaCooling, MovingAndStaticLabShells) {
    if (!gpu::available()) {
        GTEST_SKIP();
    }
    compareKinetic<1, 3>(true, true, .001);
    compareKinetic<1, 3>(true, false, .001);
    compareKinetic<4, 7>(true, true, 0.);
}

} // namespace
