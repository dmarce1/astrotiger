#include <array>
#include <cmath>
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
#include "lepton_stream.hpp"
#include "lepton_transport.hpp"

namespace {

using namespace grrad;

// With no photon opacity each nonzero lab moment relaxes independently.
// The angular part of a rest shell is identically zero. Free lepton
// momentum may change, while the combined material momentum cannot.
template <int rank>
void pitchAngle() {
    constexpr double gamma = 4. / 3, mu = .5;
    using Solver = radiation::MultigroupExchange<rank>;
    constexpr int fields = (rank + 1) * (rank + 1);
    auto const c = getCodeConstants();
    double const b = radiation::pairMassUnit(mu, c);
    radiation::PairModel model{{1., 1.4, 2.}};
    model.leptonOrder = rank;
    model.leptonTransport = true;
    model.leptonScattering = .75;
    using Band = radiation::FrequencyGroup;
    std::array const bands{Band{1.e10, 0, 0}, Band{std::numeric_limits<double>::infinity(), 0, 0}};
    Solver solver(bands, radiation::Redistribution::none, radiation::Compton::full, model);
    std::vector<double> initial(model.bins());
    initial[0] = .005;
    for (int k = 1; k < 3; ++k) {
        initial[k] = .02 * k;
        for (int f = 1; f < fields; ++f) {
            initial[model.index(k, f)] = initial[k] *
                radiation::leptons::initialMoment(f, k == 1 ? -.3 : .21);
        }
    }
    auto const shell = radiation::leptons::stress(initial,
        std::span(initial).subspan(model.counts()), model, b);
    std::array<Cell, 1> cells{};
    fo_ccz4::AdmData adm;
    adm.lapse = .625;
    adm.spatial = {1, 0, 0, 1, 0, 1};
    cells[0].geometry = fo_ccz4::fromAdm(adm);
    double const lapse = Frame(cells[0].geometry).adm.lapse;
    cells[0].gas = {shell[0] * c.c, 0, 0, 1, (shell[3] + .003) * c.c * c.c};
    auto const gas = cells[0].gas;
    std::array<double, 2 * fields> dark{};
    for (double optical : {0., .25, 3.}) {
        double const opacity = model.leptonScattering * c.c * lapse;
        double const dt = optical / opacity;
        auto z = initial;
        std::array<valencia::Conserved, 1> rate{};
        gpu::spectrumRate(cells, dark, rate, solver, mu, gamma, dt, z);
        auto endpoint = initial;
        gpu::exchangeSpectrum(cells, dark, solver, mu, gamma, dt, endpoint);
        EXPECT_TRUE(radiation::leptons::admissible(endpoint, model));
        for (int k = 0; k < 3; ++k) {
            EXPECT_NEAR(endpoint[k], initial[k], 1.e-15);
            EXPECT_NEAR(z[k], 0., 1.e-15 * opacity);
            for (int f = 1; f < fields; ++f) {
                auto const i = model.index(k, f);
                double const iso = k ? initial[k] * radiation::leptons::initialMoment(f, 0.) : 0.;
                EXPECT_NEAR(z[i], opacity * (iso - initial[i]) / (1 + optical), 1.e-15 * opacity);
                EXPECT_NEAR(endpoint[i], (initial[i] + optical * iso) / (1 + optical), 1.e-15);
            }
        }
        for (int f = 0; f < 5; ++f) {
            EXPECT_EQ(rate[0][f], 0.);
            EXPECT_NEAR(cells[0].gas[f], gas[f], 1.e-14 * (1 + std::abs(gas[f])));
        }
        for (double value : dark) {
            EXPECT_EQ(value, 0.);
        }
    }
    auto invalid = initial;
    invalid[model.index(0, 1)] = .1;
    auto const before = invalid;
    auto const oldGas = cells[0].gas;
    EXPECT_THROW(gpu::exchangeSpectrum(cells, dark, solver, mu, gamma, .1, invalid), std::domain_error);
    EXPECT_EQ(invalid, before);
    EXPECT_EQ(cells[0].gas, oldGas);
}

TEST(GrRadCudaLeptons, ImplicitPitchAngleAndMaterialMomentum) {
    if (!gpu::available()) {
        GTEST_SKIP();
    }
    pitchAngle<1>();
    pitchAngle<2>();
    pitchAngle<3>();
    pitchAngle<4>();
}

// The face states can exceed DBL_MAX even when the weighted update is exact.
template <int rank>
void largeBeam(double direction) {
    SCOPED_TRACE(rank);
    SCOPED_TRACE(direction);
    using Shell = typename radiation::MultigroupExchange<rank>::Moments;
    std::array<Shell, 3> initial{}, expected{}, host{}, device{};
    for (std::size_t f = 0; f < initial[0].size(); ++f) {
        double const moment = 0x1p1023 * radiation::leptons::initialMoment(int(f), direction);
        initial[1][f] = moment;
        expected[1][f] = .5 * moment;
        expected[direction > 0 ? 2 : 0][f] = .5 * moment;
    }
    radiation::leptons::streamRank<1, rank>(initial, host, 3, .5);
    gpu::streamLeptons<1, rank>(initial, device, 3, .5);
    EXPECT_EQ(host, expected);
    EXPECT_EQ(device, expected);
}

TEST(GrRadCudaLeptonStream, FiniteUpdatesAtLargeShellDensity) {
    if (!gpu::available()) {
        GTEST_SKIP();
    }
    // Even with no net flux, adding the two neighbor densities first overflows.
    using Shell = radiation::leptons::State;
    std::array<Shell, 2> const uniform{Shell{0x1p1023}, Shell{0x1p1023}};
    std::array<Shell, 2> host{}, device{};
    radiation::leptons::stream<1>(uniform, host, 2, .5);
    gpu::streamLeptons<1>(uniform, device, 2, .5);
    EXPECT_EQ(host, uniform);
    EXPECT_EQ(device, uniform);
    // At cell 1, the large positive beam on the right streams away.
    // Its neighbor on the left must still supply a subnormal inflow.
    double const small = 0x1p-1072;
    std::array<Shell, 3> const disparate{
        Shell{small, small}, Shell{}, Shell{0x1p1023, 0x1p1023}};
    std::array<Shell, 3> result{};
    Shell const incoming{.5 * small, .5 * small};
    radiation::leptons::stream<1>(disparate, result, 3, .5);
    EXPECT_EQ(result[1], incoming);
    gpu::streamLeptons<1>(disparate, result, 3, .5);
    EXPECT_EQ(result[1], incoming);
    for (double direction : {-1., 1.}) {
        largeBeam<1>(direction);
        largeBeam<2>(direction);
        largeBeam<3>(direction);
        largeBeam<4>(direction);
    }
}

template <int dimensions, int rank>
void compareRank() {
    constexpr int width = 3, fields = (rank + 1) * (rank + 1);
    constexpr int count = dimensions == 3 ? 27 : dimensions == 2 ? 9 : 3;
    using Shell = typename radiation::MultigroupExchange<rank>::Moments;
    std::array<Shell, count> in{}, cpu{}, gpuResult{};
    // Vacuum, a beam and interior states with different dipoles.
    for (int i = 1; i < count; ++i) {
        double const beam = i == 1 ? 1. : .06 * (i % 5 - 2);
        for (int f = 0; f < fields; ++f) {
            in[i][f] = (.3 + .02 * i) * radiation::leptons::initialMoment(f, beam);
        }
    }
    radiation::leptons::streamRank<dimensions, rank>(in, cpu, width, .25);
    gpu::streamLeptons<dimensions, rank>(in, gpuResult, width, .25);
    auto again = in;
    gpu::streamLeptons<dimensions, rank>(again, again, width, .25);
    EXPECT_EQ(again, gpuResult);
    for (int f = 0; f < fields; ++f) {
        double delta = 0.;
        for (int i = 0; i < count; ++i) {
            EXPECT_NEAR(gpuResult[i][f], cpu[i][f], 2.e-11);
            delta += gpuResult[i][f] - in[i][f];
        }
        EXPECT_NEAR(delta, 0., 2.e-14);
    }
    in[0][1] = 1.;
    EXPECT_THROW((gpu::streamLeptons<dimensions, rank>(in, again, width, .25)), std::domain_error);
    EXPECT_EQ(again, gpuResult);
}

TEST(GrRadCudaLeptons, HigherRankPeriodicShells) {
    if (!gpu::available()) {
        GTEST_SKIP();
    }
    compareRank<1, 2>();
    compareRank<2, 3>();
    compareRank<3, 4>();
}

} // namespace
