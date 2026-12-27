#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <span>
#include <stdexcept>

#include <gtest/gtest.h>

#include "constants.hpp"
#include "grrad_spectrum.hpp"

namespace {

constexpr double temperature = 1e10, adiabatic = 5. / 3, heat = .01;
constexpr double inf = std::numeric_limits<double>::infinity();
using Band = radiation::FrequencyGroup;
constexpr std::array bands{Band{temperature, 0, 2}, Band{inf, 0, 2}};

grrad::Frame curvedFrame() {
    fo_ccz4::AdmData adm;
    adm.lapse = 0.625;
    adm.shift = {.03, -.11, .13};
    adm.spatial = {4, 1, -.5, 3, .125, 2};
    adm.extrinsic = {.2, .1, -.3, -.15, .4, .25};
    adm.dLapse = {.3, .1, -.1};
    return grrad::Frame(adm);
}

// The same moving gas and isotropic photons in a coordinate basis and in a
// local laboratory. The lab density D already contains a Lorentz factor.
struct Lab {
    Constants const c = getCodeConstants();
    double const bb = c.aR * std::pow(temperature, 4);
    double const density = bb / 1.e-4;
    double const mu = temperature * c.kB / ((adiabatic - 1) * c.amu * heat);
    grrad::Vec const velocity{.5, -.3, .2};
    double const w = grrad::lorentz(velocity);
    double const h = 1 + adiabatic * heat;

    std::array<double, 4> material() const {
        double const pressure = (adiabatic - 1) * heat * density / w;
        double const scale = h * w * density;
        return {scale * velocity[0], scale * velocity[1], scale * velocity[2],
            scale - density - pressure};
    }

    valencia::Conserved material(grrad::Frame const &frame) const {
        auto const gas = material();
        auto const lower = frame.lower({gas[0], gas[1], gas[2]});
        double const v = frame.volume;
        return {v * lower[0], v * lower[1], v * lower[2], v * density, v * gas[3]};
    }

    template <int rank>
    auto photons() const {
        std::array<typename radiation::MultigroupExchange<rank>::Moments, 2> result{};
        for (int i = 0; i < 2; ++i) {
            auto &band = result[i];
            band[0] = .001 * (i + 1) * bb;
            if constexpr (rank >= 2) {
                band[4] = band[7] = band[0] / 3;
            }
            if constexpr (rank == 4) {
                band[16] = band[23] = band[0] / 5;
                band[19] = band[0] / 15;
            }
        }
        return result;
    }
};

TEST(GrRadSpectrumExchange, ConservesCoordinateFourMomentum) {
    Lab const lab;
    auto const frame = curvedFrame();
    radiation::MultigroupExchange<1> solver(
        bands, radiation::Redistribution::none, radiation::Compton::full);
    auto gas = lab.material(frame);
    auto radiation = lab.photons<1>();
    auto const before = gas;
    auto const initial = radiation;
    double const dt = .01;
    EXPECT_GT(grrad::exchangeSpectrum(frame, solver, radiation, gas, lab.mu, adiabatic, dt), 0);
    auto sr = initial;
    auto material = lab.material();
    solver.solve(sr, material, lab.density, lab.mu, adiabatic, dt * frame.adm.lapse, 1);
    valencia::Conserved delta{};
    for (int g = 0; g < 2; ++g) {
        auto const &m = radiation[g];
        for (int f = 0; f < 4; ++f) {
            EXPECT_NEAR(m[f], sr[g][f], 2.e-13 * lab.bb);
        }
        auto const &old = initial[g];
        auto const momentum = frame.lower({m[1] - old[1], m[2] - old[2], m[3] - old[3]});
        delta[valencia::tau] += frame.volume * (m[0] - old[0]);
        for (int i = 0; i < 3; ++i) {
            delta[i] += frame.volume * momentum[i];
        }
    }
    EXPECT_GT(std::abs(delta[0]), 1.e-10 * lab.bb);
    EXPECT_EQ(gas[valencia::mass], before[valencia::mass]);
    for (int f = 0; f < 5; ++f) {
        EXPECT_NEAR(gas[f] - before[f], -delta[f], 5.e-15 * frame.volume * lab.density);
    }
}

template <int rank>
void checkRate() {
    Lab const lab;
    auto const frame = curvedFrame();
    radiation::MultigroupExchange<rank> solver(
        bands, radiation::Redistribution::none, radiation::Compton::full);
    auto const gas = lab.material(frame);
    auto rate = lab.photons<rank>();
    auto sr = rate;
    auto const reaction = grrad::spectrumRate(frame, solver, rate, gas, lab.mu, adiabatic, 0);
    solver.stageRate(sr, lab.material(), lab.density, lab.mu, adiabatic, 0, 1);
    for (int g = 0; g < 2; ++g) {
        for (std::size_t f = 0; f < sr[g].size(); ++f) {
            EXPECT_NEAR(rate[g][f], frame.adm.lapse * sr[g][f], 1.e-13 * lab.bb);
        }
    }
    EXPECT_EQ(reaction[valencia::mass], 0);
    EXPECT_NEAR(reaction[valencia::tau] + frame.volume * (rate[0][0] + rate[1][0]), 0,
        1.e-15 * lab.bb);
    auto const actual = frame.fromCov({reaction[0], reaction[1], reaction[2]});
    for (int i = 0; i < 3; ++i) {
        EXPECT_NEAR(actual[i] / frame.volume + rate[0][i + 1] + rate[1][i + 1], 0, 1.e-15 * lab.bb);
    }
}

TEST(GrRadSpectrumExchange, FullAngularRatesUseEulerianProperTime) {
    checkRate<1>();
    checkRate<2>();
    checkRate<3>();
    checkRate<4>();
}

TEST(GrRadSpectrumExchange, ThermalPairCreationIsAnAbundanceRate) {
    auto const frame = curvedFrame();
    Lab const lab;
    radiation::MultigroupExchange<1> solver(
        bands, radiation::Redistribution::none, radiation::Compton::full);
    auto const gas = lab.material(frame);
    auto rate = lab.photons<1>();
    auto sr = rate;
    std::array<double, 1> abundance{}, labAbundance{};
    grrad::spectrumRate(frame, solver, rate, gas, lab.mu, adiabatic, 0, abundance);
    solver.stageRate(sr, lab.material(), lab.density, lab.mu, adiabatic, 0, 1, false, labAbundance);
    ASSERT_GT(labAbundance[0], 0);
    EXPECT_NEAR(abundance[0], frame.adm.lapse * labAbundance[0], 1.e-11 * labAbundance[0]);
}

TEST(GrRadSpectrumExchange, RejectsNonrelativisticGasKernelsBeforeMutation) {
    auto const frame = curvedFrame();
    Lab const lab;
    auto gas = lab.material(frame);
    auto photons = lab.photons<1>();
    radiation::MultigroupExchange<1> solver(bands);
    EXPECT_THROW(grrad::exchangeSpectrum(frame, solver, photons, gas, lab.mu, adiabatic, .01),
        std::invalid_argument);
    EXPECT_EQ(gas, lab.material(frame));
    EXPECT_EQ(photons, lab.photons<1>());
}

template <int rank>
void checkCoupled() {
    Lab const lab;
    auto adm = curvedFrame().adm;
    adm.dLapse = {};
    adm.extrinsic = {};
    auto const metric = fo_ccz4::fromAdm(adm);
    grrad::Frame const frame(metric);
    grrad::Transport transport(rank, false, 8);
    radiation::MultigroupExchange<rank> solver(
        bands, radiation::Redistribution::none, radiation::Compton::full);
    auto scratch = lab.photons<rank>();
    std::array<grrad::Cell, 3> cells{}, next{};
    constexpr auto nf = (rank + 1) * (rank + 1);
    std::array<double, 3 * 2 * nf> start{}, end{};
    for (std::size_t i = 0; i < cells.size(); ++i) {
        cells[i] = {metric, lab.material(frame)};
        for (std::size_t b = 0; b < bands.size(); ++b) {
            transport.isotropic(frame, (1 + i) * scratch[b][0],
                std::span(start).subspan((2 * i + b) * nf, nf));
        }
    }
    grrad::advanceSpectral(transport, {3, 1, 1}, {1, 0, 0}, .01, cells, start, next, end,
        solver, scratch, lab.mu, adiabatic);
    std::array<double, 4> change{};
    double transported = 0;
    for (std::size_t i = 0; i < cells.size(); ++i) {
        EXPECT_EQ(next[i].gas[valencia::mass], cells[i].gas[valencia::mass]);
        for (int k = 0; k < 4; ++k) {
            int const gasField = k ? k - 1 : valencia::tau;
            change[k] += next[i].gas[gasField] - cells[i].gas[gasField];
            for (std::size_t b = 0; b < bands.size(); ++b) {
                auto const index = (2 * i + b) * nf + k;
                change[k] += end[index] - start[index];
            }
        }
        transported += end[i * 2 * nf] - start[i * 2 * nf];
    }
    EXPECT_GT(std::abs(transported), 1.e-10 * lab.bb);
    EXPECT_GT(std::abs(next[0].gas[0] - cells[0].gas[0]), 1.e-10 * lab.bb);
    for (double const delta : change) {
        EXPECT_NEAR(delta, 0., 1.e-14 * frame.volume * lab.density);
    }
    EXPECT_THROW(grrad::advanceSpectral(transport, {3, 1, 1}, {1, 0, 0}, .01, cells, start,
        next, end, solver, std::span(scratch).first(1), lab.mu, adiabatic), std::invalid_argument);
}

TEST(GrRadSpectrumExchange, CoupledPeriodicBandsConserveGasAndPhotonFourMomentum) {
    checkCoupled<1>();
    checkCoupled<2>();
    checkCoupled<3>();
    checkCoupled<4>();
}

} // namespace
