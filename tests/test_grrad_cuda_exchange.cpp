#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <span>
#include <stdexcept>
#include <type_traits>
#include <vector>

#include <gtest/gtest.h>

#include "constants.hpp"
#include "grrad_cuda_exchange.hpp"
#include "grrad_parallel.hpp"
#include "grrad_spectrum.hpp"

namespace {

using namespace grrad;

fo_ccz4::State skew(double lapse) {
    fo_ccz4::AdmData a;
    a.lapse = lapse;
    a.shift = {-.1, .2, .06};
    a.spatial = {1.5, -.4, .3, 2.1, .2, .9};
    a.extrinsic = {.1, .04, -.02, .07, -.08, .01};
    return fo_ccz4::fromAdm(a);
}

template <class GasCell>
void gray(double opacity) {
    constexpr bool magnetic = std::is_same_v<GasCell, gpu::MagneticCell>;
    constexpr std::size_t count = 69;
    std::vector<GasCell> cells(count);
    std::vector<double> u(count * 4);
    for (std::size_t i = 0; i < count; ++i) {
        auto &c = cells[i];
        c.geometry = skew(.72 + .001 * i);
        Frame const f(c.geometry);
        Vec const v = f.toCoord({-.42, .3, .25});
        if constexpr (magnetic) {
            c.gas = grmhd::fromPrimitive(c.geometry, {1, v, .3, {.2, .03, -.4}, .001}, 1.4);
        } else {
            c.gas = valencia::fromPrimitive(c.geometry, {1, v, .3}, 1.4);
        }
        auto const rad = f.pack(.17, {.08, -.12, .01});
        std::copy(rad.begin(), rad.end(), u.begin() + i * 4);
    }
    auto const old = cells;
    auto const initial = u;
    Opacity const op{opacity, .4 * opacity, 1, 1.4};
    EXPECT_GT(gpu::exchange(cells, u, op, .08), 0);
    for (std::size_t i = 0; i < count; ++i) {
        auto const &c = cells[i];
        SCOPED_TRACE(i);
        EXPECT_EQ(c.geometry, old[i].geometry);
        EXPECT_EQ(c.gas[valencia::mass], old[i].gas[valencia::mass]);
        if constexpr (magnetic) {
            for (std::size_t j = grmhd::magnetic; j < c.gas.size(); ++j) {
                EXPECT_EQ(c.gas[j], old[i].gas[j]);
            }
        }
        State rad;
        std::copy_n(initial.begin() + 4 * i, 4, rad.begin());
        auto gas = old[i].gas;
        grrad::exchange(c.geometry, rad, gas, op, .08);
        for (int j = 0; j < 4; ++j) {
            int const k = j == 0 ? valencia::tau : j - 1;
            EXPECT_NEAR(c.gas[k], gas[k], 3.e-11);
            EXPECT_NEAR(u[4 * i + j], rad[j], 3.e-11);
            EXPECT_NEAR(c.gas[k] + u[4 * i + j], old[i].gas[k] + initial[4 * i + j], 2.e-15);
        }
    }
}

TEST(GrRadCudaExchange, GrayAndMagneticConservation) {
    if (!gpu::available()) {
        GTEST_SKIP();
    }
    for (double opacity : {2., 4.e4}) {
        gray<Cell>(opacity);
        gray<gpu::MagneticCell>(opacity);
    }
}

TEST(GrRadCudaExchange, StiffVacuumAndAtomicFailure) {
    if (!gpu::available()) {
        GTEST_SKIP();
    }
    std::array<Cell, 2> cells{};
    for (auto &cell : cells) {
        cell.gas = valencia::fromPrimitive(cell.geometry, {1, {}, 1}, 1.5);
    }
    std::array<double, 8> u{};
    Opacity const op{1.e6, 30., 1, 1.5};
    u[5] = 1;
    auto const old = cells;
    auto const before = u;
    EXPECT_THROW(gpu::exchange(cells, u, op, 1.), std::domain_error);
    EXPECT_EQ(u, before);
    EXPECT_EQ(cells[0].gas, old[0].gas);
    EXPECT_EQ(cells[1].gas, old[1].gas);
    u[5] = 0;
    EXPECT_GT(gpu::exchange(cells, u, op, 1.), 0);
    double const t = cells[0].gas[valencia::tau] / 2;
    EXPECT_NEAR(std::pow(t, 4) - u[0], 1.e-6 * u[0], 1.e-12);
    EXPECT_NEAR(cells[0].gas[valencia::tau] + u[0], 2., 1.e-15);
}

TEST(GrRadCudaExchange, RejectsInvalidLayoutBeforeLaunch) {
    std::array<Cell, 1> cells{};
    std::array<double, 3> u{};
    EXPECT_THROW(gpu::exchange(cells, u, {}, .01), std::invalid_argument);
    EXPECT_THROW(gpu::exchange(cells, u, {}, -.01), std::invalid_argument);
    EXPECT_EQ(gpu::exchange(std::span<Cell>{}, {}, {}, .01), 0);
}

template <int rank>
void spectral(bool rates, bool pairs) {
    using Solver = radiation::MultigroupExchange<rank>;
    using Band = radiation::FrequencyGroup;
    double const t = 1.e10, gamma = 5. / 3, heat = .01, dt = rates ? 0 : .01;
    auto const c = getCodeConstants();
    double const bb = c.aR * std::pow(t, 4), density = bb / 1.e-4;
    double const mu = t * c.kB / ((gamma - 1) * c.amu * heat);
    std::array const bands{Band{t, 0, 2}, Band{std::numeric_limits<double>::infinity(), 0, 2}};
    Solver solver(bands, radiation::Redistribution::none, radiation::Compton::full);
    Transport tr(rank, false);
    std::array<Cell, 2> cells{};
    std::array<valencia::Conserved, 2> gasRate{};
    std::vector<double> u(4 * tr.fields()), bins(pairs ? 2 : 0);
    for (std::size_t i = 0; i < cells.size(); ++i) {
        auto &cell = cells[i];
        cell.geometry = skew(.6 + .15 * i);
        Frame const frame(cell.geometry);
        Vec const v{.5, -.3, .2};
        double const rho = density / lorentz(v);
        cell.gas = valencia::fromPrimitive(cell.geometry,
            {rho, frame.toCoord(v), (gamma - 1) * heat * rho}, gamma);
        for (int j = 0; j < 2; ++j) {
            tr.isotropic(frame, .001 * (j + 1) * bb,
                std::span(u).subspan((2 * i + j) * tr.fields(), tr.fields()));
        }
    }
    auto const initial = u;
    auto const old = cells;
    if (rates) {
        gpu::spectrumRate(cells, u, gasRate, solver, mu, gamma, dt, bins);
    } else {
        EXPECT_GT(gpu::exchangeSpectrum(cells, u, solver, mu, gamma, dt, bins), 0);
    }
    for (std::size_t i = 0; i < cells.size(); ++i) {
        SCOPED_TRACE(i);
        Frame const frame(cells[i].geometry);
        std::array<typename Solver::Moments, 2> local;
        auto gas = old[i].gas;
        std::vector<double> z(pairs ? 1 : 0);
        for (int j = 0; j < 2; ++j) {
            tr.unpack(frame, std::span(initial).subspan((2 * i + j) * tr.fields(), tr.fields()), local[j]);
        }
        if (rates) {
            gas = grrad::spectrumRate(frame, solver, local, gas, mu, gamma, dt, z);
            EXPECT_EQ(cells[i].gas, old[i].gas);
        } else {
            grrad::exchangeSpectrum(frame, solver, local, gas, mu, gamma, dt, z);
        }
        if (pairs) {
            ASSERT_GT(z[0], 0);
            EXPECT_NEAR(bins[i], z[0], 1.e-10 * z[0]);
        }
        auto const &actual = rates ? gasRate[i] : cells[i].gas;
        for (int j = 0; j < 5; ++j) {
            EXPECT_NEAR(actual[j], gas[j], rates ? 1.e-12 * bb : 1.e-14 * density);
        }
        for (int j = 0; j < 2; ++j) {
            typename Solver::Moments expected;
            tr.pack(frame, local[j], expected);
            for (std::size_t k = 0; k < tr.fields(); ++k) {
                EXPECT_NEAR(u[(2 * i + j) * tr.fields() + k], expected[k], 1.e-12 * bb);
            }
        }
    }
}

TEST(GrRadCudaExchange, SpectralComptonAndPairRates) {
    if (!gpu::available()) {
        GTEST_SKIP();
    }
    spectral<1>(false, false);
    spectral<1>(true, true);
    spectral<2>(true, false);
    spectral<3>(true, false);
    spectral<4>(true, false);
}

} // namespace
