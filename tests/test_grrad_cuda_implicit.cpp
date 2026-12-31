#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <exception>
#include <limits>
#include <span>
#include <vector>

#include <gtest/gtest.h>

#include "physical_constants.hpp"
#include "constants.hpp"
#include "grrad_cuda_exchange.hpp"
#include "grrad_parallel.hpp"
#include "grrad_spectrum.hpp"

namespace {

using namespace grrad;
using Band = radiation::FrequencyGroup;
constexpr double infinity = std::numeric_limits<double>::infinity();

fo_ccz4::State metric(double lapse) {
    fo_ccz4::AdmData data;
    data.spatial = {1.25, .15, -.2, 1.5, .25, .9};
    data.lapse = lapse;
    data.shift = {.12, -.15, .02};
    return fo_ccz4::fromAdm(data);
}

struct Plasma {
    static constexpr double gamma = 4. / 3, mu = .5, seed = .06, theta = .5;
    static constexpr std::array energies{.4, 1., 1.6, 2.4};
    Constants const c = getCodeConstants();
    double const electron = PhysicalConstants::electronMass<double>() * getUnits().g2code();
    double const b = electron / (2 * mu * c.amu);
    double const rest = electron * c.c * c.c / c.kB;
    double const bb = c.aR * std::pow(theta * rest, 4);
    double const density = .025 * bb / b;
    std::array<Band, 4> const groups{Band{.8 * rest, 0, 1}, Band{1.2 * rest, 0, 1},
        Band{2 * rest, 0, 1}, Band{infinity, 0, 1}};

    // Construct the material stress independently. At gamma_l = 2 each
    // kinetic lepton has pressure (gamma_l - 1/gamma_l) / 3 = 1/2.
    Cell cell(std::size_t bins, double sign) const {
        Cell cell;
        cell.geometry = metric(.7 + sign * .075);
        Frame const frame(cell.geometry);
        Vec const v{sign * .25, -.12, .06};
        double const w = lorentz(v);
        double const thermalPressure = 2 * b * theta * (1 + (bins == 1 ? seed : 0));
        double const pairEnergy = bins == 0 ? 0 : (bins == 1 ? 2 : 4) * b * seed;
        double const pairPressure = bins > 1 ? b * seed : 0;
        double const pressure = thermalPressure + pairPressure;
        double const h = 1 + gamma / (gamma - 1) * thermalPressure + pairEnergy + pairPressure;
        double const d = density * frame.volume;
        auto const momentum = frame.lower(v);
        for (int i = 0; i < 3; ++i) {
            cell.gas[i] = d * h * w * momentum[i];
        }
        cell.gas[valencia::mass] = d;
        cell.gas[valencia::tau] = d * (h * w - 1 - pressure / w);
        return cell;
    }
};

template <int rank>
void compareStage(std::size_t bins) {
    using Solver = radiation::MultigroupExchange<rank>;
    constexpr std::size_t fields = (rank + 1) * (rank + 1), groups = 4;
    constexpr double dt = .0125;
    Plasma const p;
    radiation::PairModel model;
    if (bins > 1) {
        model.gammas = {1., 2., 5.};
    }
    Solver solver(p.groups, radiation::Redistribution::none, radiation::Compton::full, model);
    Transport tr(rank, false);
    std::array const original{p.cell(bins, 1), p.cell(bins, -1)};
    auto cells = original;
    std::array<valencia::Conserved, 2> gasRate{};
    std::array<double, 2 * fields * groups> start{};
    std::vector<double> initial(2 * bins);
    for (std::size_t i = 0; i < cells.size(); ++i) {
        Frame const frame(cells[i].geometry);
        if (bins) {
            initial[i * bins + (bins > 1 ? 1 : 0)] = p.seed;
        }
        for (std::size_t g = 0; g < groups; ++g) {
            tr.isotropic(frame, .001 * (g + 1) * p.bb,
                std::span(start).subspan((i * groups + g) * fields, fields));
        }
    }
    auto updated = start, rate = start;
    auto z = initial, dz = initial;
    EXPECT_GT(gpu::exchangeSpectrum(cells, updated, solver, p.mu, p.gamma, dt, z), 0);
    gpu::spectrumRate(original, rate, gasRate, solver, p.mu, p.gamma, dt, dz);
    for (std::size_t i = 0; i < cells.size(); ++i) {
        SCOPED_TRACE(i);
        Frame const frame(original[i].geometry);
        std::array<typename Solver::Moments, groups> reference{};
        for (std::size_t g = 0; g < groups; ++g) {
            tr.unpack(frame, std::span(start).subspan((i * groups + g) * fields, fields), reference[g]);
        }
        auto slopes = reference;
        auto gas = original[i].gas;
        std::vector<double> referenceZ(bins);
        std::copy_n(initial.begin() + i * bins, bins, referenceZ.begin());
        auto referenceDz = referenceZ;
        auto const expectedRate = spectrumRate(frame, solver, slopes, gas, p.mu, p.gamma,
            dt, referenceDz);
        exchangeSpectrum(frame, solver, reference, gas, p.mu, p.gamma, dt, referenceZ);

        State transfer{};
        double number = 0;
        double const scale = frame.volume * p.bb;
        for (std::size_t g = 0; g < groups; ++g) {
            std::size_t const first = (i * groups + g) * fields;
            typename Solver::Moments accepted{}, packed{}, packedRate{};
            tr.unpack(frame, std::span(updated).subspan(first, fields), accepted);
            ASSERT_GT(accepted[0], 0);
            EXPECT_GE(accepted[0], std::hypot(accepted[1], accepted[2], accepted[3]));
            tr.pack(frame, reference[g], packed);
            tr.pack(frame, slopes[g], packedRate);
            for (std::size_t f = 0; f < fields; ++f) {
                auto const k = first + f;
                double const diff = updated[k] - start[k];
                EXPECT_NEAR(updated[k], packed[f], 2.e-12 * scale);
                EXPECT_NEAR(rate[k], packedRate[f], 5.e-11 * scale);
                EXPECT_NEAR(dt * rate[k], diff, 2.e-12 * scale);
                if (f < 4) {
                    transfer[f] += diff;
                }
            }
            number += (updated[first] - start[first]) / p.energies[g];
        }
        for (std::size_t k = 0; k < bins; ++k) {
            auto const j = i * bins + k;
            double const old = initial[j];
            EXPECT_GE(z[j], 0);
            EXPECT_NEAR(z[j], referenceZ[k], 2.e-12);
            EXPECT_NEAR(dz[j], referenceDz[k], 5.e-11);
            EXPECT_NEAR(z[j] - old, dt * dz[j], 2.e-12);
            number += 2 * p.b * original[i].gas[valencia::mass] * (z[j] - old);
        }
        // Two photons disappear per new pair. No true absorption here.
        EXPECT_NEAR(number, 0, 2.e-12 * scale);
        EXPECT_GT(std::abs(transfer[1]), 1.e-10 * scale);
        EXPECT_EQ(cells[i].geometry, original[i].geometry);
        EXPECT_EQ(cells[i].gas[valencia::mass], original[i].gas[valencia::mass]);
        EXPECT_EQ(gasRate[i][valencia::mass], 0);
        EXPECT_GT(cells[i].gas[valencia::tau], 0);
        for (int k = 0; k < 4; ++k) {
            int const j = k == 0 ? valencia::tau : k - 1;
            EXPECT_NEAR(cells[i].gas[j], gas[j], 2.e-12 * scale);
            EXPECT_NEAR(gasRate[i][j], expectedRate[j], 5.e-11 * scale);
            EXPECT_NEAR(cells[i].gas[j] - original[i].gas[j], -transfer[k], 2.e-12 * scale);
            EXPECT_NEAR(dt * gasRate[i][j], -transfer[k], 2.e-12 * scale);
        }
    }
}

TEST(GrRadCudaImplicit, PositiveFiniteDiagonalAcrossAngularRanks) {
    if (!gpu::available()) {
        GTEST_SKIP();
    }
    compareStage<1>(0);
    compareStage<2>(0);
    compareStage<3>(0);
    compareStage<4>(0);
}

TEST(GrRadCudaImplicit, ThermalAndIsotropicKineticPairStages) {
    if (!gpu::available()) {
        GTEST_SKIP();
    }
    compareStage<1>(1);
    compareStage<2>(3);
}

TEST(GrRadCudaImplicit, StiffEmissionFromVacuumPreservesHeatBudget) {
    if (!gpu::available()) {
        GTEST_SKIP();
    }
    using Solver = radiation::MultigroupExchange<1>;
    constexpr double t = 1.e7, gamma = 5. / 3, heat = .01, dt = .5;
    auto const c = getCodeConstants();
    double const mu = t * c.kB / ((gamma - 1) * c.amu * heat);
    double const density = c.aR * std::pow(t, 4) / .2;
    std::array const groups{Band{2 * t, 10, 2}, Band{infinity, 10, 2}};
    Solver solver(groups, radiation::Redistribution::none, radiation::Compton::full);
    std::array<Cell, 1> cells{};
    cells[0].gas = {0, 0, 0, density, heat * density};
    auto const before = cells;
    std::array<double, 8> u{}, stage{};
    std::array<valencia::Conserved, 1> change{};
    std::array<Solver::Moments, 2> expected{};
    auto reference = before[0].gas;
    exchangeSpectrum(Frame(before[0].geometry), solver, expected, reference, mu, gamma, dt);

    // A frozen-temperature emission trial would exceed the available
    // thermal energy. This exercises the secant and cone backtracking.
    EXPECT_GT(gpu::exchangeSpectrum(cells, u, solver, mu, gamma, dt), 1);
    gpu::spectrumRate(before, stage, change, solver, mu, gamma, dt);
    double const initial = before[0].gas[valencia::tau];
    double const final = cells[0].gas[valencia::tau];
    ASSERT_GT(final, 0);
    EXPECT_LT(final, initial);
    EXPECT_NEAR(final, reference[valencia::tau], 2.e-11 * initial);
    EXPECT_NEAR(final + u[0] + u[4], initial, 2.e-13 * initial);
    EXPECT_NEAR(dt * change[0][valencia::tau], final - initial, 2.e-11 * initial);
    for (int i = 0; i < 8; ++i) {
        EXPECT_NEAR(u[i], expected[i / 4][i % 4], 2.e-11 * initial);
        EXPECT_NEAR(u[i], dt * stage[i], 2.e-11 * initial);
    }
}

TEST(GrRadCudaImplicit, RayPairTilesReproduceASingleZone) {
    if (!gpu::available()) {
        GTEST_SKIP();
    }
    // Six copies require more than 16 MiB for unblocked ray histograms.
    // A single copy fits in one pass. The split must not reorder FP sums.
    constexpr std::size_t n = 12, count = 6, width = 4 * n;
    Plasma const p;
    std::array<Band, n> bands{};
    for (std::size_t g = 0; g < n; ++g) {
        bands[g] = {g + 1 < n ? (g + 1) * .2 * p.rest : infinity, .1, 1};
    }
    radiation::MultigroupExchange<1> solver(bands, radiation::Redistribution::none,
        radiation::Compton::full);
    std::array<Cell, count> cells{};
    cells.fill(p.cell(1, 1));
    Frame const frame(cells.front().geometry);
    Transport tr(1, false);
    std::array<double, width> single{};
    for (std::size_t g = 0; g < n; ++g) {
        tr.isotropic(frame, .001 * (g + 1) * p.bb, std::span(single).subspan(4 * g, 4));
    }
    std::array<double, count * width> batch{};
    for (std::size_t i = 0; i < count; ++i) {
        std::copy(single.begin(), single.end(), batch.begin() + i * width);
    }
    std::array<valencia::Conserved, count> rates{};
    std::array<valencia::Conserved, 1> gas{};
    std::array<double, count> z{};
    z.fill(p.seed);
    std::array pair{p.seed};
    gpu::spectrumRate(std::span(cells).first(1), single, gas, solver, p.mu, p.gamma, 0, pair);
    gpu::spectrumRate(cells, batch, rates, solver, p.mu, p.gamma, 0, z);
    for (std::size_t i = 0; i < count; ++i) {
        EXPECT_EQ(gas[0], rates[i]);
        EXPECT_EQ(pair[0], z[i]);
        EXPECT_TRUE(std::equal(single.begin(), single.end(), batch.begin() + i * width));
    }
}

TEST(GrRadCudaImplicit, InvalidLateCellRejectsWholeBatch) {
    if (!gpu::available()) {
        GTEST_SKIP();
    }
    Plasma const p;
    radiation::MultigroupExchange<1> solver(p.groups, radiation::Redistribution::none,
        radiation::Compton::full);
    for (int bad = 0; bad < 4; ++bad) {
        SCOPED_TRACE(bad);
        std::array cells{p.cell(1, 1), p.cell(1, -1)};
        std::array z{p.seed, p.seed};
        std::array<double, 32> u{};
        for (int i = 0; i < 8; ++i) {
            u[4 * i] = .002 * p.bb;
        }
        if (bad == 0) {
            cells.back().gas[valencia::tau] = 0;
        } else if (bad == 1) {
            u.back() = p.bb; // flux exceeds the energy
        } else if (bad == 2) {
            z.back() = -.001;
        } else {
            z.back() = 200; // insufficient rest energy for these pairs
        }
        std::array<valencia::Conserved, 2> rates{};
        rates[0].fill(13);
        rates[1].fill(19);
        auto const before = cells;
        auto const radiation = u;
        auto const abundance = z;
        auto const untouched = rates;
        EXPECT_THROW(gpu::exchangeSpectrum(cells, u, solver, p.mu, p.gamma, .01, z),
            std::exception);
        EXPECT_EQ(u, radiation);
        EXPECT_EQ(z, abundance);
        EXPECT_EQ(cells[0].gas, before[0].gas);
        EXPECT_EQ(cells[1].gas, before[1].gas);
        EXPECT_THROW(gpu::spectrumRate(cells, u, rates, solver, p.mu, p.gamma, .01, z),
            std::exception);
        EXPECT_EQ(u, radiation);
        EXPECT_EQ(z, abundance);
        EXPECT_EQ(rates, untouched);
    }
}

} // namespace
