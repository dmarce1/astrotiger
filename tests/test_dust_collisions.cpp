#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <numbers>
#include <stdexcept>
#include <vector>

#include <gtest/gtest.h>

#include "dust_collisions.hpp"

namespace {

using Gas = amr::Hydro3D;
constexpr double gm1 = Gas::State::kGammaMinusOne;
constexpr std::array sizes{dust::Grain{.025, 2.}, dust::Grain{.125, 3.}};
constexpr std::array cv{.5, 2.};

// Choose units of temperature so the gas specific heat is one.
double molecularWeight() {
    auto const units = getCodeConstants();
    return units.kB / (gm1 * units.amu);
}

auto rest(std::array<double, 3> const&) {
    Gas::State u;
    u.setDensity(1.);
    u.setEnergy(1.);
    u.setTau(1.);
    return u;
}

// In the interval [0,8] the specific energies are T^2 and T + T^2/2.
// This includes a heat capacity vanishing at zero temperature.
dust::ThermalModel variableModel() {
    std::array const laws{
        dust::MaterialTable{{0., 8.}, {0., 16.}, {{}, {}}},
        dust::MaterialTable{{0., 8.}, {1., 9.}, {{}, {}}}};
    return {sizes, std::array{std::numeric_limits<double>::infinity()}, laws};
}

void checkOverlaps(bool variable) {
    constexpr double dt = .015, alpha = .4;
    for (int width : {1, 2, 4}) {
        SCOPED_TRACE(width);
        Gas gas(2, 0, amr::LayoutMode::patch, 2);
        gas.initialize(rest);
        auto& g = gas.state(0);
        auto const heat = [](std::size_t i) { return .5 + .25 * i; };
        for (std::size_t i = 0; i < 8; ++i) {
            g[0][0][i] = .25;
            g[3][0][i] = 1. + .125 * (i % 3);
            g[4][0][i] = heat(i) + .03125 / g[3][0][i];
            g[5][0][i] = Gas::State::entropyTracer(heat(i));
        }
        dust::Mesh mesh(width, sizes.size());
        for (std::size_t j = 0; j < mesh.size(); ++j) {
            mesh(j, 0) = {.125, {.25, 0, 0}, .25};
            if (j % 4 != 1)
                mesh(j, 1) = {.25 + .125 * (j % 5), {}, .125};
        }
        auto const old = mesh;
        if (variable) {
            dust::Collisions<Gas> coupling(gas, mesh, variableModel(), molecularWeight(), alpha);
            coupling.exchange(dt);
        } else dust::Collisions<Gas>(gas, mesh, sizes, cv, molecularWeight(), alpha).exchange(dt);

        // Independently integrate the uneliminated equations over the
        // common fine lattice, using the initial thermal speed only.
        auto const internal = [&](std::size_t i) { return g[4][0][i] - .03125 / g[3][0][i]; };
        std::array<double, 8> gasHeat{};
        std::vector<std::array<double, sizes.size()>> dustHeat(mesh.size());
        int const n = std::max(2, width);
        forEach(amr::Region<3>(n), [&](auto const& x) {
            auto const i = gas.region(0).box.flatten({2 * x[0] / n, 2 * x[1] / n, 2 * x[2] / n});
            auto const j = mesh.index({width * x[0] / n, width * x[1] / n, width * x[2] / n});
            double const rho = g[3][0][i];
            double const speed = std::sqrt(8 * gm1 * heat(i) / (std::numbers::pi * rho));
            for (std::size_t k = 0; k < sizes.size(); ++k) {
                auto const& u = mesh(j, k);
                if (!u.rho) continue;
                double const stop = sizes[k].materialDensity * sizes[k].radius / (rho * speed);
                double const e = u.thermal / u.rho;
                double const t = !variable ? e / cv[k] :
                    k == 0 ? std::sqrt(e) : std::sqrt(1 + 2 * e) - 1;
                double const change = 1.5 * alpha * gm1 * dt * u.rho / stop *
                    (internal(i) / rho - t) / (n * n * n);
                gasHeat[i] -= change;
                dustHeat[j][k] += change;
            }
        });
        for (std::size_t i = 0; i < 8; ++i) {
            EXPECT_EQ(g[0][0][i], .25);
            EXPECT_EQ(g[3][0][i], 1. + .125 * (i % 3));
            EXPECT_NEAR(internal(i), heat(i) + 8 * gasHeat[i], 2.e-14);
            EXPECT_NEAR(std::pow(g[5][0][i], Gas::State::kGamma), internal(i), 2.e-14);
        }
        for (std::size_t j = 0; j < mesh.size(); ++j) {
            for (std::size_t k = 0; k < sizes.size(); ++k) {
                EXPECT_EQ(mesh(j, k).momentum, old(j, k).momentum);
                EXPECT_EQ(mesh(j, k).rho, old(j, k).rho);
                EXPECT_NEAR(mesh(j, k).thermal - old(j, k).thermal,
                    mesh.size() * dustHeat[j][k], 2.e-14);
            }
        }
    }
}

TEST(DustCollisions, BothTemperaturesAreImplicitOnEveryOverlap) {
    checkOverlaps(false);
}

TEST(DustCollisions, VariableCapacityIsImplicitOnEveryOverlap) {
    checkOverlaps(true);
}

TEST(DustCollisions, StiffLimitUsesIntegratedGrainEnergy) {
    for (int width : {1, 4}) {
        Gas gas(2, 0, amr::LayoutMode::patch, 2);
        gas.initialize(rest);
        dust::Mesh mesh(width, sizes.size());
        for (std::size_t j = 0; j < mesh.size(); ++j) {
            mesh(j, 0) = {2., {}, 0.};
            mesh(j, 1) = {1., {}, 13.};
        }
        dust::Collisions<Gas>(gas, mesh, variableModel(), molecularWeight(), 1.).exchange(1.e50);
        // 14 = T + 2*T^2 + (T + T^2/2) has its positive root at T=2.
        EXPECT_NEAR(gas.totals()[4], 2., 2.e-14);
        for (std::size_t j = 0; j < mesh.size(); ++j) {
            EXPECT_NEAR(mesh(j, 0).thermal, 8., 2.e-14);
            EXPECT_NEAR(mesh(j, 1).thermal, 4., 2.e-14);
        }
    }
}

TEST(DustCollisions, StiffLimitSharesHeatAccordingToCapacity) {
    for (int width : {1, 4}) {
        Gas gas(2, 0, amr::LayoutMode::patch, 2);
        gas.initialize(rest);
        dust::Mesh mesh(width, sizes.size());
        for (std::size_t j = 0; j < mesh.size(); ++j) {
            mesh(j, 0) = {2., {}, 0.};
            mesh(j, 1) = {1., {}, 8.};
        }
        dust::Collisions<Gas>(gas, mesh, sizes, cv, molecularWeight(), 1.).exchange(1.e50);
        constexpr double temperature = 9. / 4.;
        EXPECT_NEAR(gas.totals()[4], temperature, 2.e-14);
        for (std::size_t j = 0; j < mesh.size(); ++j) {
            EXPECT_NEAR(mesh(j, 0).thermal, temperature, 2.e-14);
            EXPECT_NEAR(mesh(j, 1).thermal, 2 * temperature, 2.e-14);
        }
    }
}

TEST(DustCollisions, OptionalAndValidated) {
    Gas gas(2, 0, amr::LayoutMode::patch, 2);
    gas.initialize(rest);
    dust::Mesh mesh(2, sizes.size());
    mesh(0, 0) = {1., {}, 0.};
    double const mu = molecularWeight();
    using Source = dust::Collisions<Gas>;
    Source(gas, mesh, sizes, cv, mu, 0.).exchange(1.);
    Source(gas, mesh, sizes, cv, mu, 1.).exchange(0.);
    EXPECT_EQ(mesh(0, 0).thermal, 0.);
    EXPECT_THROW(Source(gas, mesh, sizes, cv, mu, 1.1), std::invalid_argument);
    EXPECT_THROW(Source(gas, mesh, sizes, cv, 0., 1.), std::invalid_argument);
    EXPECT_THROW(Source(gas, mesh, sizes, cv, mu, 1.).exchange(-.1), std::invalid_argument);
    mesh(7, 1).thermal = 1.;
    EXPECT_THROW(Source(gas, mesh, sizes, cv, mu, 1.).exchange(1.), std::domain_error);
    EXPECT_EQ(mesh(0, 0).thermal, 0.);
}

}    // namespace
