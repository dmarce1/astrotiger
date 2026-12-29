#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <span>
#include <stdexcept>
#include <vector>

#include <gtest/gtest.h>

#include "dust_thermal_hydro.hpp"

namespace {

using Gas = amr::Hydro3D;
using Light = RadiationState<double>;
constexpr double infinity = std::numeric_limits<double>::infinity();
constexpr std::array sizes{dust::Grain{.75, 1.}, dust::Grain{.375, 1.}};
constexpr std::array optics{dust::Optics{0., 0., 1.}, dust::Optics{0., 0., 3.},
    dust::Optics{.1, .5, .5}, dust::Optics{0., 0., .25}};

double unit() { return std::pow(getCodeConstants().aR, -.25); }

dust::ThermalModel law() {
    return {sizes, std::array{1. / unit(), 2. / unit()}, std::array{3. * unit(), infinity}, optics, 2};
}

TEST(DustThermal, RuntimeDimensionsAndUnits) {
    auto const model = law();
    EXPECT_EQ(model.absorption(1, 0), 1.);
    EXPECT_EQ(model.pressure(1, 0), 1.1);
    EXPECT_EQ(model.temperature({}, 1), 0.);
    std::array const cv{1., 2.};
    EXPECT_THROW(dust::ThermalModel(sizes, cv, std::array{infinity}, optics), std::invalid_argument);
    EXPECT_THROW(dust::ThermalModel(sizes, cv, std::array{3., 4.}, optics), std::invalid_argument);
    EXPECT_THROW(dust::ThermalModel(sizes, cv, std::array{0., infinity}, optics), std::invalid_argument);
    EXPECT_THROW(dust::ThermalModel(sizes, std::array{1., 0.}, std::array{3., infinity}, optics),
        std::invalid_argument);
    auto bad = optics;
    bad[3].absorption = -1.;
    EXPECT_THROW(dust::ThermalModel(sizes, cv, std::array{3., infinity}, bad), std::invalid_argument);
}

TEST(DustThermal, OpticalPulseHeatsUnequalGrainsAndReradiatesInfrared) {
    auto const model = law();
    dust::ThermalSystem sys(model);
    sys.dust = {{1., {}}, {1., {}}};
    sys.light = {Light({0, 0, 0, 0.}), Light({0, 0, 0, 1.})};
    sys.overlaps = {{0, 0, 1., 1.}};
    double const dt = .4;
    sys.solve(dt);
    EXPECT_GT(sys.light[0][3], 1.e-4);
    EXPECT_LT(sys.light[1][3], 1.);
    EXPECT_GT(model.temperature(sys.dust[0], 0), model.temperature(sys.dust[1], 1));
    EXPECT_GT(sys.dust[1].thermal, 0.);
    std::array<double, 2> debit{};
    for (std::size_t k = 0; k < 2; ++k) {
        double const t = model.temperature(sys.dust[k], k) / unit();
        double const ir = radiation::planckBand(0., 3. / t).fraction;
        double heat = 0;
        for (std::size_t g = 0; g < 2; ++g) {
            double const b = t * t * t * t * (g ? 1 - ir : ir);
            double const q = dt * model.c() * model.absorption(k, g) * (sys.light[g][3] - b);
            heat += q;
            debit[g] += q;
        }
        EXPECT_NEAR(sys.dust[k].thermal, heat, 1.e-12);
    }
    EXPECT_NEAR(-2 * sys.light[0][3], debit[0], 1.e-12);
    EXPECT_NEAR(2 * (1. - sys.light[1][3]), debit[1], 1.e-12);
}

TEST(DustThermal, BlackbodyEquilibriumAtRuntime) {
    for (std::size_t n : {1, 3, 7}) {
        for (std::size_t g : {1, 2, 5}) {
            std::vector<double> edges(g), cv(n, 1. / unit());
            for (std::size_t j = 0; j < g; ++j) edges[j] = (j + 1) * unit();
            edges.back() = infinity;
            dust::ThermalModel const model(std::vector(n, sizes[1]), cv, edges,
                std::vector(n * g, dust::Optics{0., 0., 1.}), 3.);
            dust::ThermalSystem sys(model);
            sys.dust.assign(n, dust::State{1., {}, 1.});
            sys.overlaps = {{0, 0, 1., 1.}};
            double lo = 0.;
            for (double edge : edges) {
                double const b = radiation::planckBand(lo, edge / unit()).fraction;
                sys.light.emplace_back(Light({0, 0, 0, b}));
                lo = edge / unit();
            }
            auto const old = sys.light;
            sys.solve(1.e15);
            for (auto const &u : sys.dust) EXPECT_NEAR(u.thermal, 1., 1.e-13);
            for (std::size_t j = 0; j < g; ++j)
                EXPECT_NEAR(sys.light[j][3], old[j][3], 1.e-13);
        }
    }
}

TEST(DustThermal, StiffOneBandConservesReducedSpeedEnergy) {
    dust::ThermalModel const model(sizes, std::array{1. / unit(), 2. / unit()},
        std::array{infinity}, std::array{optics[0], optics[1]}, 2.);
    dust::ThermalSystem sys(model);
    sys.dust = {{1., {}, .1}, {1., {}, .3}};
    sys.light = {Light({0, 0, 0, 2.3})};
    sys.overlaps = {{0, 0, 1., 1.}};
    sys.solve(1.e12);
    EXPECT_NEAR(sys.dust[0].thermal, 1., 1.e-11);
    EXPECT_NEAR(sys.dust[1].thermal, 2., 1.e-11);
    EXPECT_NEAR(sys.light[0][3], 1., 1.e-11);
    EXPECT_NEAR(sys.dust[0].thermal + sys.dust[1].thermal + 2 * sys.light[0][3], 5., 2.e-13);
}

TEST(DustThermal, OpposingGroupsCancelAndScatteringDoesNotHeat) {
    dust::ThermalModel const model(sizes, std::array{1., 2.}, std::array{3., infinity},
        std::array{dust::Optics{.5}, dust::Optics{.5}, dust::Optics{.2}, dust::Optics{.2}});
    dust::ThermalSystem sys(model);
    sys.dust = {{1., {}, .3}, {1., {}, .1}};
    sys.light = {Light({.5, 0, 0, 1.}), Light({-.5, 0, 0, 1.})};
    sys.overlaps = {{0, 0, 1., 1.}};
    sys.solve(1.);
    for (auto const &u : sys.dust) EXPECT_NEAR(u.momentum[0], 0., 1.e-17);
    EXPECT_EQ(sys.dust[0].thermal, .3);
    EXPECT_EQ(sys.dust[1].thermal, .1);
    for (auto const &u : sys.light) EXPECT_EQ(u[3], 1.);
    EXPECT_LT(sys.light[0][0], .5);
}

TEST(DustThermal, StreamingAbsorptionPaysForRecoilOnce) {
    // A transparent energetic group must not hide a small transfer, even
    // with an optically dark bin. Tiny emission keeps this beam collimated.
    dust::ThermalModel const model(sizes, std::array{1., 1.}, std::array{1., infinity},
        std::array{optics[0], dust::Optics{}, dust::Optics{}, dust::Optics{}});
    dust::ThermalSystem sys(model);
    sys.dust = {{1., {}}, {1., {}, 1.e20}};
    sys.light = {Light({.125, 0, 0, .125}), Light({0, 0, 0, 1.e20})};
    sys.overlaps = {{0, 0, 1., 1.}};
    sys.solve(1. / model.c());
    double const v = .0625 / model.c();
    EXPECT_NEAR(sys.dust[0].momentum[0], v, 1.e-15);
    EXPECT_NEAR(sys.dust[0].thermal, .0625 - .5 * v * v, 1.e-15);
    EXPECT_NEAR(sys.light[0][3], .0625, 1.e-15);
    EXPECT_EQ(sys.light[1][3], 1.e20);
    EXPECT_EQ(sys.dust[1].thermal, 1.e20);
}

TEST(DustThermal, DisconnectedThickSpectraConserveSeparately) {
    dust::ThermalModel const model(sizes, std::array{1. / unit(), 1. / unit()},
        std::array{3. * unit(), infinity},
        std::array{optics[0], dust::Optics{}, dust::Optics{}, optics[0]});
    dust::ThermalSystem sys(model);
    sys.dust = {{1., {}, 1.}, {1., {}, 1.}};
    double const b = radiation::planckBand(0., 3.).fraction;
    sys.light = {Light({0, 0, 0, b + .1}), Light({0, 0, 0, .9 - b})};
    sys.overlaps = {{0, 0, 1., 1.}};
    sys.solve(1.e20);
    EXPECT_GT(sys.dust[0].thermal, 1.);
    EXPECT_LT(sys.dust[1].thermal, 1.);
    EXPECT_NEAR(sys.dust[0].thermal + sys.light[0][3], 1.1 + b, 2.e-13);
    EXPECT_NEAR(sys.dust[1].thermal + sys.light[1][3], 1.9 - b, 2.e-13);
}

TEST(DustThermal, MidpointWorkSurvivesTinyScatteringOpacity) {
    dust::ThermalModel const model(std::span{sizes}.first(1), std::array{1.},
        std::array{infinity}, std::array{dust::Optics{0x1p-600}});
    dust::ThermalSystem sys(model);
    sys.dust = {{1., {}, .1}};
    sys.light = {Light({.25, 0., 0., 1.})};
    sys.overlaps = {{0, 0, 1., 1.}};
    sys.solve(0x1p600 / model.c());
    double const p = .125 / model.c();
    EXPECT_NEAR(sys.dust[0].momentum[0], p, 1.e-15);
    EXPECT_NEAR(sys.light[0][3], 1 - .5 * p * p, 1.e-15);
    EXPECT_EQ(sys.dust[0].thermal, .1);
}

TEST(DustThermal, ThreeIndependentWidthsAndJointSubsteps) {
    for (auto const widths : {std::array{2, 6, 4}, std::array{8, 2, 4}, std::array{4, 8, 2}}) {
        auto const [ng, nd, nr] = widths;
        Gas gas(ng, 0, amr::LayoutMode::patch, 2);
        gas.initialize([](auto const &) {
            Gas::State u;
            u.setDensity(1.);
            u.setMomentum({0., 0., 0.});
            u.setEnergy(1.e-6);
            u.setTau(Gas::State::entropyTracer(1.e-6));
            return u;
        });
        dust::Mesh mesh(nd, 2);
        for (std::size_t i = 0; i < mesh.size(); ++i) {
            mesh(i, 0) = {.2, {}, .1};
            mesh(i, 1) = {.1, {}, .04};
        }
        std::array bands{amr::M1Mesh(nr, 0, amr::LayoutMode::patch, 2),
            amr::M1Mesh(nr, 0, amr::LayoutMode::patch, 2)};
        for (auto &band : bands)
            band.initialize([](auto const &) { return Light({.05, 0, 0, .25}); });
        auto const units = getCodeConstants();
        double const mu = units.kB * unit() / (Gas::State::kGammaMinusOne * units.amu * 1.e-6);
        dust::ThermalHydro driver(gas, mesh, bands, law(), mu, .3);
        EXPECT_DOUBLE_EQ(driver.advance(0., .3), .3);
        EXPECT_GT(driver.lastRadiationCycles(), 1u);
        auto const gasTotals = gas.totals();
        long double energy = gasTotals[4], momentum = gasTotals[0];
        for (auto const &band : bands)
            for (std::size_t p = 0; p < band.size(); ++p)
                for (auto const &u : band.state(p)) {
                    energy += 2.L * u[3] / (nr * nr * nr);
                    momentum += 2.L * u[0] / (units.c * nr * nr * nr);
                }
        for (std::size_t i = 0; i < mesh.size(); ++i)
            for (auto const &u : mesh.cell(i)) {
                energy += (u.thermal + .5 * u.momentum[0] * u.momentum[0] / u.rho) / mesh.size();
                momentum += u.momentum[0] / mesh.size();
            }
        EXPECT_NEAR(energy, 1.140001, 2.e-12);
        EXPECT_NEAR(momentum, .2 / units.c, 2.e-12);
        EXPECT_GT(gasTotals[0], 0.);
        EXPECT_NE(mesh[0].thermal, .1);
    }
}

TEST(DustThermal, NonnestedCellsUseOneNewTemperatureAndFieldAcrossAllOverlaps) {
    constexpr int nd = 3, nr = 4, subdivision = 12;
    auto const model = law();
    dust::Mesh mesh(nd, 2);
    for (std::size_t i = 0; i < mesh.size(); ++i) {
        mesh(i, 0) = {.25, {}, .01 * (i + 1)};
        if (i % 3) mesh(i, 1) = {.125, {}, .02};
    }
    std::array bands{amr::M1Mesh(nr, 0, amr::LayoutMode::patch, 2),
        amr::M1Mesh(nr, 0, amr::LayoutMode::patch, 2)};
    auto const seed = [](auto const &x) { return .02 + .1 * x[0] + .2 * x[1] + .05 * x[2]; };
    for (auto &band : bands)
        band.initialize([&](auto const &x) { return Light({0., 0., 0., seed(x)}); });
    auto expected = mesh;
    double const dt = .17;
    dust::ThermalRadiation(mesh, bands, model).exchange(dt);
    // Independently sample the common fine lattice, here only 12^3.
    for (std::size_t p = 0; p < bands[0].size(); ++p) {
        auto const &box = bands[0].region(p).box;
        forEach(box, [&](auto const &x) {
            auto const i = box.flatten(x);
            std::array<double, 2> debit{};
            int constexpr size = subdivision / nr;
            forEach(amr::Region<3>(size), [&](auto const &offset) {
                amr::PointD<3> y;
                for (int a = 0; a < 3; ++a)
                    y[a] = (x[a] * size + offset[a]) * nd / subdivision;
                auto const j = mesh.index(y);
                for (std::size_t k = 0; k < 2; ++k) {
                    auto const &u = mesh(j, k);
                    if (!u.rho) continue;
                    double const t = model.temperature(u, k) / unit();
                    double const ir = radiation::planckBand(0., 3. / t).fraction;
                    for (std::size_t g = 0; g < 2; ++g) {
                        double const b = t * t * t * t * (g ? 1 - ir : ir);
                        double const q = dt * model.c() * u.rho * model.absorption(k, g) *
                            (bands[g].state(p)[i][3] - b);
                        expected(j, k).thermal += q / 64.;
                        debit[g] += q / 27.;
                    }
                }
            });
            for (std::size_t g = 0; g < 2; ++g)
                EXPECT_NEAR(model.ratio() * (seed(x) - bands[g].state(p)[i][3]), debit[g], 1.e-12);
        });
    }
    for (std::size_t i = 0; i < mesh.size(); ++i)
        for (std::size_t k = 0; k < mesh.bins(); ++k)
            EXPECT_NEAR(mesh(i, k).thermal, expected(i, k).thermal, 1.e-12);
}

TEST(DustThermal, InvalidLastPatchVetoesEntireSource) {
    dust::Mesh mesh(2, 2);
    for (std::size_t i = 0; i < mesh.size(); ++i) mesh[i] = {.5, {}, .1};
    std::array bands{amr::M1Mesh(4, 0, amr::LayoutMode::patch, 2),
        amr::M1Mesh(4, 0, amr::LayoutMode::patch, 2)};
    for (auto &band : bands)
        band.initialize([](auto const &) { return Light({.05, 0, 0, .25}); });
    dust::ThermalRadiation source(mesh, bands, law());
    bands[1].state(bands[1].size() - 1).back()[3] = -1.;
    EXPECT_THROW(source.exchange(.1), std::domain_error);
    EXPECT_EQ(mesh[0].thermal, .1);
    EXPECT_EQ(mesh[0].momentum[0], 0.);
    EXPECT_EQ(bands[0].state(0)[0][3], .25);
}

}    // namespace
