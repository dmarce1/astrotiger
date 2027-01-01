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
#include "../src/dust_thermal_linear.hpp"

namespace {

using Gas = amr::Hydro3D;
using Light = RadiationState<double>;
constexpr double infinity = std::numeric_limits<double>::infinity();
constexpr std::array sizes{dust::Grain{.75, 1.}, dust::Grain{.375, 1.}};
constexpr std::array optics{dust::Optics{0., 0., 1.}, dust::Optics{0., 0., 3.},
    dust::Optics{.1, .5, .5}, dust::Optics{0., 0., .25}};

double unit() { return std::pow(getCodeConstants().aR, -.25); }

TEST(DustThermal, CoupledLinearSolveUsesIntermediateResidual) {
    using dust::thermal_detail::Array;
    Array const rhs{1, 0};
    Array x, ax(2);
    std::array<Array, 4> work;
    auto const apply = [](Array const &v, Array &y) {
        y[0] = (3 * v[0] - v[1]) / 4;
        y[1] = (3 * v[1] - v[0]) / 4;
    };
    // The first alpha step leaves s = (0, 1/3), so omega must contribute.
    dust::thermal_detail::linearSolve(rhs, x, work, apply);
    EXPECT_NEAR(x[0], 1.5, 1.e-14);
    EXPECT_NEAR(x[1], .5, 1.e-14);
    apply(x, ax);
    EXPECT_LE(std::hypot(rhs[0] - ax[0], rhs[1] - ax[1]), 1.e-14L);
}

TEST(DustMaterial, IntegratedEnergyAndInverseAtKnotsAndInTail) {
    std::array const grid{0., 1., 3., 5.};
    dust::HeatCapacity const law(grid, std::array{0., 2., 1., 1.});
    EXPECT_EQ(law.energy(0), 0);
    EXPECT_EQ(law.energy(.5), .25);
    EXPECT_EQ(law.energy(2), 2.75);
    EXPECT_EQ(law.energy(3), 4);
    EXPECT_EQ(law.energy(9), 10);
    for (double t : {0., 1.e-12, .5, 1., 1.375, 2.95, 3., 4., 5., 6.}) {
        for (long double extra : {0.L, 1.L, 1.e20L})
            EXPECT_NEAR(law.temperature(law.energy(t) + extra * t, extra), t, 2.e-15 * t);
    }
    EXPECT_THROW(law.temperature(-1), std::domain_error);
    EXPECT_THROW(law.cv(infinity), std::domain_error);
    EXPECT_THROW(dust::HeatCapacity(grid, std::array{1., 2., 0., 3.}), std::invalid_argument);
    EXPECT_THROW(dust::HeatCapacity(std::array{0., 0.}, std::array{1., 2.}), std::invalid_argument);
}

TEST(DustMaterial, OpticalKnotsAndBounds) {
    auto table = dust::MaterialTable::sample(std::array{0., 2.}, 1,
        [](double t) { return 1. + t; },
        [](double t, std::size_t) { return dust::Optics{t, t / 2, 0.}; });
    auto const model = [&] {
        return dust::ThermalModel(std::span{sizes}.first(1), std::array{infinity}, std::span{&table, 1});
    };
    auto const m = model();
    EXPECT_TRUE(m.active());
    EXPECT_EQ(m.pressure(0, 0, 0), 0.);
    EXPECT_EQ(m.pressure(0, 0, 1), .5);
    EXPECT_EQ(m.pressure(0, 0, 3), 0.);
    EXPECT_EQ(m.cv(0, 3), 3.);
    EXPECT_EQ(m.energy(0, 3), 7.);
    EXPECT_THROW(m.pressure(0, 0), std::logic_error);
    EXPECT_THROW(m.cv(0), std::logic_error);
    table.optics.back().asymmetry = 2.;
    EXPECT_THROW(model(), std::invalid_argument);
    table.optics.pop_back();
    EXPECT_THROW(model(), std::invalid_argument);
}

TEST(DustMaterial, AbsorptionFallsToZeroAcrossSharpTransition) {
    dust::MaterialTable const table{{0., .2, .21}, {1., 1., 1.},
        {{0., 0., 1.}, {0., 0., 1.}, {}}};
    dust::ThermalModel const m(std::span{sizes}.first(1), std::array{infinity}, std::span{&table, 1});
    dust::ThermalSystem sys(m);
    sys.dust = {{1., {}}};
    sys.light = {Light({0., 0., 0., 1.})};
    sys.overlaps = {{0, 0, 1., 1.}};
    sys.solve(1. / m.c());
    double const t = sys.dust[0].thermal;
    EXPECT_GT(t, .2);
    EXPECT_LT(t, .21);
    EXPECT_NEAR(t, (.21 - t) * 100 * (sys.light[0][3] - m.aR() * std::pow(t, 4)), 1.e-12);
    EXPECT_NEAR(t + sys.light[0][3], 1., 1.e-13);
}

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

TEST(DustThermal, ColdDiluteGrainsConserveEnergyAndSatisfyEachExchangeEquation) {
    dust::ThermalModel const model(sizes, std::array{.01 / unit(), .1 / unit()},
        std::array{infinity}, std::array{optics[0], optics[1]});
    for (double initial : {0., 1.e-90, .01}) {
        SCOPED_TRACE(initial);
        dust::ThermalSystem sys(model);
        sys.dust = {{.01, {}, initial * .0001}, {.02, {}, .002}};
        sys.light = {Light({0, 0, 0, 1.})};
        sys.overlaps = {{0, 0, 1., 1.}};
        auto const old = sys.dust;
        double const dt = 100. / model.c();
        sys.solve(dt);
        double const e = sys.light[0][3];
        ASSERT_GT(e, 0.);
        EXPECT_NEAR(e + sys.dust[0].thermal + sys.dust[1].thermal,
            1. + old[0].thermal + old[1].thermal, 1.e-13);
        for (std::size_t k = 0; k < old.size(); ++k) {
            auto const &u = sys.dust[k];
            ASSERT_GT(u.thermal, 0.);
            double const t = model.temperature(u, k);
            double const b = model.aR() * std::pow(t, 4);
            double const q = dt * model.c() * u.rho * model.absorption(k, 0);
            double const residual = u.thermal - old[k].thermal + q * (b - e);
            EXPECT_NEAR(residual, 0., 1.e-12 * (u.thermal + q * (b + e)));
        }
    }
}

TEST(DustThermal, StiffTwoBandExchangeDoesNotFreezeOtherGrains) {
    // With one global damping factor one row cuts the step
    // repeatedly and the coupled solve exhausts all 192 iterations.
    dust::ThermalModel const model(sizes, std::array{.01 / unit(), .1 / unit()},
        std::array{3. * unit(), infinity}, std::array{optics[0], optics[1], optics[1], optics[0]});
    dust::ThermalSystem sys(model);
    sys.dust = {{.1, {}, .0001}, {.2, {}, .0002}};
    sys.light = {Light({0, 0, 0, 1.}), Light({0, 0, 0, .1})};
    sys.overlaps = {{0, 0, 1., 1.}};
    auto const old = sys.dust;
    double const dt = 100. / model.c();
    sys.solve(dt);

    for (auto const &light : sys.light) ASSERT_GT(light[3], 0.);
    EXPECT_NEAR(sys.dust[0].thermal + sys.dust[1].thermal + sys.light[0][3] + sys.light[1][3],
        1.1003, 1.e-13);
    for (std::size_t k = 0; k < old.size(); ++k) {
        auto const &u = sys.dust[k];
        ASSERT_GT(u.thermal, 0.);
        double const t = model.temperature(u, k);
        double const b = model.aR() * std::pow(t, 4);
        double const f = radiation::planckBand(0., model.upper(0) / t).fraction;
        double const q = dt * model.c() * u.rho;
        double const exchange = model.absorption(k, 0) * (sys.light[0][3] - b * f) +
            model.absorption(k, 1) * (sys.light[1][3] - b * (1. - f));
        EXPECT_NEAR(u.thermal - old[k].thermal, q * exchange, 1.e-11);
    }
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

// t is T in units with a_R T^4 = t^4. The specific energy in bin k
// is (1 + k)t + t^2/2 throughout the tested interval [0, 1].
double scaledTemperature(dust::State const &u, std::size_t k) {
    double const b = 1. + k;
    double const e = u.thermal / u.rho;
    return 2 * e / (b + std::sqrt(b * b + 2 * e));
}

double absorptionEfficiency(std::size_t k, std::size_t g, double t) {
    if (g == 0) return k ? .25 + .3 * t : .4 * t;
    return k ? 1. - .5 * t : 1. - .3 * t;
}

dust::ThermalModel varyingLaw() {
    std::array<dust::MaterialTable, 2> tables;
    for (std::size_t k = 0; k < 2; ++k) {
        auto &table = tables[k];
        for (double t : {0., 1.}) {
            table.temperature.push_back(t * unit());
            table.cv.push_back((1. + k + t) / unit());
            table.optics.push_back({.25 + .5 * t, -.5 + t, absorptionEfficiency(k, 0, t)});
            table.optics.push_back({.5 - .25 * t, .75 - .5 * t, absorptionEfficiency(k, 1, t)});
        }
    }
    return {sizes, std::array{3. * unit(), infinity}, tables, 2.};
}

TEST(DustThermal, BothEnergyAndRecoilUseFinalGrainProperties) {
    auto const model = varyingLaw();
    dust::ThermalSystem sys(model);
    sys.dust = {{.5, {.01, 0., 0.}}, {.25, {-.01, 0., 0.}, .05125}};
    sys.light = {Light({.0625, 0., 0., .25}), Light({-.09, 0., 0., .75})};
    sys.overlaps = {{0, 0, 1., 1.}};
    auto const grains = sys.dust;
    auto const bands = sys.light;
    double const dt = .4 / model.c();
    sys.solve(dt);
    // Group 0 has zero absorption in the initially cold first bin.
    // Group 1 must activate this channel within the same step.
    std::array<double, 2> debit{}, impulse{};
    for (std::size_t k = 0; k < 2; ++k) {
        auto const &u = sys.dust[k];
        double const t = scaledTemperature(u, k);
        ASSERT_GT(t, .1);
        ASSERT_LT(t, 1.);
        EXPECT_NEAR(model.temperature(u, k) / unit(), t, 2.e-13);
        double const ir = radiation::planckBand(0., 3. / t).fraction;
        double const mid = .5 * (u.momentum[0] + grains[k].momentum[0]);
        double heat = 0, kick = 0;
        for (std::size_t g = 0; g < 2; ++g) {
            double const a = (1. + k) * absorptionEfficiency(k, g, t);
            // Interpolate the efficiency and asymmetry separately. The
            // resulting transport scattering coefficient is quadratic.
            double const scatter = g ? .5 - .25 * t : .25 + .5 * t;
            double const s = (1. + k) * scatter * (g ? .25 + .5 * t : 1.5 - t);
            double const b = t * t * t * t * (g ? 1. - ir : ir);
            double const q = dt * model.c() * u.rho * a * (sys.light[g][3] - b);
            double const work = dt * mid * sys.light[g][0];
            double const dp = dt * u.rho * (a + s) * sys.light[g][0];
            heat += q - a * work;
            debit[g] += q + s * work;
            kick += dp;
            impulse[g] += dp;
        }
        EXPECT_NEAR(u.thermal - grains[k].thermal, heat, 1.e-12);
        EXPECT_NEAR(u.momentum[0] - grains[k].momentum[0], kick, 1.e-13);
    }
    for (std::size_t g = 0; g < 2; ++g) {
        EXPECT_NEAR(2 * (bands[g][3] - sys.light[g][3]), debit[g], 1.e-12);
        EXPECT_NEAR(2 * (bands[g][0] - sys.light[g][0]) / model.c(), impulse[g], 1.e-13);
    }
}

TEST(DustThermal, ReusedWorkspaceTracksTemperatureAndChangingOverlapSize) {
    // Four bins and eight groups give 256 entries for eight fine dust
    // cells under one light cell. Nine cells exercise the streaming path.
    std::array<dust::MaterialTable, 4> tables;
    for (auto &table : tables) {
        for (double t : {0., 1.}) {
            table.temperature.push_back(t * unit());
            table.cv.push_back(1. / unit());
            for (int g = 0; g < 8; ++g)
                table.optics.push_back({0., 0., g == 0 ? t : .5});
        }
    }
    double const u = unit();
    dust::ThermalModel const model(std::array{sizes[0], sizes[1], sizes[0], sizes[1]},
        std::array{u, 2 * u, 3 * u, 4 * u, 5 * u, 6 * u, 7 * u, infinity}, tables);
    dust::ThermalSystem sys(model);
    double const dt = .1 / model.c();
    for (std::size_t cells : {1, 8, 9, 8, 1}) {
        sys.clear();
        sys.light.assign(8, Light({0., 0., 0., .125}));
        for (std::size_t j = 0; j < cells; ++j) {
            sys.overlaps.push_back({j, 0, 1., 1. / cells});
            for (std::size_t k = 0; k < 4; ++k)
                sys.dust.push_back({.25, {}, (j + k) % 2 ? .125 : 0.});
        }
        auto const initial = sys.dust;
        sys.solve(dt);
        // The first group turns on in initially cold grains. Recompute
        // every exchange at the final temperature without the workspace.
        std::array<double, 8> debit{};
        for (std::size_t i = 0; i < sys.dust.size(); ++i) {
            auto const &grain = sys.dust[i];
            auto const k = i % model.bins();
            double const t = model.temperature(grain, k);
            ASSERT_GT(t, 0.);
            double heat = 0.;
            for (std::size_t g = 0; g < model.groups(); ++g) {
                auto const band = radiation::planckBand(g ? model.upper(g - 1) / t : 0.,
                    model.upper(g) / t);
                double const black = model.aR() * std::pow(t, 4) * band.fraction;
                double const q = dt * model.c() * grain.rho * model.absorption(k, g, t) *
                    (sys.light[g][3] - black);
                heat += q;
                debit[g] += q / cells;
            }
            EXPECT_NEAR(grain.thermal - initial[i].thermal, heat, 2.e-13);
        }
        for (std::size_t g = 0; g < model.groups(); ++g)
            EXPECT_NEAR(.125 - sys.light[g][3], debit[g], 2.e-13);
    }
}

TEST(DustThermal, ThickVariableGrainsShareBlackbodyEquilibrium) {
    auto const model = varyingLaw();
    dust::ThermalSystem sys(model);
    sys.dust = {{1., {}, .5}, {1., {}, 1.3}};
    sys.overlaps = {{0, 0, 1., 1.}};
    // Choose the budget at t = 3/4, then disturb both bins and bands.
    double const equilibrium = std::pow(.75, 4);
    double const total = 1.03125 + 1.78125 + 2 * equilibrium;
    sys.light = {Light({0., 0., 0., .2}), Light({0., 0., 0., (total - 1.8) / 2 - .2})};
    sys.solve(1.e13 / model.c());
    EXPECT_NEAR(sys.dust[0].thermal, 1.03125, 1.e-11);
    EXPECT_NEAR(sys.dust[1].thermal, 1.78125, 1.e-11);
    EXPECT_NEAR(sys.light[0][3], equilibrium * radiation::planckBand(0., 4.).fraction, 1.e-11);
    EXPECT_NEAR(sys.dust[0].thermal + sys.dust[1].thermal +
        2 * (sys.light[0][3] + sys.light[1][3]), total, 2.e-13);
}

TEST(DustThermal, FlatTablesRecoverConstantModel) {
    std::array<dust::MaterialTable, 2> tables;
    for (std::size_t k = 0; k < 2; ++k) {
        double const cv = (1. + k) / unit();
        auto const a = optics[2 * k], b = optics[2 * k + 1];
        tables[k] = {{0., unit()}, {cv, cv}, {a, b, a, b}};
    }
    auto const fixed = law();
    dust::ThermalModel const tabulated(sizes, std::array{3. * unit(), infinity}, tables, 2.);
    dust::ThermalSystem legacy(fixed), table(tabulated);
    for (auto *sys : {&legacy, &table}) {
        sys->dust = {{1., {}, .2}, {.5, {}, .1}};
        sys->light = {Light({.05, 0., 0., .3}), Light({-.08, 0., 0., .7})};
        sys->overlaps = {{0, 0, 1., 1.}};
        sys->solve(.3 / fixed.c());
    }
    for (std::size_t i = 0; i < 2; ++i) {
        EXPECT_NEAR(table.dust[i].thermal, legacy.dust[i].thermal, 1.e-13);
        EXPECT_NEAR(table.dust[i].momentum[0], legacy.dust[i].momentum[0], 1.e-14);
        for (int j = 0; j < 4; ++j)
            EXPECT_NEAR(table.light[i][j], legacy.light[i][j], 1.e-13);
    }
}

void checkNonnested(dust::ThermalModel const &model, bool varying) {
    constexpr int nd = 3, nr = 4, subdivision = 12;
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
                    double const t = varying ? scaledTemperature(u, k) :
                                               model.temperature(u, k) / unit();
                    double const ir = radiation::planckBand(0., 3. / t).fraction;
                    for (std::size_t g = 0; g < 2; ++g) {
                        double const b = t * t * t * t * (g ? 1 - ir : ir);
                        double const a = varying ? (1. + k) * absorptionEfficiency(k, g, t) :
                                                   model.absorption(k, g);
                        double const q = dt * model.c() * u.rho * a *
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

TEST(DustThermal, NonnestedCellsUseOneNewTemperatureAndFieldAcrossAllOverlaps) {
    checkNonnested(law(), false);
}

TEST(DustThermal, NonnestedCellsUseFinalTemperaturesOnBothMeshes) {
    checkNonnested(varyingLaw(), true);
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
