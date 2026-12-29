#include <array>
#include <cmath>
#include <cstddef>
#include <span>
#include <stdexcept>

#include <gtest/gtest.h>

#include "amr_radiation_hydro.hpp"
#include "amr_ratio.hpp"
#include "constants.hpp"
#include "dust.hpp"
#include "dust_radiation.hpp"

namespace {

using Gas = amr::Hydro3D;
constexpr double ratio = 3.;

// In the reduced-speed equations the radiation invariants are R E and R H/c.
// Track the two masses separately so a transfer between phases cannot pass.
auto totals(Gas const& gas, dust::Mesh const& grains, amr::M1Mesh const& light, int lightWidth) {
    auto const hydro = gas.totals();
    std::array<long double, 6> sum{hydro[0], hydro[1], hydro[2], hydro[3], hydro[4], 0};
    double const c = getCodeConstants().c;
    for (std::size_t p = 0; p < light.size(); ++p) {
        double const h = 1. / (lightWidth * amr::refinementPower(light.region(p).level));
        double const weight = ratio * h * h * h;
        for (auto const& u : light.state(p)) {
            for (int d = 0; d < 3; ++d)
                sum[d] += weight * u[d] / c;
            sum[4] += weight * u[3];
        }
    }
    double const volume = 1. / grains.size();
    for (std::size_t i = 0; i < grains.size(); ++i)
        for (auto const& u : grains.cell(i)) {
            for (int d = 0; d < 3; ++d) {
                sum[d] += volume * u.momentum[d];
                sum[4] += .5 * volume * u.momentum[d] * u.momentum[d] / u.rho;
            }
            sum[5] += volume * u.rho;
        }
    return sum;
}

void checkThreeMeshes(
    int gasWidth, int dustWidth, int lightWidth, bool regrid, std::size_t bins = 1, bool direct = false) {
    Gas gas(gasWidth, regrid ? 1 : 0, amr::LayoutMode::octree, 2);
    gas.initialize([=](auto const& x) {
        Gas::State u;
        bool const bump = regrid && x[0] > .125 && x[0] < .375 && x[1] > .375 && x[1] < .625 &&
            x[2] > .375 && x[2] < .625;
        u.setDensity(bump ? 1.25 : 1.);
        u.setMomentum({0, 0, 0});
        u.setEnergy(.01);
        u.setTau(Gas::State::entropyTracer(.01));
        return u;
    });
    amr::M1Mesh light(lightWidth, 0, amr::LayoutMode::patch, 2);
    light.initialize(
        [](amr::PointD<3>) { return RadiationState<double>({2.e-5, -1.e-5, 3.e-5, 2.e-4}); });
    auto const c = getCodeConstants();
    double const mu =
        std::sqrt(std::sqrt(1.e-4 / c.aR)) * c.kB / ((Gas::State::kGamma - 1) * c.amu * .01);
    amr::RadiationHydro m1(gas, light, mu, Opacities{5, 8, 3}, ratio);
    // Uniform velocity prevents a kinetic energy loss from finite-volume mixing.
    constexpr std::array sizes{dust::Grain{.01, 2.}, dust::Grain{.001, 2.}};
    dust::Mesh grains(dustWidth, bins);
    for (std::size_t i = 0; i < grains.size(); ++i)
        for (auto& u : grains.cell(i))
            u = {.25 / bins, {.01 / bins, -.005 / bins, .0025 / bins}};
    dust::Hydro coupled(gas, grains, std::span(sizes).first(bins));
    auto const before = totals(gas, grains, light, lightWidth);
    if (regrid)
        ASSERT_TRUE(gas.adapt(.1));
    if (direct) {
        std::array const q{dust::Optics{.8}, dust::Optics{.5, .1}};
        dust::RadiationHydro driver(gas, grains, std::span(sizes).first(bins), light,
            std::span(q).first(bins), mu, Opacities{5, 8, 3}, ratio);
        EXPECT_DOUBLE_EQ(driver.advance(0., .001), .001);
        EXPECT_GT(driver.lastRadiationCycles(), 0u);
    } else {
        EXPECT_DOUBLE_EQ(coupled.advanceWith(m1, 0., .001, amr::TimeStepping::synchronized), .001);
        EXPECT_GT(m1.lastRadiationCycles(), 0u);
    }
    EXPECT_LT(light.state(0)[0][3], 2.e-4);
    EXPECT_LT(grains(0, 0).momentum[0], .01 / bins);
    if (bins > 1)
        EXPECT_LT(grains(0, 1).momentum[0], grains(0, 0).momentum[0]);
    auto const after = totals(gas, grains, light, lightWidth);
    for (int f = 0; f < 6; ++f)
        EXPECT_NEAR(after[f], before[f], 3.e-13) << "field " << f;
}

TEST(DustRadiation, FineDustAndCoarseM1) {
    checkThreeMeshes(4, 8, 2, false);
}

TEST(DustRadiation, CoarseDustWithIndependentGasRegrid) {
    checkThreeMeshes(8, 2, 4, true);
}

TEST(DustRadiation, MultipleSizesShareTheIndependentDustMesh) {
    checkThreeMeshes(4, 8, 2, false, 2);
    checkThreeMeshes(8, 2, 4, true, 2);
}

TEST(DustRadiation, DirectPressureWithGasOpacityAndRegridding) {
    checkThreeMeshes(4, 8, 2, false, 2, true);
    checkThreeMeshes(8, 2, 4, true, 2, true);
}

using Light = RadiationState<double>;
constexpr auto patch = amr::LayoutMode::patch;
constexpr std::array sizes{dust::Grain{.125, 3.}, dust::Grain{.5, 3.}, dust::Grain{.25, 3.}};
constexpr std::array optics{dust::Optics{2., .5}, dust::Optics{0., 0., 1.}, dust::Optics{1., 1.}};

auto coldGas(std::array<double, 3> const &) {
    Gas::State u;
    u.setDensity(1.);
    u.setMomentum({0., 0., 0.});
    u.setEnergy(.001);
    u.setTau(Gas::State::entropyTracer(.001));
    return u;
}

void checkBudget(auto const &before, auto const &after) {
    for (int f = 0; f < 6; ++f)
        EXPECT_NEAR(after[f], before[f], 4.e-13) << "field " << f;
}

TEST(DustRadiation, OneDenominatorForAllSizesAndFineDustCells) {
    amr::M1Mesh light(2, 0, patch, 2);
    Light const initial({.06, -.03, .09, .25});
    light.initialize([&](auto) { return initial; });
    dust::Mesh mesh(4, sizes.size());
    for (std::size_t i = 0; i < mesh.size(); ++i) {
        mesh(i, 0) = i % 2 ? dust::State{.5, {}} : dust::State{};
        mesh(i, 1) = {.5, {.01, -.02, .03}};
        mesh(i, 2) = {.125, {.001, 0, 0}};
    }
    dust::Radiation source(mesh, sizes, light, optics, ratio);
    EXPECT_DOUBLE_EQ(source.pressure().opacity(0), 2.);
    EXPECT_DOUBLE_EQ(source.pressure().opacity(1), .5);
    EXPECT_DOUBLE_EQ(source.pressure().opacity(2), 0.);
    double const dt = .25;
    double const h = 1. / (1. + getCodeConstants().c * dt * .75 / ratio);
    source.exchange(dt);
    double work = 0;
    for (int d = 0; d < 3; ++d) {
        double const kick = h * initial[d] * dt;
        double const p = std::array{.01, -.02, .03}[d];
        EXPECT_DOUBLE_EQ(mesh(0, 0).momentum[d], 0.);
        EXPECT_NEAR(mesh(1, 0).momentum[d], kick, 2.e-17);
        EXPECT_NEAR(mesh(0, 1).momentum[d], p + .25 * kick, 2.e-17);
        EXPECT_NEAR(light.state(0)[0][d], h * initial[d], 2.e-17);
        work += kick * (.5 * p + .5625 * kick);
    }
    EXPECT_DOUBLE_EQ(mesh(1, 2).momentum[0], .001);
    EXPECT_NEAR(light.state(0)[0][3], initial[3] - work / ratio, 2.e-16);
}

TEST(DustRadiation, OppositeRaysShareOneMidpointAcrossPatches) {
    amr::M1Mesh light(4, 0, patch, 2);
    light.initialize([](auto x) { return Light({x[0] < 2 ? .125 : -.125, 0., 0., .5}); });
    dust::Mesh mesh(1);
    mesh[0] = {.5, {.03125, 0, 0}};
    dust::Radiation source(mesh, std::span(sizes).first(1), light, std::span(optics).first(1));
    source.exchange(1.);
    EXPECT_NEAR(mesh[0].momentum[0], .03125, 1.e-16);
    for (std::size_t p = 0; p < light.size(); ++p) {
        auto const &u = light.state(p)[0];
        EXPECT_NEAR(std::abs(u[0]), .0625, 2.e-17);
        EXPECT_NEAR(u[3], .5 - .0625 * u[0], 2.e-16);
    }
}

TEST(DustRadiation, NonnestedDustAndRadiationWithIndependentLightRegrid) {
    Gas gas(2, 0, patch, 2);
    gas.initialize(coldGas);
    amr::M1Mesh light(4, 1, amr::LayoutMode::octree, 2);
    light.initialize([](auto x) {
        return Light({.01 * (1 + x[0]), 0., 0., x == amr::PointD<3>{1, 1, 1} ? .5 : .125});
    });
    dust::Mesh mesh(6, sizes.size());
    for (std::size_t i = 0; i < mesh.size(); ++i)
        for (auto &u : mesh.cell(i)) u = {.125, {}};
    dust::Radiation source(mesh, sizes, light, optics, ratio);
    auto const before = totals(gas, mesh, light, 4);
    double const dt = .125;
    source.exchange(dt);
    // Dust cell [1/6, 2/6] receives equal volumes from two light cells.
    double const duration = dt / (1. + dt * getCodeConstants().c * .3125 / ratio);
    EXPECT_NEAR(mesh(mesh.index({1, 0, 0}), 0).momentum[0], .25 * .015 * duration, 1.e-18);
    checkBudget(before, totals(gas, mesh, light, 4));
    ASSERT_TRUE(light.adapt(.2));
    source.exchange(dt);
    checkBudget(before, totals(gas, mesh, light, 4));
}

TEST(DustRadiation, StiffEpsteinReceivesThePressureImpulseInTheSameStep) {
    Gas gas(4, 0, patch, 2);
    gas.initialize(coldGas);
    amr::M1Mesh light(2, 0, patch, 2);
    light.initialize([](auto) { return Light({.125, 0., 0., .25}); });
    std::array const small{dust::Grain{1.e-16, 3.}, dust::Grain{2.e-16, 3.}};
    std::array const weak{dust::Optics{4.e-16}, dust::Optics{4.e-16}};
    dust::Mesh mesh(8, small.size());
    for (std::size_t i = 0; i < mesh.size(); ++i)
        for (auto &u : mesh.cell(i)) u = {.25, {}};
    dust::RadiationHydro driver(gas, mesh, small, light, weak, 1., Opacities{}, ratio);
    auto const before = totals(gas, mesh, light, 2);
    driver.exchange(.25);
    double const h = .125 / (1. + .25 * getCodeConstants().c * .375 / ratio);
    double const v = .375 * .25 * h / 1.5;
    EXPECT_NEAR(gas.state(0)[0][0][0], v, 2.e-15);
    for (auto const &u : mesh.cell(0))
        EXPECT_NEAR(u.momentum[0] / u.rho, v, 2.e-15);
    checkBudget(before, totals(gas, mesh, light, 2));
}

TEST(DustRadiation, AcceptedLightSubstepsDriveGasAndDust) {
    Gas gas(2, 0, patch, 2);
    gas.initialize(coldGas);
    amr::M1Mesh light(8, 0, patch, 2);
    light.initialize([](auto) { return Light({.01, 0., 0., .1}); });
    dust::Mesh mesh(6, sizes.size());
    for (std::size_t i = 0; i < mesh.size(); ++i)
        for (auto &u : mesh.cell(i)) u = {.25, {}};
    dust::RadiationHydro driver(gas, mesh, sizes, light, optics, 1., Opacities{}, ratio);
    auto const before = totals(gas, mesh, light, 8);
    double const dt = driver.advance(0., .125);
    ASSERT_DOUBLE_EQ(dt, .125);
    ASSERT_EQ(driver.lastRadiationCycles(), 2u);
    double const rate = getCodeConstants().c * .625 / ratio;
    double const h = .01 / (1. + .1 * rate) / (1. + .025 * rate);
    EXPECT_NEAR(light.state(0)[0][0], h, 2.e-16);
    EXPECT_GT(mesh(0, 0).momentum[0], mesh(0, 1).momentum[0]);
    EXPECT_GT(mesh(0, 1).momentum[0], mesh(0, 2).momentum[0]);
    EXPECT_GT(gas.state(0)[0][0][0], 0.);
    checkBudget(before, totals(gas, mesh, light, 8));
}

TEST(DustRadiation, ThinAndThickLimits) {
    for (double dt : {1.e-20, 1.e308}) {
        dust::Mesh mesh(2);
        amr::M1Mesh light(2, 0, patch, 2);
        light.initialize([](auto) { return Light({.125, 0., 0., .25}); });
        for (std::size_t i = 0; i < mesh.size(); ++i) mesh[i] = {2., {}};
        dust::Radiation source(mesh, std::span(sizes).first(1), light, std::span(optics).first(1));
        source.exchange(dt);
        double const p = double(.5L * dt / (1.L + 4.L * dt * getCodeConstants().c));
        EXPECT_NEAR(mesh[0].momentum[0], p, 3.e-15 * p);
        EXPECT_NEAR(light.state(0)[0][3], .25 - .25 * p * p, 1.e-16);
        EXPECT_TRUE(light.state(0)[0].sanityCheck());
    }
}

TEST(DustRadiation, InvalidInputsAndCausalityVetoBeforePublication) {
    amr::M1Mesh light(4, 0, patch, 2);
    light.initialize([](auto) { return Light({.125, 0., 0., .25}); });
    dust::Mesh mesh(4, sizes.size());
    for (std::size_t i = 0; i < mesh.size(); ++i)
        for (auto &u : mesh.cell(i)) u = {.125, {}};
    auto invalid = optics;
    invalid[0].asymmetry = 1.01;
    EXPECT_THROW(dust::Radiation(mesh, sizes, light, invalid), std::invalid_argument);
    invalid[1].absorption = -1.;
    invalid[0] = optics[0];
    EXPECT_THROW(dust::Radiation(mesh, sizes, light, invalid), std::invalid_argument);
    EXPECT_THROW(dust::Radiation(mesh, sizes, light, std::span(optics).first(2)),
        std::invalid_argument);
    EXPECT_THROW(dust::Radiation(mesh, sizes, light, optics, .5), std::invalid_argument);
    dust::Radiation source(mesh, sizes, light, optics);
    source.exchange(0.);
    EXPECT_THROW(source.exchange(-1.), std::invalid_argument);
    auto &last = light.state(light.size() - 1).back();
    last = Light({10., 0., 0., 10.});
    EXPECT_THROW(source.exchange(1.), std::domain_error);
    EXPECT_DOUBLE_EQ(light.state(0)[0][0], .125);
    EXPECT_DOUBLE_EQ(mesh[0].momentum[0], 0.);
    EXPECT_DOUBLE_EQ(last[3], 10.);
    last = Light({.125, 0., 0., .25});
    source.exchange(.1);
    EXPECT_GT(mesh[0].momentum[0], 0.);
    EXPECT_LT(last[0], .125);
}

}    // namespace
