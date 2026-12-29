#include <array>
#include <cmath>
#include <cstddef>
#include <span>

#include <gtest/gtest.h>

#include "amr_radiation_hydro.hpp"
#include "amr_ratio.hpp"
#include "constants.hpp"
#include "dust.hpp"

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
    int gasWidth, int dustWidth, int lightWidth, bool regrid, std::size_t bins = 1) {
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
    double const dt = coupled.advanceWith(m1, 0., .001, amr::TimeStepping::synchronized);
    EXPECT_DOUBLE_EQ(dt, .001);
    EXPECT_GT(m1.lastRadiationCycles(), 0u);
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

}    // namespace
