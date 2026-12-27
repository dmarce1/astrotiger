#include <array>
#include <cmath>
#include <cstddef>
#include <stdexcept>

#include <gtest/gtest.h>

#include "amr_radiation_hydro.hpp"
#include "amr_transfer.hpp"
#include "constants.hpp"
#include "radiation.hpp"

namespace {

using Gas = amr::Hydro3D;
using Light = RadiationState<double>;
using Point = amr::PointD<3>;
constexpr int order = Gas::order;
constexpr double gammaGas = Gas::State::kGamma;
constexpr Opacities opacity{5, 8, 3};

double mu() {
    auto const c = getCodeConstants();
    return std::sqrt(std::sqrt(1.e-4 / c.aR)) * c.kB / ((gammaGas - 1) * c.amu * 0.01);
}

Gas::State atRest(std::array<double, 3> const&) {
    Gas::State gas;
    gas.setDensity(1);
    gas.setMomentum({0, 0, 0});
    gas.setEnergy(.01);
    gas.setTau(gas.entropyTracer(.01));
    return gas;
}

Light uniform(Point) {
    return Light({0., 0., 0., 1.e-4});
}

auto totals(auto const& gas, amr::M1Mesh const& light, int width, double ratio) {
    auto result = gas.totals();
    for (size_t p = 0; p < light.size(); ++p) {
        double const h = 1. / (width << light.region(p).level);
        for (auto const& u : light.state(p)) {
            for (int d = 0; d < 3; ++d) {
                result[d] += ratio * h * h * h * u[d] / getCodeConstants().c;
            }
            result[4] += ratio * h * h * h * u[3];
        }
    }
    return result;
}

TEST(AmrRadiationHydro, SameMeanDifferentTemperatureProfile) {
    Gas gas(4, 0);
    gas.initialize(atRest);
    amr::M1Mesh light(4, 0);
    light.initialize(uniform);
    auto& energy = gas.state(0)[4];
    // The second cell has the same mean, but no slope. Only cell zero
    // has net cooling, from the convex emission law.
    energy[1][0] = .004;
    auto const before = cell_simd::load<double>(energy, 0);
    auto nodes = dgSynthesize<double, 3, order, kSolverQuadrature>(before);
    constexpr double dt = .02, ratio = 2;
    for (double& e : nodes) {
        auto rad = uniform({});
        std::array<double, 4> u{0, 0, 0, e};
        solveImplicitRadiation(rad, u, 1, mu(), opacity, gammaGas, dt, nullptr, ratio);
        e = u[3];
    }
    auto const expected = dgAnalyze<double, 3, order, kSolverQuadrature>(nodes);
    amr::RadiationHydro coupled(gas, light, mu(), opacity, ratio);
    coupled.exchange(dt);
    for (size_t m = 0; m < before.size(); ++m) {
        EXPECT_NEAR(energy[m][0], expected[m], 5.e-16);
    }
    EXPECT_LT(energy[0][0], energy[0][1] - 1.e-7);
    EXPECT_NEAR(light.state(0)[0][3], 1.e-4 + (before[0] - expected[0]) / ratio, 5.e-17);
    EXPECT_NEAR(light.state(0)[1][3], 1.e-4, 5.e-17);
}

TEST(AmrRadiationHydro, StrongCoolingRetainsHeatBelowRoundoffOfInitialEnergy) {
    Gas gas(2, 0, amr::LayoutMode::patch, 2);
    gas.initialize(atRest);
    amr::M1Mesh light(4, 0);
    light.initialize(uniform);
    double const molecularWeight = mu() * 1.e20;
    auto rad = uniform({});
    std::array<double, 4> u{0, 0, 0, .01};
    solveImplicitRadiation(rad, u, 1, molecularWeight, opacity, gammaGas, .01);
    ASSERT_GT(u[3], 0);
    ASSERT_EQ(.01 - u[3], .01);
    amr::RadiationHydro(gas, light, molecularWeight, opacity).exchange(.01);
    EXPECT_NEAR(gas.state(0)[4][0][0], u[3], 1.e-13 * u[3]);
    EXPECT_NEAR(light.state(0)[0][3], rad[3], 1.e-15);
}

// Compare each projection direction with the same exchange on a uniform
// fine reference. Nonuniform inputs distinguish a frozen donor from a
// coarse state inadvertently advanced once per touching fine cell.
TEST(AmrRadiationHydro, FineRadiationSeesProlongedGasAndReturnsModes) {
    Gas coarse(2, 0, amr::LayoutMode::patch, 2), fine(4, 0);
    coarse.initialize(atRest);
    fine.initialize(atRest);
    coarse.state(0)[4][1][0] = .003;
    auto const input = cell_simd::load<double>(coarse.state(0)[4], 0);
    for (int child = 0; child < 8; ++child) {
        auto const i = fine.region(0).box.flatten(amr::childPoint(Point{}, child));
        cell_simd::store(fine.state(0)[4], i, amr::prolong<3, order>(input, child));
    }
    auto const beam = [](Point x) { return Light({1.e-5, -2.e-5, 3.e-5, (1 + x[1]) * 1.e-4}); };
    amr::M1Mesh left(4, 0), right(4, 0);
    left.initialize(beam);
    right.initialize(beam);
    auto const start = totals(coarse, left, 4, 3);
    amr::RadiationHydro(coarse, left, mu(), opacity, 3).exchange(.01);
    amr::RadiationHydro(fine, right, mu(), opacity, 3).exchange(.01);
    auto const end = totals(coarse, left, 4, 3);
    for (int f = 0; f < 5; ++f) {
        EXPECT_NEAR(end[f], start[f], 2.e-15);
    }
    for (int f : {0, 1, 2, 4, 5}) {
        std::array<double, kModeSize<3, order>> expected{};
        for (int child = 0; child < 8; ++child) {
            auto const i = fine.region(0).box.flatten(amr::childPoint(Point{}, child));
            auto const term =
                amr::restrictChild<3, order>(cell_simd::load<double>(fine.state(0)[f], i), child);
            for (size_t m = 0; m < expected.size(); ++m) {
                expected[m] += term[m];
            }
        }
        for (size_t m = 0; m < expected.size(); ++m) {
            EXPECT_NEAR(coarse.state(0)[f][m][0], expected[m], 5.e-16);
        }
    }
    for (size_t i = 0; i < left.state(0).size(); ++i) {
        for (int f = 0; f < 4; ++f) {
            EXPECT_NEAR(left.state(0)[i][f], right.state(0)[i][f], 2.e-17);
        }
    }
}

TEST(AmrRadiationHydro, TwoLevelsOfFineGasAcrossOctreePatchesShareFrozenRadiation) {
    Gas gas(8, 0, amr::LayoutMode::octree, 2);
    gas.initialize(atRest);
    amr::M1Mesh light(2, 0, amr::LayoutMode::patch, 2);
    light.initialize(uniform);
    double expected = 0;
    for (size_t p = 0; p < gas.size(); ++p) {
        auto const& box = gas.region(p).box;
        double const heat = .01 + .001 * box.lowerBound(0);
        gas.state(p)[4][0] = heat;
        if (box.lowerBound(0) < 4 && box.lowerBound(1) < 4 && box.lowerBound(2) < 4) {
            std::array<double, 4> u{0, 0, 0, heat};
            auto rad = uniform({});
            solveImplicitRadiation(rad, u, 1, mu(), opacity, gammaGas, .01);
            expected += rad[3] / 8;
        }
    }
    auto const start = totals(gas, light, 2, 1);
    amr::RadiationHydro(gas, light, mu(), opacity).exchange(.01);
    EXPECT_NEAR(light.state(0)[0][3], expected, 1.e-16);
    EXPECT_NEAR(totals(gas, light, 2, 1)[4], start[4], 5.e-16);
}

TEST(AmrRadiationHydro, IndependentRegridsAndSubcyclingConserveReducedSpeedTotals) {
    amr::AderHydro3D gas(8, 1, amr::LayoutMode::octree, 2);
    gas.initialize([](auto const& x) {
        auto u = atRest(x);
        if (x[0] > .125 && x[0] < .375 && x[1] > .375 && x[1] < .625 && x[2] > .375 &&
            x[2] < .625) {
            u.setDensity(1.25);
        }
        return u;
    });
    amr::M1Mesh light(8, 1, amr::LayoutMode::octree, 2);
    light.initialize(
        [](Point x) { return Light({1.e-5, 2.e-5, 3.e-5, x == Point{6, 4, 4} ? 2.e-4 : 1.e-4}); });
    amr::RadiationHydro coupled(gas, light, mu(), opacity, 2);
    auto const start = totals(gas, light, 8, 2);
    ASSERT_TRUE(gas.adapt(.1));
    ASSERT_TRUE(light.adapt(.1));
    // Check both directions on this very same mesh pair. A level-zero
    // patch covers a base cell only where that side is still coarse.
    auto coarse = [](auto const& mesh, Point x) {
        for (auto const& patch : mesh.layout()) {
            if (patch.level == 0 && patch.box.contains(x)) {
                return true;
            }
        }
        return false;
    };
    EXPECT_FALSE(coarse(gas, {2, 4, 4}));
    EXPECT_TRUE(coarse(light, {2, 4, 4}));
    EXPECT_TRUE(coarse(gas, {6, 4, 4}));
    EXPECT_FALSE(coarse(light, {6, 4, 4}));
    double time = coupled.advance(0, .001, amr::TimeStepping::subcycle);
    ASSERT_TRUE(light.adapt(10));
    time += coupled.advance(time, .002);
    EXPECT_DOUBLE_EQ(time, .002);
    auto const end = totals(gas, light, 8, 2);
    for (int f = 0; f < 5; ++f) {
        EXPECT_NEAR(end[f], start[f], 3.e-13);
    }
}

TEST(AmrRadiationHydro, RadiationUsesUnitBoxAndAcceptedHydroInterval) {
    Gas gas(2, 0, amr::LayoutMode::patch, 2);
    gas.initialize([](auto const& x) {
        auto u = atRest(x);
        u.setEnergy(1.e-6);
        u.setTau(u.entropyTracer(1.e-6));
        return u;
    });
    amr::M1Mesh light(4, 0);
    light.initialize(uniform);
    amr::RadiationHydro coupled(gas, light, mu(), Opacities{});
    EXPECT_DOUBLE_EQ(coupled.advance(0, .1), .1);
    EXPECT_EQ(coupled.lastRadiationCycles(), 2u);
}

TEST(AmrRadiationHydro, RejectsNonDyadicWidthsAndKeepsTransparentGasUnchanged) {
    Gas gas(4, 0);
    gas.initialize(atRest);
    amr::M1Mesh other(6, 0, amr::LayoutMode::patch, 2);
    other.initialize(uniform);
    EXPECT_THROW(amr::RadiationHydro(gas, other, mu(), opacity), std::invalid_argument);
    amr::M1Mesh light(4, 0);
    light.initialize(uniform);
    auto const before = gas.totals();
    auto const oldLight = light.state(0);
    amr::RadiationHydro(gas, light, mu(), Opacities{}).exchange(1);
    EXPECT_EQ(gas.totals(), before);
    EXPECT_EQ(light.state(0), oldLight);
}

TEST(AmrRadiationHydro, FailedExchangeLeavesBothMeshesUntouched) {
    Gas gas(4, 0);
    gas.initialize(atRest);
    amr::M1Mesh light(4, 0);
    light.initialize([](Point) { return Light({1.e-5, 0., 0., 2.e-4}); });
    auto const initial = gas.state(0);
    light.state(0).back()[3] = -1;
    auto const radiation = light.state(0);
    amr::RadiationHydro coupled(gas, light, mu(), opacity);
    EXPECT_ANY_THROW(coupled.exchange(.01));
    EXPECT_EQ(light.state(0), radiation);
    for (int f = 0; f < 6; ++f) {
        for (size_t m = 0; m < initial[f].size(); ++m) {
            for (size_t i = 0; i < initial[f][m].size(); ++i) {
                EXPECT_EQ(initial[f][m][i], gas.state(0)[f][m][i]);
            }
        }
    }
}

}    // namespace
