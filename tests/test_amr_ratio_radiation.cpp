// Exercise spatial and temporal AMR ratios independently of the reduced speed of light.
#include <array>
#include <cmath>
#include <cstddef>
#include <stdexcept>
#include <utility>
#include <vector>

#include <gtest/gtest.h>

#include "amr_radiation_hydro.hpp"
#include "constants.hpp"
#include "options.hpp"

namespace {

using amr::LayoutMode;
using amr::TimeStepping;
using Slab = RadiationState<double, 1>;
using Light = RadiationState<double, 3>;
using Gas = amr::Hydro3D;

struct RatioScope {
    explicit RatioScope(int r)
      : ratio(std::exchange(globalOptions.amr.ratio, r))
      , parallel(std::exchange(globalOptions.amr.parallel, false)) {}
    ~RatioScope() {
        globalOptions.amr.parallel = parallel;
        globalOptions.amr.ratio = ratio;
    }
    int ratio;
    bool parallel;
};

TEST(AmrRatioRadiation, TwoLevelClocksAndRollback) {
    constexpr int width = 64;
    constexpr double lightRatio = 1.25;
    for (int r : {2, 3, 4}) {
        SCOPED_TRACE(r);
        RatioScope const scope(r);
        int const widest = 32768 / (r * r) / 2 * 2;
        EXPECT_NO_THROW(amr::M1Mesh(widest, 2, LayoutMode::patch, 2));
        EXPECT_THROW(amr::M1Mesh(widest + 2, 2, LayoutMode::patch, 2), std::invalid_argument);
        for (auto mode : {LayoutMode::patch, LayoutMode::octree}) {
            amr::Radiation<Slab, 1> mesh(width, 2, mode, 2);
            mesh.initialize([](auto const &x) {
                double const e = x[0] < width / 2 ? 1. : .5;
                return Slab({.25 * e, e});
            });
            ASSERT_TRUE(mesh.adapt(.1));
            ASSERT_TRUE(mesh.adapt(.1));
            std::array<std::size_t, 3> cells{};
            std::vector<std::vector<Slab>> initial;
            for (std::size_t p = 0; p < mesh.size(); ++p) {
                cells[mesh.region(p).level] += mesh.state(p).size();
                initial.push_back(mesh.state(p));
            }
            for (auto n : cells) ASSERT_GT(n, 0u);
            auto const updates = cells[0] + r * cells[1] + r * r * cells[2];
            // Reject the final tick after both finer levels have committed.
            auto remaining = updates;
            EXPECT_THROW(mesh.advance(1., TimeStepping::subcycle, 0., lightRatio, true,
                [&](Slab const &) {
                    if (--remaining == 0) throw std::runtime_error("Reject final tick");
                }), std::runtime_error);
            ASSERT_EQ(remaining, 0u);
            for (std::size_t p = 0; p < mesh.size(); ++p) EXPECT_EQ(mesh.state(p), initial[p]);
            auto const check = [](Slab const &u) { EXPECT_TRUE(u.sanityCheck()); };
            double const dt = .4 * lightRatio / width;
            EXPECT_DOUBLE_EQ(mesh.advance(1., TimeStepping::subcycle, 0., lightRatio, true, check), dt);
            EXPECT_EQ(mesh.lastFineSteps(), r * r);
            EXPECT_EQ(mesh.lastCellUpdates(), updates);
            EXPECT_NEAR(mesh.advance(1., TimeStepping::synchronized, 0., lightRatio, true, check),
                dt / (r * r), 1.e-16);
            EXPECT_EQ(mesh.lastFineSteps(), 1);
            EXPECT_EQ(mesh.lastCellUpdates(), cells[0] + cells[1] + cells[2]);
            ASSERT_TRUE(mesh.adapt(4.));
            std::array<double, 2> sum{};
            for (std::size_t p = 0; p < mesh.size(); ++p) {
                ASSERT_EQ(mesh.region(p).level, 0);
                for (auto const &u : mesh.state(p)) {
                    for (int f = 0; f < 2; ++f) sum[f] += u[f] / width;
                }
            }
            EXPECT_NEAR(sum[0], .1875, 2.e-14);
            EXPECT_NEAR(sum[1], .75, 2.e-14);
        }
    }
}

TEST(AmrRatioRadiation, CubeSubfacesConserveAllMoments) {
    constexpr int width = 8;
    for (int r : {2, 3, 4}) {
        SCOPED_TRACE(r);
        RatioScope const scope(r);
        for (auto method : {TimeStepping::synchronized, TimeStepping::subcycle}) {
            amr::M1Mesh mesh(width, 1, LayoutMode::octree, 2);
            // A weak background gradient makes the net flux across the
            // refined patch nonzero, without tagging the entire cube.
            mesh.initialize([](auto const &x) {
                double const e = x == amr::PointD<3>{0, 3, 4} ? 1.5 :
                    .5 + .001 * (x[0] + 2 * x[1] + x[2]);
                return Light({.1 * e, -.15 * e, .2 * e, e});
            });
            auto const totals = [&] {
                std::array<long double, 4> sum{};
                for (std::size_t p = 0; p < mesh.size(); ++p) {
                    auto const weight = mesh.region(p).level ? 1.L / (r * r * r) : 1.L;
                    for (auto const &u : mesh.state(p)) {
                        for (int f = 0; f < 4; ++f) sum[f] += u[f] * weight;
                    }
                }
                return sum;
            };
            auto const initial = totals();
            auto const verify = [&] {
                auto const current = totals();
                for (int f = 0; f < 4; ++f) EXPECT_NEAR(current[f], initial[f], 2.e-11);
            };
            ASSERT_TRUE(mesh.adapt(.1));
            verify();
            std::array<std::size_t, 2> cells{};
            for (std::size_t p = 0; p < mesh.size(); ++p)
                cells[mesh.region(p).level] += mesh.state(p).size();
            ASSERT_GT(cells[0], 0u);
            ASSERT_GT(cells[1], 0u);
            int const ticks = method == TimeStepping::subcycle ? r : 1;
            double const dt = mesh.advance(1., method, 0., 1., false,
                [](Light const &u) { EXPECT_TRUE(u.sanityCheck()); });
            EXPECT_NEAR(dt, (.8 / 3) * 2 * ticks / (width * r), 1.e-15);
            EXPECT_EQ(mesh.lastFineSteps(), ticks);
            EXPECT_EQ(mesh.lastCellUpdates(), cells[0] + ticks * cells[1]);
            verify();
            ASSERT_TRUE(mesh.adapt(4.));
            for (std::size_t p = 0; p < mesh.size(); ++p) {
                ASSERT_EQ(mesh.region(p).level, 0);
            }
            verify();
        }
    }
}

TEST(AmrRatioRadiation, IndependentGasAndLightMeshes) {
    auto const c = getCodeConstants();
    double const mu = std::sqrt(std::sqrt(1.e-4 / c.aR)) * c.kB /
        ((Gas::State::kGamma - 1) * c.amu * .01);
    constexpr double lightRatio = 2.5;
    for (int r : {2, 3, 4}) {
        SCOPED_TRACE(r);
        RatioScope const scope(r);
        // A mesh spacing that is not a power of r cannot use this common tree.
        Gas gasBase(2, 0, LayoutMode::patch, 2);
        amr::M1Mesh incompatible(r == 2 ? 6 : 4, 0, LayoutMode::patch, 2);
        incompatible.initialize([](auto const &) { return Light({0., 0., 0., 1.e-4}); });
        EXPECT_THROW(amr::RadiationHydro(gasBase, incompatible, mu, Opacities{}),
            std::invalid_argument);
        for (bool finerGas : {false, true}) {
            int const width = finerGas ? 2 : 2 * r;
            Gas gas(finerGas ? 2 * r : 2, 0, LayoutMode::patch, 2);
            gas.initialize([](auto const &x) {
                Gas::State u;
                u.setDensity(1);
                u.setMomentum({0., 0., 0.});
                u.setEnergy(.009 + .002 * x[0]);
                u.setTau(u.entropyTracer(u.getEnergy()));
                return u;
            });
            amr::M1Mesh light(width, 0, LayoutMode::patch, 2);
            light.initialize([](auto const &x) {
                return Light({1.e-5, -2.e-5, 3.e-5, 2.e-4 + 1.e-5 * x[2]});
            });
            auto const totals = [&] {
                auto sum = gas.totals();
                std::array<long double, 4> moments{};
                for (std::size_t p = 0; p < light.size(); ++p) {
                    for (auto const &u : light.state(p)) {
                        for (int f = 0; f < 4; ++f) moments[f] += u[f];
                    }
                }
                double const volume = 1. / (width * width * width);
                for (int f = 0; f < 4; ++f) {
                    sum[f == 3 ? 4 : f] += lightRatio * volume * moments[f] / (f == 3 ? 1. : c.c);
                }
                return sum;
            };
            auto const start = totals();
            double const initial = light.state(0)[0][3];
            amr::RadiationHydro(gas, light, mu, Opacities{5, 8, 3}, lightRatio).exchange(.01);
            EXPECT_NE(light.state(0)[0][3], initial);
            auto const end = totals();
            for (int f = 0; f < 5; ++f) EXPECT_NEAR(end[f], start[f], 1.e-13);
        }
    }
}

}    // namespace
