#include <algorithm>
#include <cmath>
#include <numbers>
#include <stdexcept>

#include <gtest/gtest.h>

#include "grmhd_coupled.hpp"

namespace {

namespace gr = fo_ccz4;
using namespace grmhd;

TEST(Grmhd, CleaningSourcesUseLapseShiftAndPhysicalMetricDerivatives) {
    // gamma=4 I, alpha=3/4. The nonzero conformal derivative has zero trace.
    auto g = gr::minkowski();
    g[gr::logAlpha] = std::log(0.75);
    g[gr::logPhi] = std::log(0.5);
    g[gr::A] = 0.3;
    g[gr::P + 1] = 0.2;
    g[gr::D(0, 0, 2)] = -0.4;
    g[gr::B(2, 1)] = 0.5;
    g[gr::K] = -0.2;
    double const gamma = 1.4;
    auto const u = fromPrimitive(g, {1, {}, 1, {0.5, 0, 0.25}, 0.125}, gamma);
    Point const gas(g, u, gamma);
    auto const rate = sources(g, gas, 2);
    EXPECT_NEAR(rate[magnetic], 6 * 0.125 * 0.25 * 0.3, 1e-14);
    EXPECT_NEAR(rate[magnetic + 1], -8 * 0.25 * 0.5 - 6 * 0.125 * 0.25 * 0.2, 1e-14);
    EXPECT_NEAR(rate[magnetic + 2], 6 * 0.125 * 0.25 * 0.8, 1e-14);
    EXPECT_NEAR(rate[cleaning], 6 * (0.5 * 0.3 - 1.8 * 0.125), 1e-14);
    Parameters p;
    p.damping = -1;
    EXPECT_THROW(p.validate(), std::invalid_argument);
}

TEST(Grmhd, UniformFieldDrivesAnisotropicExpansion) {
    Parameters const p{};
    Dg<1, 4> grid(2, p);
    auto const initial = expandingGas(0, p.gamma, false);
    grid.initialize([&](auto const &) { return initial; });
    for (int i = 0; i < 16; ++i) {
        grid.step(0.005);
    }
    grid.forEachNodeWithGradient([&](auto const &, State const &u, double, auto const &dg) {
        Point const gas(u.geometry, u.fluid, p.gamma);
        EXPECT_NEAR(constraints(u.geometry, dg, gas).hamiltonian, 0, 1e-10);
        EXPECT_GT(u.geometry[gr::at(0, 1)], 1e-4);
        EXPECT_LT(u.geometry[gr::metric(0, 1)], -1e-5);
        EXPECT_LT(gas.primitive.magnetic[0], initial.fluid[magnetic]);
        EXPECT_NEAR(u.fluid[magnetic], initial.fluid[magnetic], 1e-14);
        EXPECT_NEAR(u.fluid[magnetic + 1], initial.fluid[magnetic + 1], 1e-14);
        EXPECT_NEAR(u.fluid[mass], initial.fluid[mass], 1e-16);
    });
}

double waveResidual(int cells) {
    Parameters const p{};
    Dg<1, 3> grid(cells, p);
    grid.initialize([&](auto const &x) { return expandingGas(x[0], p.gamma, true); });
    double mass0 = 0, mass1 = 0, norm = 0, peak = 0;
    grid.forEachNode([&](auto const &, State const &u, double w) { mass0 += w * u.fluid[mass]; });
    for (int n = 0; n < 2 * cells; ++n) {
        grid.step(0.05 / cells);
    }
    grid.forEachNodeWithGradient<gr::State{}.size() + magnetic>(
        [&](auto const &, State const &u, double w, auto const &dg, double div) {
            Point const gas(u.geometry, u.fluid, p.gamma);
            auto const c = constraints(u.geometry, dg, gas);
            mass1 += w * u.fluid[mass];
            norm += w * c.hamiltonian * c.hamiltonian;
            for (double m : c.momentum) {
                norm += w * m * m;
            }
            peak = std::max(peak, std::abs(gas.primitive.velocity[1]));
            EXPECT_NEAR(div, 0, 1e-12);
            EXPECT_NEAR(u.fluid[cleaning], 0, 1e-14);
        });
    EXPECT_NEAR(mass1 / mass0, 1, 2e-14);
    EXPECT_GT(peak, 1e-4);
    return std::sqrt(norm);
}

TEST(Grmhd, MagnetizedWaveConservesMassAndConverges) {
    double const coarse = waveResidual(8), fine = waveResidual(16);
    EXPECT_LT(fine, 0.45 * coarse);
}

} // namespace
