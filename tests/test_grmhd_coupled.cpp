#include <algorithm>
#include <cmath>
#include <numbers>
#include <stdexcept>

#include <gtest/gtest.h>

#include "grmhd_coupled.hpp"
#include "grmhd_wave.hpp"

namespace {

namespace gr = fo_ccz4;
using namespace grmhd;

TEST(Grmhd, ExtremeFoMagneticTraceAndTension) {
    // In units of 2^1023, B^2=2, E=5/4, S=11/8.
    constexpr double unit = 0x1p1023;
    double const pi = std::numbers::pi;
    auto g = gr::minkowski();
    g[gr::logAlpha] = std::log(1. / 32);
    auto const u = fromPrimitive(g, {unit / 8, {}, unit / 8, {0x1p512, 0, 0}, 0}, 2.);
    gr::State rate{};
    addMatter(rate, Point(g, u, 2.), {});
    EXPECT_NEAR(rate[gr::K] / unit, -19 * pi / 64, 1.e-13);
    EXPECT_NEAR(rate[gr::theta] / unit, -5 * pi / 16, 1.e-13);
    EXPECT_NEAR(rate[gr::at(0, 0)] / unit, pi / 3, 1.e-13);
    EXPECT_NEAR(rate[gr::at(1, 1)] / unit, -pi / 6, 1.e-13);
    EXPECT_NEAR(rate[gr::at(2, 2)] / unit, -pi / 6, 1.e-13);
}

TEST(Grmhd, ExtremeMagneticStressContraction) {
    constexpr double unit = 0x1p1023;
    auto g = gr::minkowski();
    g[gr::D(0, 0, 0)] = 0.25;
    // B^2 exceeds double, but the parallel stress p - B^2/2 fits.
    Primitive const v{0.125 * unit, {}, 0.125 * unit, {1.125 * 0x1p512, 0, 0}, 0};
    auto const u = fromPrimitive(g, v, 2.);
    auto const rate = sources(g, Point(g, u, 2.), 0.);
    EXPECT_NEAR(rate[0] / unit, 0.25 * (0.125 - 1.125 * 1.125), 1.e-13);
    EXPECT_EQ(rate[tau], 0.);
}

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

TEST(Grmhd, ThreeDimensionalInductionPreservesSolenoidalField) {
    Parameters const p{.fixedMetric = true};
    Dg<3, 2> grid(3, p);
    auto const g = gr::minkowski();
    grid.initialize([&](auto const &x) {
        // Rotate the wave onto z so the normal field is the last component.
        auto const v = alfvenWave(x[2], 0, p.gamma);
        Primitive const rotated{v.rho, {v.velocity[1], v.velocity[2], 0}, v.pressure,
            {v.magnetic[1], v.magnetic[2], 1}, 0};
        return State{g, fromPrimitive(g, rotated, p.gamma)};
    });
    grid.step(grid.stableStep(0.2));
    double change = 0;
    grid.forEachNodeWithGradient<gr::State{}.size() + magnetic>(
        [&](auto const &x, State const &u, double w, auto const &, double div) {
            change += w * std::abs(u.fluid[magnetic] - alfvenWave(x[2], 0, p.gamma).magnetic[1]);
            EXPECT_NEAR(div, 0, 1e-12);
            EXPECT_NEAR(u.fluid[cleaning], 0, 1e-12);
        });
    EXPECT_GT(change, 1e-4);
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

struct Residual {
    double einstein, magnetic;
};

Residual waveResidual(int cells) {
    Parameters const p{};
    Dg<1, 3> grid(cells, p);
    grid.initialize([&](auto const &x) { return expandingGas(x[0], p.gamma, true); });
    double mass0 = 0, mass1 = 0, norm = 0, divNorm = 0, peak = 0;
    grid.forEachNode([&](auto const &, State const &u, double w) { mass0 += w * u.fluid[mass]; });
    for (double time = 0; time < 0.25;) {
        double const dt = std::min(grid.stableStep(0.4), 0.25 - time);
        grid.step(dt);
        time += dt;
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
            divNorm += w * (div / gas.volume) * (div / gas.volume);
        });
    EXPECT_NEAR(mass1 / mass0, 1, 2e-14);
    EXPECT_GT(peak, 1e-4);
    return {std::sqrt(norm), std::sqrt(divNorm)};
}

TEST(Grmhd, MagnetizedWaveConservesMassAndConverges) {
    // With variable lapse the flux derivative of alpha B and the source
    // B d(alpha) cancel only up to truncation error in the cleaning equation.
    auto const coarse = waveResidual(16), fine = waveResidual(32);
    EXPECT_LT(fine.einstein, 0.4 * coarse.einstein);
    EXPECT_LT(fine.magnetic, 0.6 * coarse.magnetic);
    EXPECT_LT(fine.magnetic, 1e-7);
}

} // namespace
