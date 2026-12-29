#include <algorithm>
#include <array>
#include <cmath>
#include <numbers>
#include <stdexcept>

#include <gtest/gtest.h>

#include "fo_ccz4_wave.hpp"
#include "valencia_coupled.hpp"

namespace {

using namespace valencia;
using std::numbers::pi;
namespace gr = fo_ccz4;

TEST(Valencia, SourcesAndMatterTermsUsePhysicalProjections) {
    // gamma_ij=4 delta_ij, sqrt(gamma)=8, W=5/4, S_x=75/8.
    auto g = gr::minkowski();
    g[gr::logPhi] = std::log(0.5);
    g[gr::logAlpha] = std::log(0.75);
    g[gr::A] = 0.4;
    g[gr::B(1, 0)] = 0.2;
    g[gr::D(2, 0, 0)] = 0.5;
    g[gr::D(2, 1, 1)] = -0.5;
    g[gr::P + 1] = -0.1;
    g[gr::K] = -0.6;
    g[gr::at(0, 0)] = 0.4;
    g[gr::at(1, 1)] = -0.4;
    constexpr double gamma = 4.0 / 3;
    auto const u = fromPrimitive(g, {1, {0.3, 0, 0}, 1}, gamma);
    Point const gas(g, u, gamma);
    constexpr double energy = 6.8125, kinetic = 2.8125, trace = kinetic + 3;
    auto const rate = sources(g, gas);
    EXPECT_EQ(rate[mass], 0);
    EXPECT_NEAR(rate[0], -6 * 0.4 * energy, 1e-12);
    EXPECT_NEAR(rate[1], 75 * 0.2 + 6 * 0.1 * trace, 1e-12);
    EXPECT_NEAR(rate[2], 6 * 0.5 * kinetic, 1e-12);
    EXPECT_NEAR(rate[tau], 6 * (0.4 * kinetic - 0.2 * trace - 0.4 * 2.34375), 1e-12);

    gr::Parameters p;
    p.e = 1.25;
    for (bool frozen : {true, false}) {
        p.frozenShift = frozen;
        gr::State r{};
        addMatter(r, gas, p);
        EXPECT_NEAR(r[gr::at(0, 0)], -4 * pi * kinetic, 1e-12);
        EXPECT_NEAR(r[gr::at(2, 2)], 2 * pi * kinetic, 1e-12);
        EXPECT_NEAR(r[gr::K], 3 * pi * (trace - 3 * energy), 1e-12);
        EXPECT_NEAR(r[gr::theta], -6 * pi * p.e * p.e * energy, 1e-12);
        EXPECT_NEAR(r[gr::gammaHat], -12 * pi * 9.375, 1e-12);
        EXPECT_EQ(r[gr::driver], frozen ? 0 : r[gr::gammaHat]);
    }
    auto const vacuum = gr::constraints(g, {});
    auto const matter = constraints(g, {}, gas);
    EXPECT_NEAR(matter.hamiltonian - vacuum.hamiltonian, -16 * pi * energy, 1e-12);
    EXPECT_NEAR(matter.momentum[0] - vacuum.momentum[0], -8 * pi * 9.375, 1e-12);
}

TEST(Valencia, ExtremeFoHotRestGas) {
    // Gamma=2 gives E=rho+p. Both 3p and 3E overflow, but their
    // difference in the K equation is exactly -3 rho.
    constexpr double unit = 0x1p1023;
    auto g = gr::minkowski();
    g[gr::logAlpha] = std::log(1. / 32);
    auto const u = fromPrimitive(g, {0.125 * unit, {}, unit}, 2.);
    Point const gas(g, u, 2.);
    gr::State rate{};
    addMatter(rate, gas, {});
    EXPECT_NEAR(rate[gr::K] / unit, -3 * pi / 64, 1.e-14);
    EXPECT_NEAR(rate[gr::theta] / unit, -9 * pi / 32, 1.e-14);
    EXPECT_EQ(rate[gr::at(0, 0)], 0.);
}

TEST(Valencia, ExtremeFoConformalMomentum) {
    // Physical speed 1/2 with phi^2=4. S^x=3/4, S_x=3/16 in units
    // of 2^1023, so the connection numerator alone is out of range.
    constexpr double unit = 0x1p1023;
    auto g = gr::minkowski();
    g[gr::logAlpha] = std::log(1. / 16);
    g[gr::logPhi] = std::log(2.);
    auto const u = fromPrimitive(g, {0.1875 * unit, {1, 0, 0}, 0.1875 * unit}, 2.);
    Point const gas(g, u, 2.);
    for (bool frozen : {true, false}) {
        gr::State rate{};
        rate[gr::driver] = unit;
        addMatter(rate, gas, {.frozenShift = frozen});
        EXPECT_NEAR(rate[gr::gammaHat] / unit, -3 * pi / 16, 1.e-13);
        EXPECT_NEAR(rate[gr::driver] / unit, frozen ? 1. : 1 - 3 * pi / 16, 1.e-13);
        EXPECT_NEAR(rate[gr::K] / unit, -15 * pi / 64, 1.e-13);
        EXPECT_NEAR(rate[gr::at(0, 0)] / unit, -pi / 16, 1.e-13);
    }
}

TEST(Valencia, ExtremeFoConstraintCancellation) {
    // Flat geometry with K=2^513. H_vac and 16 pi E individually
    // exceed double. S_x=45/512 also overflows after multiplying by 8 pi.
    constexpr double unit = 0x1p1023;
    auto g = gr::minkowski();
    g[gr::K] = 0x1p513;
    gr::Gradient dg{};
    dg[0][gr::K] = -0.75 * unit;
    auto const u = fromPrimitive(g, {73. / 2048 * unit, {0.75, 0, 0}, unit / 128}, 2.);
    auto const r = constraints(g, dg, Point(g, u, 2.));
    EXPECT_NEAR(r.hamiltonian / unit, 16. / 3 - 7 * pi / 4, 1.e-13);
    EXPECT_NEAR(r.momentum[0] / unit, 0.5 - 45 * pi / 64, 1.e-13);
    EXPECT_EQ(r.momentum[1], 0.);
    EXPECT_EQ(r.momentum[2], 0.);
}

TEST(Valencia, ExtremeFoVacuumConstraints) {
    auto g = gr::minkowski();
    g[gr::K] = 0x1p512;
    gr::Gradient dg{};
    dg[1][gr::K] = -1.5 * 0x1p1023;
    auto const r = gr::constraints(g, dg);
    EXPECT_DOUBLE_EQ(r.hamiltonian / 0x1p1023, 4. / 3);
    EXPECT_DOUBLE_EQ(r.momentum[1], 0x1p1023);
}

TEST(Valencia, EmptyFluidReproducesVacuumGaugeWave) {
    gr::Dg<1, 3> vacuum(4);
    Dg<1, 3> coupled(4);
    vacuum.initialize([](auto const &x) { return gr::gaugeWave(x, 0); });
    coupled.initialize([](auto const &x) { return State{gr::gaugeWave(x, 0), {}}; });
    double const dt = vacuum.stableStep(0.4);
    EXPECT_EQ(dt, coupled.stableStep(0.4));
    vacuum.step(dt);
    coupled.step(dt);
    std::array<gr::State, 12> reference;
    int i = 0;
    vacuum.forEachNode([&](auto const &, auto const &g, double) { reference[i++] = g; });
    i = 0;
    coupled.forEachNode([&](auto const &, State const &u, double) {
        EXPECT_EQ(u.fluid, Conserved{});
        EXPECT_EQ(u.geometry, reference[i++]);
    });
}

TEST(Valencia, HomogeneousExpansionMatchesFriedmannInHarmonicTime) {
    // Gamma=2 gives an analytic flat FLRW solution. For lapse=a^3,
    // x=a^(-3/2) satisfies x'=-sqrt(6 pi (rho0 + p0 x^2)).
    Parameters const p{.gamma = 2};
    Dg<1, 4> grid(4, p);
    grid.initialize([](auto const &) { return expandingGas(0, 2, false); });
    constexpr double t = 0.5, dt = t / 64;
    for (int step = 0; step < 64; ++step) {
        grid.step(dt);
    }
    double const p0 = 0.25 * 0.6 * 0.6 / (24 * pi), rho0 = 3 * p0;
    double const z = t * std::sqrt(6 * pi * p0);
    double const x = std::cosh(z) - 2 * std::sinh(z);
    double const rho = rho0 * x * x, pressure = p0 * std::pow(x, 4);
    grid.forEachNodeWithGradient([&](auto const &, State const &u, double, auto const &dg) {
        auto const &g = u.geometry;
        Point const gas(g, u.fluid, p.gamma);
        EXPECT_NEAR(gas.lapse, 1 / (x * x), 1e-10);
        EXPECT_NEAR(gas.volume, gas.lapse, 1e-10);
        EXPECT_NEAR(g[gr::K], -std::sqrt(24 * pi * (rho + pressure)), 1e-10);
        EXPECT_NEAR(g[gr::theta], 0, 1e-10);
        EXPECT_NEAR(gas.primitive.rho, rho, 1e-12);
        EXPECT_NEAR(gas.primitive.pressure, pressure, 1e-12);
        EXPECT_NEAR(u.fluid[mass], rho0, 1e-16);
        EXPECT_NEAR(constraints(g, dg, gas).hamiltonian, 0, 1e-10);
    });
}

double waveResidual(int cells) {
    Parameters const p{};
    Dg<1, 3> grid(cells, p);
    grid.initialize([&](auto const &x) { return expandingGas(x[0], p.gamma, true); });
    double initial = 0, final = 0, norm = 0, peak = 0;
    grid.forEachNode([&](auto const &, State const &u, double w) { initial += w * u.fluid[mass]; });
    for (int n = 0; n < 2 * cells; ++n) {
        grid.step(0.05 / cells);
    }
    grid.forEachNodeWithGradient([&](auto const &, State const &u, double w, auto const &dg) {
        Point const gas(u.geometry, u.fluid, p.gamma);
        auto const c = constraints(u.geometry, dg, gas);
        final += w * u.fluid[mass];
        norm += w * (c.hamiltonian * c.hamiltonian + c.momentum[0] * c.momentum[0]);
        peak = std::max(peak, std::abs(gas.primitive.velocity[0]));
    });
    EXPECT_NEAR(final / initial, 1, 2e-14);
    EXPECT_GT(peak, 0.001);
    return std::sqrt(norm);
}

TEST(Valencia, PerturbedExpansionConservesMassAndConverges) {
    double const coarse = waveResidual(8), fine = waveResidual(16);
    EXPECT_LT(fine, 0.45 * coarse);
}

TEST(Valencia, FiniteVolumeDiagnosticsDifferentiateAcrossPeriodicFaces) {
    Parameters const p{.fixedMetric = true};
    Dg<2, 1> grid(4, p);
    auto initial = [](auto const &x) {
        auto g = gr::minkowski();
        g[gr::logAlpha] = 0.1 * std::sin(2 * pi * x[1]);
        g[gr::metric(2, 2)] = 1.2;
        return State{g, {}};
    };
    grid.initialize(initial);
    grid.step(grid.stableStep(0.4));
    grid.forEachNodeWithGradient([&](auto const &x, State const &u, double, auto const &dg) {
        EXPECT_EQ(u.geometry, initial(x).geometry);
        EXPECT_EQ(dg[0][gr::logAlpha], 0);
        EXPECT_NEAR(dg[1][gr::logAlpha], 0.4 * std::cos(2 * pi * x[1]), 1e-14);
    });
}

TEST(Valencia, ShockTubeUsesConservativeFiniteVolumeFluxes) {
    Parameters const p{.gamma = 4.0 / 3, .fixedMetric = true};
    Dg<1, 1> grid(64, p);
    auto const g = gr::minkowski();
    auto const l = fromPrimitive(g, {1, {}, 1}, p.gamma);
    auto const r = fromPrimitive(g, {0.125, {}, 0.1}, p.gamma);
    grid.initialize([&](auto const &x) { return State{g, x[0] < 0.5 ? l : r}; });
    for (int n = 0; n < 12; ++n) {
        grid.step(grid.stableStep(0.4));
    }
    Conserved total{};
    grid.forEachNode([&](auto const &x, State const &u, double w) {
        Point const gas(u.geometry, u.fluid, p.gamma);
        EXPECT_EQ(u.geometry, g);
        EXPECT_GT(gas.primitive.pressure, 0);
        if (std::abs(x[0] - 0.5) < 0.01) {
            EXPECT_GT(gas.primitive.velocity[0], 0.1);
        }
        for (std::size_t i = 0; i < total.size(); ++i) {
            total[i] += w * u.fluid[i];
        }
    });
    for (std::size_t i = 0; i < total.size(); ++i) {
        EXPECT_NEAR(total[i], 0.5 * (l[i] + r[i]), 2e-14);
    }
}

TEST(Valencia, ShiftedThreeDimensionalContactAdvectsAtCoordinateVelocity) {
    Parameters const p{.fixedMetric = true};
    Dg<3, 3> grid(4, p);
    auto g = gr::minkowski();
    g[gr::logAlpha] = std::log(0.8);
    g[gr::logPhi] = std::log(0.75);
    g[gr::beta] = -0.05;
    g[gr::beta + 1] = 0.12;
    g[gr::beta + 2] = 0.02;
    Vector const velocity{0.2, -0.1, 0.3};
    auto density = [&](Vector const &x, double t) {
        double rho = 1;
        for (int d = 0; d < 3; ++d) {
            double const transport = 0.8 * velocity[d] - g[gr::beta + d];
            rho += 0.1 * std::sin(2 * pi * (x[d] - transport * t));
        }
        return rho;
    };
    grid.initialize([&](auto const &x) {
        return State{g, fromPrimitive(g, {density(x, 0), velocity, 0.1}, p.gamma)};
    });
    double const dt = grid.stableStep(0.4);
    grid.step(dt);
    double error = 0, change = 0;
    grid.forEachNode([&](auto const &x, State const &u, double w) {
        Point const gas(u.geometry, u.fluid, p.gamma);
        EXPECT_NEAR(gas.primitive.pressure, 0.1, 1e-12);
        double const exact = density(x, dt);
        error += w * std::pow(gas.primitive.rho - exact, 2);
        change += w * std::pow(density(x, 0) - exact, 2);
    });
    EXPECT_LT(error, 0.06 * change);
}

} // namespace
