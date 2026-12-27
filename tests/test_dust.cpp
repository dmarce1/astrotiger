#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <numbers>
#include <stdexcept>

#include <gtest/gtest.h>

#include "dust.hpp"

namespace {

using Gas = amr::Hydro3D;
using Vector = dust::Vector;
constexpr double gammaMinusOne = Gas::State::kGammaMinusOne;
constexpr dust::Grain grain{.003, 2.5};

Gas::State material(double rho, Vector v, double heat) {
    Gas::State g;
    g.setDensity(rho);
    for (int d = 0; d < 3; ++d) {
        g[d] = rho * v[d];
        g[4] += .5 * g[d] * v[d];
    }
    g[4] += heat;
    g.setTau(g.entropyTracer(heat));
    return g;
}

auto rest(std::array<double, 3> const&) {
    return material(1, {}, 1);
}

void fill(dust::Mesh& mesh, dust::State u) {
    for (std::size_t i = 0; i < mesh.size(); ++i)
        mesh[i] = u;
}

auto totals(auto const& gas, dust::Mesh const& mesh) {
    auto result = gas.totals();
    for (std::size_t i = 0; i < mesh.size(); ++i) {
        auto const& u = mesh[i];
        if (u.rho)
            for (int d = 0; d < 3; ++d) {
                double const dp = u.momentum[d] / mesh.size();
                result[d] += dp;
                result[4] += .5 * dp * u.momentum[d] / u.rho;
            }
    }
    return result;
}

TEST(Dust, BackwardEulerSlipAndFrictionalHeating) {
    constexpr double gasRho = 2., dustRho = .25, heat = 3.;
    constexpr Vector gasV{.25, -.125, .0625}, dustV{.125, .125, -.25};
    double const vth = std::sqrt(8 * gammaMinusOne * heat / (std::numbers::pi * gasRho));
    double const stop = grain.radius * grain.materialDensity / ((gasRho + dustRho) * vth);
    for (double stiffness : {0., 1.e-8, .5, 1., 100., 1.e30}) {
        Gas gas(2, 0, amr::LayoutMode::patch, 2);
        gas.initialize([&](auto const&) { return material(gasRho, gasV, heat); });
        dust::Mesh mesh(2);
        fill(mesh, {dustRho, {dustRho * dustV[0], dustRho * dustV[1], dustRho * dustV[2]}});
        auto const initial = totals(gas, mesh);
        dust::Hydro(gas, mesh, grain).exchange(stiffness * stop);
        auto const final = totals(gas, mesh);
        auto const& g = gas.state(0);
        double const decay = 1 / (1 + stiffness);
        double loss = 0;
        for (int d = 0; d < 3; ++d) {
            double const slip = dustV[d] - gasV[d];
            EXPECT_NEAR(mesh[0].momentum[d] / dustRho - g[d][0][0] / gasRho, decay * slip, 3.e-15);
            loss += .5 * gasRho * dustRho / (gasRho + dustRho) * slip * slip * (1 - decay * decay);
        }
        EXPECT_NEAR(std::pow(g[5][0][0], Gas::State::kGamma), heat + loss, 2.e-14);
        for (int f = 0; f < 5; ++f)
            EXPECT_NEAR(final[f], initial[f], 2.e-14);
    }
}

TEST(Dust, OppositeFineStreamsShareOneImplicitCoarseVelocity) {
    Gas gas(2, 0, amr::LayoutMode::patch, 2);
    gas.initialize(rest);
    dust::Mesh mesh(4);
    for (std::size_t i = 0; i < mesh.size(); ++i)
        mesh[i] = {1., {i % 2 ? .25 : -.25, 0, 0}};
    dust::Hydro(gas, mesh, grain).exchange(1.e20);
    for (std::size_t i = 0; i < mesh.size(); ++i)
        EXPECT_NEAR(mesh[i].momentum[0], 0., 1.e-15);
    EXPECT_NEAR(gas.state(0)[0][0][0], 0., 1.e-15);
    EXPECT_NEAR(gas.state(0)[4][0][0], 1 + .03125, 2.e-15);
}

TEST(Dust, HeavyRestingDustReceivesGasMomentum) {
    Gas gas(2, 0, amr::LayoutMode::patch, 2);
    for (int n : {1, 2, 4}) {
        gas.initialize([](auto const&) { return material(1., {.25, 0, 0}, 1.); });
        dust::Mesh mesh(n);
        fill(mesh, {1.e20, {}});
        dust::Hydro(gas, mesh, grain).exchange(1.);
        EXPECT_NEAR(mesh[0].momentum[0], .25, 1.e-15);
        EXPECT_NEAR(gas.state(0)[0][0][0], 0., 1.e-15);
        EXPECT_NEAR(gas.state(0)[4][0][0], 1.03125, 2.e-15);
    }
}

TEST(Dust, LightFineDonorTransfersMomentumInEveryCorner) {
    Gas gas(2, 0, amr::LayoutMode::patch, 2);
    dust::Mesh mesh(4);
    constexpr double heavy = 1.e20;
    constexpr double momentum = .25;
    // One gas volume and eight dust volumes of 1/8 each share a final
    // velocity. The moving cell can be the first or last in the traversal.
    constexpr double speed = momentum / (8 + 1 + 7 * heavy);
    for (int corner = 0; corner < 8; ++corner) {
        SCOPED_TRACE(corner);
        gas.initialize(rest);
        fill(mesh, {heavy, {}});
        auto const donor = mesh.index({corner / 4, (corner / 2) % 2, corner % 2});
        mesh[donor] = {1., {momentum, 0, 0}};
        auto const initial = totals(gas, mesh);
        EXPECT_DOUBLE_EQ(initial[0], momentum / 64);
        dust::Hydro(gas, mesh, grain).exchange(1.e20);
        auto const final = totals(gas, mesh);
        EXPECT_NEAR(final[0], initial[0], 1.e-17);
        EXPECT_NEAR(final[4], initial[4], 2.e-15);
        EXPECT_NEAR(gas.state(0)[0][0][0], speed, 1.e-14 * speed);
        for (int j = 0; j < 8; ++j) {
            auto const i = mesh.index({j / 4, (j / 2) % 2, j % 2});
            if (i != donor)
                EXPECT_NEAR(mesh[i].momentum[0], heavy * speed, 1.e-16);
        }
    }
}

TEST(Dust, HeatedEpsteinBoxConvergesToContinuousSolution) {
    // DUSTYBOX with rho_g = rho_d = 1 and a variable thermal speed.
    // e_inf = e + w^2/4.  z = sqrt(e/e_inf) satisfies z' = rate*(1-z^2).
    constexpr double initialSlip = .5, heat = 1., duration = .003;
    constexpr double equilibrium = heat + initialSlip * initialSlip / 4.;
    double const rate = 2 * std::sqrt(8 * gammaMinusOne * equilibrium / std::numbers::pi) /
        (grain.materialDensity * grain.radius);
    double const exact = initialSlip /
        (std::cosh(rate * duration) + std::sqrt(heat / equilibrium) * std::sinh(rate * duration));
    double previous = 0;
    for (int steps : {16, 32, 64, 128}) {
        Gas gas(2, 0, amr::LayoutMode::patch, 2);
        gas.initialize(rest);
        dust::Mesh mesh(4);
        fill(mesh, {1, {initialSlip, 0, 0}});
        dust::Hydro solver(gas, mesh, grain);
        for (int j = 0; j < steps; ++j)
            solver.exchange(duration / steps);
        double const slip = mesh[0].momentum[0] - gas.state(0)[0][0][0];
        double const error = std::abs(slip - exact);
        if (previous) {
            EXPECT_GT(previous / error, 1.9);
            EXPECT_LT(previous / error, 2.1);
        }
        previous = error;
    }
    EXPECT_LT(previous, .001);
}

TEST(Dust, CoarseDustSolvesAllFineGasEquationsSimultaneously) {
    Gas gas(4, 0, amr::LayoutMode::octree, 2);
    gas.initialize(rest);
    dust::Mesh mesh(1);
    mesh[0] = {.5, {.0625, 0, 0}};
    constexpr double dt = .01;
    for (std::size_t p = 0; p < gas.size(); ++p) {
        auto& u = gas.state(p);
        double const heat = 1. + p;
        u[4][0] = heat;
        u[5][0] = Gas::State::entropyTracer(heat);
    }
    auto const initial = totals(gas, mesh);
    dust::Hydro(gas, mesh, grain).exchange(dt);
    double const vd = mesh[0].momentum[0] / mesh[0].rho;
    for (std::size_t p = 0; p < gas.size(); ++p) {
        double const k = dt * mesh[0].rho / (grain.materialDensity * grain.radius) *
            std::sqrt(8 * gammaMinusOne * (1 + p) / std::numbers::pi);
        auto const& u = gas.state(p);
        for (double v : u[0][0])
            EXPECT_NEAR(v, k * (vd - v), 2.e-15);
        EXPECT_GE(u[4][0][0] - .5 * std::pow(u[0][0][0], 2), 1. + p);
    }
    auto const final = totals(gas, mesh);
    for (int f = 0; f < 5; ++f)
        EXPECT_NEAR(final[f], initial[f], 2.e-14);
}

TEST(Dust, CoarseDustAtRestInBoostedCounterflow) {
    Gas gas(2, 0, amr::LayoutMode::patch, 2);
    constexpr double bulk = 16.;
    gas.initialize([](auto const&) { return material(1, {bulk, 0, 0}, 1); });
    auto& g = gas.state(0);
    for (std::size_t i = 0; i < 8; ++i) {
        double const speed = bulk + (i % 2 ? .125 : -.125);
        g[0][0][i] = speed;
        g[4][0][i] = 1. + .5 * speed * speed;
    }
    dust::Mesh mesh(1);
    mesh[0] = {.5, {.5 * bulk, 0, 0}};
    dust::Hydro(gas, mesh, grain).exchange(1.e25);
    EXPECT_DOUBLE_EQ(mesh[0].momentum[0], .5 * bulk);
    for (std::size_t i = 0; i < 8; ++i) {
        EXPECT_DOUBLE_EQ(g[0][0][i], bulk);
        EXPECT_NEAR(g[4][0][i] - .5 * bulk * bulk, 1. + 1. / 128, 2.e-13);
        EXPECT_NEAR(std::pow(g[5][0][i], Gas::State::kGamma), 1. + 1. / 128, 2.e-14);
    }
}

TEST(Dust, GasVelocityTranslationPreservesInternalEnergySlopes) {
    Gas gas(2, 0, amr::LayoutMode::patch, 2);
    gas.initialize(rest);
    auto& g = gas.state(0);
    g[3][1][0] = .125;
    g[0][1][0] = .0625;
    g[4][1][0] = .03125;
    dust::Mesh mesh(6);
    fill(mesh, {1, {.25, 0, 0}});
    dust::Hydro(gas, mesh, grain).exchange(.025);
    double const dv = g[0][0][0];
    EXPECT_GT(dv, 0.);
    EXPECT_NEAR(g[0][1][0], .0625 + dv * .125, 2.e-15);
    EXPECT_NEAR(g[4][1][0], .03125 + dv * .0625 + .5 * .125 * dv * dv, 2.e-15);
}

TEST(Dust, VacuumComovingAndInvalidInputs) {
    Gas gas(2, 0, amr::LayoutMode::patch, 2);
    gas.initialize(rest);
    dust::Mesh mesh(4), bad(3);
    mesh[0].rho = .25;
    dust::Hydro solver(gas, mesh, grain);
    auto const initial = totals(gas, mesh);
    solver.exchange(1.);
    EXPECT_EQ(totals(gas, mesh), initial);
    EXPECT_THROW(solver.exchange(-1.), std::invalid_argument);
    EXPECT_THROW(solver.exchange(std::numeric_limits<double>::infinity()), std::invalid_argument);
    EXPECT_THROW(dust::Hydro(gas, bad, grain), std::invalid_argument);
    EXPECT_THROW(dust::Hydro(gas, mesh, dust::Grain{0, 1}), std::invalid_argument);
    mesh[0].rho = -1;
    EXPECT_THROW(solver.exchange(.1), std::domain_error);
}

TEST(Dust, RejectDriverOvershootBeforeMovingDust) {
    Gas gas(2, 0, amr::LayoutMode::patch, 2);
    gas.initialize(rest);
    dust::Mesh mesh(2);
    mesh[0] = {1., {.25, 0, 0}};
    dust::Hydro solver(gas, mesh, grain);
    struct Driver {
        double advance(double time, double end, amr::TimeStepping) {
            return 2 * (end - time);
        }
    } driver;
    // The proposed step is below the CFL limit but exceeds the requested end.
    EXPECT_THROW(solver.advanceWith(driver, 1., 1.125), std::runtime_error);
    EXPECT_EQ(mesh[0].rho, 1.);
    EXPECT_EQ(mesh[0].momentum[0], .25);
    EXPECT_EQ(mesh[mesh.index({1, 0, 0})].rho, 0.);
}

TEST(Dust, StandaloneAderAdvanceRespectsDustCfl) {
    amr::AderHydro3D gas(2, 0, amr::LayoutMode::patch, 2);
    gas.initialize([](auto const&) { return material(1, {.5, 0, 0}, .01); });
    dust::Mesh mesh(16);
    fill(mesh, {.5, {.24, 0, 0}});
    double const limit = mesh.timeStep();
    auto const initial = totals(gas, mesh);
    double const dt = dust::Hydro(gas, mesh, grain).advance(0., 1.);
    EXPECT_GT(dt, 0.);
    EXPECT_LE(dt, limit);
    EXPECT_GT(mesh[0].momentum[0], .24);
    auto const final = totals(gas, mesh);
    for (int f = 0; f < 5; ++f)
        EXPECT_NEAR(final[f], initial[f], 2.e-13);
}

}    // namespace
