// Analytic checks for the local space-time solve and periodic Euler corrector.
#include <array>
#include <cmath>
#include <cstddef>

#include <gtest/gtest.h>
#include <hpx/hpx_init.hpp>

#include "ader.hpp"
#include "hyper_subgrid.hpp"

namespace {

template <typename T>
using Gas = EulerStateHLLC<T, 3>;

constexpr std::array kVelocity{0.4, -0.25, 0.15};

// A density polynomial advected at fixed velocity and pressure is an exact
// Euler solution. Its cubic terms require all three Picard updates.
Gas<double> contact(double x, double y, double z) {
    Gas<double> u;
    double const rho = 1 + 0.07 * (x * y * z + x * x * x - y * y + 0.5 * z);
    u.setDensity(rho);
    double energy = 1.5;
    for (int d = 0; d < 3; ++d) {
        u.setMomentum(d, rho * kVelocity[d]);
        energy += 0.5 * rho * kVelocity[d] * kVelocity[d];
    }
    u.setEnergy(energy);
    return u;
}

template <Degree degree>
void checkPredictor() {
    using Local = ader::Predictor<double, 3, 4, degree, Gas>;
    constexpr double dt = 0.017;
    constexpr double dx = 0.23;
    typename Local::Modes initial;
    for (int f = 0; f < Gas<double>::fieldCount(); ++f) {
        std::array<double, kNodeSize<3, 4, kSolverQuadrature>> nodes;
        for (size_t i = 0; i < nodes.size(); ++i) {
            auto const [x, y, z] = getQuadraturePoint<double, 3, 4, kSolverQuadrature>(i);
            nodes[i] = contact(x, y, z)[f];
        }
        initial[f] = dgAnalyze<double, 3, 4, kSolverQuadrature, degree>(nodes);
    }
    auto const q = Local::predict(initial, dt, dx);
    for (int f = 0; f < Gas<double>::fieldCount(); ++f) {
        auto const nodes = dgSynthesize<double, 4, 4, kSolverQuadrature, degree>(q[f]);
        for (size_t i = 0; i < nodes.size(); ++i) {
            auto const [tau, x, y, z] = getQuadraturePoint<double, 4, 4, kSolverQuadrature>(i);
            double const shift = (1 + tau) * dt / dx;
            auto const exact = contact(
                x - shift * kVelocity[0], y - shift * kVelocity[1], z - shift * kVelocity[2]);
            ASSERT_NEAR(nodes[i], exact[f], 3e-13) << "field " << f << " node " << i;
        }
    }
}

TEST(Ader, CubicContactInFourDimensions) {
    checkPredictor<Degree::total>();
    checkPredictor<Degree::tensor>();
}

template <typename T>
using Gas1D = EulerStateHLLC<T, 1>;

TEST(Ader, SteepPositiveContactKeepsAdmissiblePredictedFaces) {
    using Local = ader::Predictor<double, 1, 2, Degree::total, Gas1D>;
    Local::Modes initial;
    initial[0] = initial[1] = {1.0, 0.99};
    initial[2] = {0.5015, 0.495};
    // Unconstrained upwind trace is rho = 0.01 - 0.099 (1 + tau).
    auto const q = Local::predict<true>(initial, 0.1, 1.0);
    auto const trace = [&](int f) {
        return dgSynthesize<double, 1, 2, kSolverQuadrature>(dgTrace<double, 2, 2>(dg::toFace(1, -1), q[f]));
    };
    auto const momentum = trace(0), rho = trace(1), energy = trace(2);
    for (size_t i = 0; i < rho.size(); ++i) {
        EXPECT_GT(rho[i], 0);
        EXPECT_GT(rho[i] * energy[i], 0.5 * momentum[i] * momentum[i]);
    }
}

TEST(Ader, FirstOrderUsesOneUpwindFluxPerPeriodicFace) {
    constexpr int width = 11;
    HyperSubgrid<double, 1, width, 1, Ader, EulerStateHLLC> grid;
    grid.initialize([](auto const& x) {
        double const rho = 1 + 0.1 * int(x[0] * width);
        return EulerStateHLLC<double, 1>({0.5 * rho, rho, 1.5 + 0.125 * rho});
    });
    double const dt = grid.beginStep();
    auto const before = grid.state().getDensity()[0];
    auto const& after = grid.aderStep(dt).getDensity()[0];
    for (int i = 0; i < width; ++i) {
        double const change = 0.5 * dt * width * (before[(i + width - 1) % width] - before[i]);
        EXPECT_NEAR(after[i], before[i] + change, 1e-14);
    }
}

template <Degree degree>
void checkCorrector() {
    constexpr int width = 5;
    HyperSubgrid<double, 3, width, 4, Ader, EulerStateHLLC, degree> grid;
    grid.initialize([](auto const& x) { return contact(x[0], x[1], x[2]); });
    double const dt = grid.beginStep();
    ASSERT_GT(dt, 0);
    ASSERT_LT(dt, 1.0 / (width * 7 * 3));
    std::array<double, 5> totals;
    for (int f = 0; f < 5; ++f) {
        totals[f] = grid.state()[f][0].sum();
    }
    auto const& state = grid.template aderStep<false>(dt);
    for (int f = 0; f < 5; ++f) {
        EXPECT_NEAR(state[f][0].sum(), totals[f], 5e-13);
        // The center and all its neighbors have the same polynomial extension.
        constexpr int center = (width * width * width) / 2;
        auto const values =
            dgSynthesize<double, 3, 4, kSolverQuadrature, degree>(cell_simd::load<double>(state[f], center));
        for (size_t i = 0; i < values.size(); ++i) {
            auto x = getQuadraturePoint<double, 3, 4, kSolverQuadrature>(i);
            for (int d = 0; d < 3; ++d) {
                x[d] = 0.5 + x[d] / (2 * width) - kVelocity[d] * dt;
            }
            EXPECT_NEAR(values[i], contact(x[0], x[1], x[2])[f], 1e-13);
        }
    }
}

TEST(Ader, PeriodicCorrectorTranslatesInteriorPolynomialAndConservesAllMeans) {
    checkCorrector<Degree::total>();
    checkCorrector<Degree::tensor>();
}

TEST(Ader, LimitedSodRemainsPhysicalAndConservative) {
    char name[] = "ader_test";
    char* argv[] = {name, nullptr};
    hpx::init_params params;
    params.cfg = {"hpx.os_threads=1", "hpx.stacks.small_size=1048576"};
    auto const run = [](int, char**) {
        HyperSubgrid<double, 2, 8, 3, Ader, EulerStateHLLC> grid;
        grid.initialize(initSodShockTube<double, 2>);
        grid.applyLimiter();
        for (int step = 0; step < 8; ++step) {
            grid.aderStep(grid.beginStep());
        }
        auto const& u = grid.state();
        EXPECT_NEAR(u.getDensity()[0].sum(), 36, 2e-13);
        EXPECT_NEAR(u.getEnergy()[0].sum(), 52.8, 2e-13);
        for (size_t i = 0; i < 64; ++i) {
            EulerStateHLLC<double, 2> mean;
            for (int f = 0; f < mean.fieldCount(); ++f) {
                mean[f] = u[f][0][i];
            }
            EXPECT_TRUE(mean.sanityCheck());
        }
        return hpx::local::finalize();
    };
    EXPECT_EQ(hpx::init(run, 1, argv, params), 0);
}

}    // namespace
