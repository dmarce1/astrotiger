// Analytic checks for the local space-time solve and periodic Euler corrector.
#include <array>
#include <cmath>
#include <cstddef>
#include <string>

#include <gtest/gtest.h>
#include <hpx/hpx_init.hpp>

#include "ader.hpp"
#ifdef OCTOII_CUDA
#include "cuda_backend.hpp"
#include "cuda_hydro.hpp"
#endif
#include "hyper_subgrid.hpp"
#include "options.hpp"
#include "runge_kutta.hpp"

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
    u.setTau(u.entropyTracer(1.5));
    return u;
}

TEST(Ader, CubicContactInFourDimensions) {
    using Local = ader::Predictor<double, 3, 4, Degree::total, Gas>;
    constexpr double dt = 0.017;
    constexpr double dx = 0.23;
    Local::Modes initial;
    for (int f = 0; f < Gas<double>::fieldCount(); ++f) {
        std::array<double, kNodeSize<3, 4, kSolverQuadrature>> nodes;
        for (size_t i = 0; i < nodes.size(); ++i) {
            auto const [x, y, z] = getQuadraturePoint<double, 3, 4, kSolverQuadrature>(i);
            nodes[i] = contact(x, y, z)[f];
        }
        initial[f] = dgAnalyze<double, 3, 4, kSolverQuadrature>(nodes);
    }
    auto const q = Local::predict(initial, dt, dx);
    for (int f = 0; f < Gas<double>::fieldCount(); ++f) {
        auto const nodes = dgSynthesize<double, 4, 4, kSolverQuadrature>(q[f]);
        for (size_t i = 0; i < nodes.size(); ++i) {
            auto const [tau, x, y, z] = getQuadraturePoint<double, 4, 4, kSolverQuadrature>(i);
            double const shift = (1 + tau) * dt / dx;
            auto const exact = contact(
                x - shift * kVelocity[0], y - shift * kVelocity[1], z - shift * kVelocity[2]);
            ASSERT_NEAR(nodes[i], exact[f], 3e-13) << "field " << f << " node " << i;
        }
    }
}

template <typename T>
using Gas1D = EulerStateHLLC<T, 1>;

TEST(Ader, PredictorBoundsTracerBetweenCoarseTimeNodes) {
    using Local = ader::Predictor<double, 1, 3, Degree::total, Gas1D>;
    Gas1D<double> const mean({0., 1., 1., 1.});
    Local::Polynomial q{};
    for (int f = 0; f < mean.fieldCount(); ++f) {
        q[f][0] = mean[f];
    }
    // 1 + P1(t) + 1.96 P2(t) is positive at all full-step Lobatto nodes,
    // but negative at the third node mapped onto the first half-step.
    constexpr int linear = Local::Volume::time[0].higher;
    constexpr int quadratic = Local::Volume::time[linear].higher;
    auto& tau = q.getTau();
    tau[linear] = 1.;
    tau[quadratic] = 1.96;
    auto const nodes = dgSynthesize<double, 2, 3, kSolverQuadrature>(tau);
    for (double value : nodes) {
        ASSERT_GT(value, 0.);
    }
    double const t = (1. / std::sqrt(5.) - 1.) / 2;
    auto const sample = [&]() {
        return tau[0] + t * tau[linear] + (1.5 * t * t - 0.5) * tau[quadratic];
    };
    ASSERT_LT(sample(), 0.);
    Local::limitPrediction(q, mean);
    EXPECT_EQ(tau[0], 1.);
    EXPECT_GT(sample(), 0.);
    for (double control : dgLegendre2Bernstein<double, 2, 3>(tau)) {
        EXPECT_GT(control, 0.);
    }
}

TEST(Ader, SteepPositiveContactKeepsAdmissiblePredictedFaces) {
    using Local = ader::Predictor<double, 1, 2, Degree::total, Gas1D>;
    Local::Modes initial;
    initial[0] = initial[1] = {1.0, 0.99};
    initial[2] = {0.5015, 0.495};
    initial.getTau() = {Gas1D<double>::entropyTracer(0.0015), 0.};
    // Unconstrained upwind trace is rho = 0.01 - 0.099 (1 + tau).
    auto const q = Local::predict<true>(initial, 0.1, 1.0);
    auto const trace = [&](int f) {
        return dgSynthesize<double, 1, 2, kSolverQuadrature>(
            dgTrace<double, 2, 2>(dg::toFace(1, -1), q[f]));
    };
    auto const momentum = trace(0), rho = trace(1), energy = trace(2), tau = trace(3);
    for (size_t i = 0; i < rho.size(); ++i) {
        EXPECT_GT(rho[i], 0);
        EXPECT_GT(tau[i], 0);
        EXPECT_GT(rho[i] * energy[i], 0.5 * momentum[i] * momentum[i]);
    }
}

TEST(Ader, FirstOrderUsesOneUpwindFluxPerPeriodicFace) {
    constexpr int width = 11;
    HyperSubgrid<double, 1, width, 1, Ader, EulerStateHLLC> grid;
    grid.initialize([](auto const& x) {
        double const rho = 1 + 0.1 * int(x[0] * width);
        return Gas1D<double>(
            {0.5 * rho, rho, 1.5 + 0.125 * rho, Gas1D<double>::entropyTracer(1.5)});
    });
    double const dt = grid.beginStep();
    auto const before = grid.state().getDensity()[0];
    auto const& after = grid.aderStep(dt).getDensity()[0];
    for (int i = 0; i < width; ++i) {
        double const change = 0.5 * dt * width * (before[(i + width - 1) % width] - before[i]);
        EXPECT_NEAR(after[i], before[i] + change, 1e-14);
    }
}

TEST(Ader, PeriodicCorrectorTranslatesInteriorPolynomialAndConservesAllMeans) {
    constexpr int width = 5;
    HyperSubgrid<double, 3, width, 4, Ader, EulerStateHLLC> grid;
    grid.initialize([](auto const& x) { return contact(x[0], x[1], x[2]); });
    double const dt = grid.beginStep();
    ASSERT_GT(dt, 0);
    ASSERT_LT(dt, 1.0 / (width * 7 * 3));
    // The energy synchronization can replace tau after the conservative update.
    std::array<double, Gas<double>::fieldCount() - 1> totals;
    for (size_t f = 0; f < totals.size(); ++f) {
        totals[f] = grid.state()[f][0].sum();
    }
    auto const& state = grid.aderStep<false>(dt);
    for (size_t f = 0; f < totals.size(); ++f) {
        EXPECT_NEAR(state[f][0].sum(), totals[f], 5e-13);
    }
    for (int f = 0; f < Gas<double>::fieldCount(); ++f) {
        // The center and all its neighbors have the same polynomial extension.
        constexpr int center = (width * width * width) / 2;
        auto const values = dgSynthesize<double, 3, 4, kSolverQuadrature>(
            cell_simd::load<double>(state[f], center));
        for (size_t i = 0; i < values.size(); ++i) {
            auto x = getQuadraturePoint<double, 3, 4, kSolverQuadrature>(i);
            for (int d = 0; d < 3; ++d) {
                x[d] = 0.5 + x[d] / (2 * width) - kVelocity[d] * dt;
            }
            EXPECT_NEAR(values[i], contact(x[0], x[1], x[2])[f], 1e-13);
        }
    }
}

struct AderShock : testing::Test {
    std::string const saved = globalOptions.hydro.reconstruction;

    void TearDown() override {
        globalOptions.hydro.reconstruction = saved;
    }

    template <int D>
    void check([[maybe_unused]] bool device) {
        constexpr int width = 12;
        constexpr double dt = 1.e-6;
        using State = EulerStateHLLC<double, D>;
        HyperSubgrid<double, D, width, 3, Ader, EulerStateHLLC> grid;
        for (auto method : {"modal", "weno"}) {
            globalOptions.hydro.reconstruction = method;
            for (int axis = 0; axis < D; ++axis) {
                int const tangent = (axis + 1) % D;
                // Reuse the same batch and dt. The second prediction must
                // clear the previous shock even though the pressure jump remains.
                for (bool compress : {true, false}) {
                    SCOPED_TRACE(testing::Message() << method << " normal " << axis
                        << " compress " << compress);
                    grid.initialize([&](auto const &x) {
                        bool const hot = x[axis] < 0.5;
                        double const rho = x[tangent] < 0.5 ? 1 : 0.6;
                        double const v = hot && compress ? -0.5 : 0;
                        double const e = (hot ? 1.6 : 1) * State::kInverseGammaMinusOne;
                        State u;
                        u.setDensity(rho);
                        u.setMomentum(axis, rho * v);
                        u.setEnergy(e + 0.5 * rho * v * v);
                        u.setTau(State::entropyTracer(e));
                        return u;
                    });
                    auto const &state = grid.state();
                    std::array<double, State::fieldCount()> totals;
                    for (int f = 0; f < State::fieldCount(); ++f)
                        totals[f] = state[f][0].sum();
#ifdef OCTOII_CUDA
                    astro_cuda::ScopedMode const mode(
                        device ? astro_cuda::Mode::gpu : astro_cuda::Mode::cpu);
                    auto const before = astro_cuda::hydro::completedBatches();
#endif
                    grid.aderPredict(dt);
#ifdef OCTOII_CUDA
                    EXPECT_EQ(astro_cuda::hydro::completedBatches() - before, device ? 1u : 0u);
#endif
                    for (int f = 0; f < State::fieldCount(); ++f)
                        EXPECT_NEAR(state[f][0].sum(), totals[f], 3.e-11 * D);
                    auto const density = [&](int i, int j) {
                        int index = 0;
                        for (int d = 0; d < D; ++d)
                            index = index * width + (d == axis ? i : d == tangent ? j : 0);
                        return state.getDensity()[0][index];
                    };
                    // Identical normal fluxes at j=0,3,5. Both the periodic
                    // and interior contacts lose mass at the Einfeldt rate
                    // |sL| sR / (sR - sL) times the density jump. Here the
                    // two speeds in magnitude are the light-side and Roe
                    // sound speeds. Reversing the contact swaps the bounds.
                    for (int i : {0, width - 1, 5, 8}) {
                        double const gammaP = State::kGamma * (i < width / 2 ? 1.6 : 1);
                        double const a = std::sqrt(gammaP / 0.6);
                        double const roe = std::sqrt(gammaP / std::sqrt(0.6));
                        bool const damp = compress && (i == 0 || i == width - 1);
                        double const loss = 0.4 * dt * width * a * roe / (a + roe);
                        // WENO reconstructs nonconstant traces where the jumps
                        // intersect. Check their loss within 2% of the constant
                        // trace flux. Keep the far and static controls exact.
                        bool const crossing = globalOptions.hydro.weno() && compress && i != 8;
                        double const tolerance = crossing ? 0.02 * loss : 1.e-11;
                        for (int j : {0, width / 2 - 1})
                            EXPECT_NEAR(density(i, j) - density(i, 3), damp ? -loss : 0., tolerance);
                    }
                }
            }
        }
    }
};

TEST_F(AderShock, TransverseContactAtPeriodicSeam) {
    check<2>(false);
    check<3>(false);
}

#ifdef OCTOII_CUDA
TEST_F(AderShock, CudaTransverseContactAtPeriodicSeam) {
    if (!astro_cuda::available()) GTEST_SKIP();
    check<2>(true);
    check<3>(true);
}
#endif

TEST(Ader, LimitedSodRemainsPhysicalAndConservative) {
    char name[] = "ader_test";
    char mask[] = "--hpx:use-process-mask";
    char* argv[] = {name, mask, nullptr};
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
            EXPECT_GT(mean.getPressure(), 0.);
        }
        return hpx::local::finalize();
    };
    EXPECT_EQ(hpx::init(run, 2, argv, params), 0);
}

TEST(Ader, RectangularPatchMatchesUpwindFluxOnInternalFacesOnly) {
    using Gas = EulerStateHLLC<double, 3>;
    using Cells = Box<3, int>;
    constexpr Cells::Point origin{2, 3, 5};
    constexpr std::array velocity{0.4, -0.25, 0.15};
    constexpr double h = 1. / 16;
    constexpr double dt = h / 32;
    auto const density = [](Cells::Point const& p) {
        return 1 + 0.01 * (2 * p[0] + 5 * p[1] + p[2]);
    };
    auto const initial = [&](auto const& x) {
        double const rho = density({int(x[0] / h), int(x[1] / h), int(x[2] / h)});
        Gas u;
        u.setDensity(rho);
        double energy = 1.5;
        for (int d = 0; d < 3; ++d) {
            u.setMomentum(d, rho * velocity[d]);
            energy += 0.5 * rho * velocity[d] * velocity[d];
        }
        u.setEnergy(energy);
        u.setTau(Gas::entropyTracer(1.5));
        return u;
    };
    // The first patch has full SIMD packs and tails. Also exercise singleton axes.
    for (Cells const box : {Cells(origin, {5, 7, 14}), Cells(origin, {3, 7, 6})}) {
        HyperSubgrid<double, 3, 0, 2, Ader, EulerStateHLLC> aderGrid(box, h);
        HyperSubgrid<double, 3, 0, 2, Rk2Stage2<double>, EulerStateHLLC> rkGrid(box, h);
        aderGrid.initialize(initial, origin);
        rkGrid.initialize(initial, origin);
        // The cell-local predictor is constant for these piecewise constant contacts.
        aderGrid.aderPredict(dt);
        auto const& change = rkGrid.stageDerivative(dt, 0).getDensity();
        auto const& final = aderGrid.state().getDensity();
        forEach(box, [&](auto const& p) {
            size_t const i = box.flatten(p);
            double const mean = density(p);
            double expected = 0;
            for (int d = 0; d < 3; ++d) {
                auto const flux = [&](int side) {
                    auto neighbor = p;
                    neighbor[d] += side;
                    if (neighbor[d] < box.lowerBound(d) || neighbor[d] >= box.upperBound(d)) {
                        return 0.;
                    }
                    return velocity[d] * (side * velocity[d] < 0 ? density(neighbor) : mean);
                };
                double const low = flux(-1), high = flux(+1);
                expected += (dt / h) * (low - high);
                int const mode = DgModeTable<double, 3, 2>::pairs[d][0].high;
                double const linear = 3 * (dt / h) * (2 * velocity[d] * mean - low - high);
                EXPECT_NEAR(change[mode][i], linear, 2.e-14);
                EXPECT_NEAR(final[mode][i], linear, 2.e-14);
            }
            EXPECT_NEAR(change[0][i], expected, 2.e-14);
            EXPECT_NEAR(final[0][i], mean + expected, 2.e-14);
        });
    }
}

}    // namespace
