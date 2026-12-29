#include <array>
#include <cmath>
#include <cstddef>
#include <numbers>
#include <stdexcept>
#include <string>
#include <type_traits>

#include <gtest/gtest.h>

#include "fo_ccz4_dg.hpp"
#include "grmhd_coupled.hpp"
#include "valencia_coupled.hpp"

namespace {

constexpr int cells = 16;
using valencia::mass;
using valencia::tau;

template <class Model>
constexpr bool magnetized = std::is_same_v<Model, grmhd::Coupled>;

template <class Model>
auto fluid(fo_ccz4::State const &g, double gamma, double rho, double pressure,
    double speed, grmhd::Vector const &field) {
    if constexpr (magnetized<Model>) {
        return grmhd::fromPrimitive(g, {rho, {speed, 0, 0}, pressure, field, 0}, gamma);
    } else {
        return valencia::fromPrimitive(g, {rho, {speed, 0, 0}, pressure}, gamma);
    }
}

// Assign the two Lobatto traces at x=1/2 independently. This creates true
// face jumps there and at the periodic seam, with constant element interiors.
template <int N, class Model>
void initializeTube(fo_ccz4::Dg<1, N, Model> &grid, fo_ccz4::State const &g,
    typename Model::Flux const &left, typename Model::Flux const &right) {
    int node = 0;
    grid.initialize([&](auto const &) {
        return typename Model::State{g, node++ < N * cells / 2 ? left : right};
    });
}

template <int N, class Model>
void shockTube() {
    typename Model::Parameters p;
    p.fixedMetric = true;
    p.gamma = magnetized<Model> ? 2 : 5.0 / 3;
    fo_ccz4::Dg<1, N, Model> grid(cells, p);
    auto const g = fo_ccz4::minkowski();
    auto const left = fluid<Model>(g, p.gamma, 1, 1, 0, {0.5, 1, 0});
    auto const right = fluid<Model>(g, p.gamma, 0.125, 0.1, 0, {0.5, -1, 0});
    initializeTube(grid, g, left, right);
    for (int step = 0; step < 10; ++step) {
        double const dt = grid.stableStep(0.2);
        grid.step(dt);
        typename Model::Flux total{};
        double rightMass = 0;
        int node = 0;
        grid.forEachNode([&](auto const &, auto const &u, double w) {
            typename Model::Point const gas(u.geometry, u.fluid, p.gamma);
            EXPECT_GT(gas.primitive.rho, 0);
            EXPECT_GT(gas.primitive.pressure, 0);
            if constexpr (magnetized<Model>) {
                EXPECT_NEAR(u.fluid[grmhd::magnetic], 0.5, 1e-13);
                EXPECT_NEAR(u.fluid[grmhd::cleaning], 0, 1e-13);
            }
            if (node++ >= N * cells / 2) {
                rightMass += w * u.fluid[mass];
            }
            for (std::size_t f = 0; f < total.size(); ++f) {
                total[f] += w * u.fluid[f];
            }
        });
        for (std::size_t f = 0; f < total.size(); ++f) {
            EXPECT_NEAR(total[f], 0.5 * (left[f] + right[f]), 2e-13) << step << " field " << f;
        }
        if (step == 0) {
            EXPECT_GT(grid.statistics().limitedCells, 0u);
            EXPECT_LT(grid.statistics().limitedCells, static_cast<std::size_t>(cells));
            // Two symmetric HLL mass fluxes enter the right half. The
            // signal speed is the larger sound speed or the GLM light speed.
            double const speed = magnetized<Model> ? 1. : std::sqrt(10. / 21);
            EXPECT_NEAR(rightMass, 0.5 * right[mass] + dt * speed * (left[mass] - right[mass]),
                2e-13);
        }
    }
    EXPECT_EQ(grid.statistics().atmosphereResets, 0u);
}

TEST(ValenciaShock, ThirdOrderRelativisticSod) {
    shockTube<3, valencia::Coupled>();
}

TEST(ValenciaShock, FourthOrderBalsaraOne) {
    shockTube<4, grmhd::Coupled>();
}

TEST(ValenciaShock, DetectsThermalJumpHiddenByMagneticEnergy) {
    grmhd::Parameters const p{.gamma = 2, .fixedMetric = true};
    grmhd::Dg<1, 3> grid(cells, p);
    auto const g = fo_ccz4::minkowski();
    auto const l = grmhd::fromPrimitive(g, {1, {}, 0.01, {2, 0, 0}, 0}, p.gamma);
    auto const r = grmhd::fromPrimitive(g, {1, {}, 0.0001, {2, 0, 0}, 0}, p.gamma);
    initializeTube(grid, g, l, r);
    grid.step(grid.stableStep(0.2));
    EXPECT_EQ(grid.statistics().limitedCells, 8u);
}

template <class Model>
void retryPredictor(int width) {
    typename Model::Parameters p;
    p.fixedMetric = true;
    p.shockThreshold = 1; // bypass detection even at the sharp density drop
    fo_ccz4::Dg<1, 3, Model> grid(width, p);
    auto const g = fo_ccz4::minkowski();
    // The density increases at the first element's right endpoint.
    // The first high-order prediction there has negative mass.
    auto initial = [&](auto const &x) {
        double const rho = x[0] == 0 ? 1 : 1e-5;
        return typename Model::State{g, fluid<Model>(g, p.gamma, rho, 0.1, 0.5, {0.1, 0, 0})};
    };
    grid.initialize(initial);
    // Only the first element should retry. Check both the single-cell
    // periodic seam and two shared interfaces with ordinary DG cells.
    auto totals = [&]() {
        typename Model::Flux sum{};
        grid.forEachNode([&](auto const &, auto const &u, double w) {
            EXPECT_TRUE(valencia::admissible(g, u.fluid, p.gamma));
            for (std::size_t f = 0; f < sum.size(); ++f) {
                sum[f] += w * u.fluid[f];
            }
        });
        return sum;
    };
    auto const before = totals();
    double const mean = 1e-5 + (1 - 1e-5) / (6 * width);
    EXPECT_NEAR(before[mass], mean / std::sqrt(0.75), 1e-14);
    double const dt = grid.stableStep(0.2);
    grid.step(dt);
    EXPECT_EQ(grid.statistics().limitedCells, 1u);
    EXPECT_EQ(grid.statistics().predictorFallbacks, 1u);
    auto const after = totals();
    for (std::size_t f = 0; f < after.size(); ++f) {
        EXPECT_NEAR(before[f], after[f], 1e-14) << f;
    }

    // The reference is a static entropy profile with constant pressure.
    // Its DG mass residual is zero. A retry must recompute its subcell
    // diffusion, whose middle-node mass rate is -a*epsilon/(2h/3).
    constexpr double epsilon = 1e-6;
    double const middle = 0.5 / width;
    auto middleMass = [&]() {
        double value = 0;
        grid.forEachNode([&](auto const &x, auto const &u, double) {
            if (x[0] == middle) {
                value = u.fluid[mass];
            }
        });
        return value;
    };
    double const ordinary = middleMass();
    grid.initialize(initial);
    grid.stepBalanced(dt, [&](auto const &x) {
        double const rho = x[0] == middle ? 1 + epsilon : 1;
        return typename Model::State{g, fluid<Model>(g, p.gamma, rho, 0.1, 0, {0.1, 0, 0})};
    });
    EXPECT_EQ(grid.statistics().predictorFallbacks, 1u);
    double const a = magnetized<Model> ? 1. :
        std::sqrt(0.1 * p.gamma / (1 + 0.1 * p.gamma / (p.gamma - 1)));
    EXPECT_NEAR(middleMass() - ordinary, 1.5 * a * epsilon * dt * width, 1e-14);
    auto const corrected = totals();
    for (std::size_t f = 0; f < before.size(); ++f) {
        EXPECT_NEAR(before[f], corrected[f], 1e-14) << f;
    }
}

TEST(ValenciaShock, RetriesFailedPredictorBeforeCommittingFluxes) {
    for (int width : {1, 4}) {
        retryPredictor<valencia::Coupled>(width);
        retryPredictor<grmhd::Coupled>(width);
    }
}

template <class Model>
void checkPrediction() {
    typename Model::Parameters p;
    auto const g = fo_ccz4::minkowski();
    auto const u = fluid<Model>(g, p.gamma, 1, 0.1, 0, {0.1, 0, 0});
    std::array<typename Model::State, 3> slice;
    slice.fill({g, u});
    // Too much momentum at one node, but a recoverable average.
    slice[0].fluid[0] = 1;
    ASSERT_FALSE(valencia::admissible(g, slice[0].fluid, p.gamma));
    typename Model::template Limiter<1, 3> limiter;
    ASSERT_TRUE(limiter.prepare(slice, p));
    EXPECT_EQ(limiter.stats.predictorRescales, 1u);
    for (auto const &node : slice) {
        EXPECT_TRUE(valencia::admissible(g, node.fluid, p.gamma));
        EXPECT_EQ(node.geometry, g);
    }
    for (std::size_t f = 0; f < u.size(); ++f) {
        double const mean = (slice[0].fluid[f] + 4 * slice[1].fluid[f] + slice[2].fluid[f]) / 6;
        EXPECT_NEAR(mean, f == 0 ? 1. / 6 : u[f], 1e-14) << f;
    }
    for (auto &node : slice) {
        node.fluid[0] = 1;
    }
    EXPECT_FALSE(limiter.prepare(slice, p));
}

TEST(ValenciaShock, ContractsPredictorOnlyAboutAnAdmissibleMean) {
    checkPrediction<valencia::Coupled>();
    checkPrediction<grmhd::Coupled>();
}

template <class Model>
void checkRescaling() {
    typename Model::Parameters p;
    using Element = std::array<typename Model::State, 3>;
    std::array<Element, 1> elements{};
    std::array<Element, 6> scratch{};
    auto const g = fo_ccz4::minkowski();
    auto const u = fluid<Model>(g, p.gamma, 1, 0.1, 0, {0.1, 0, 0});
    auto &nodes = elements[0];
    nodes.fill({g, u});
    nodes[0].fluid[mass] = -0.5;
    typename Model::template Limiter<1, 3> limiter;
    EXPECT_THROW(limiter.finish(elements, scratch, 1, p, true), std::domain_error);
    limiter.finish(elements, scratch, 1, p, false);
    EXPECT_EQ(limiter.stats.rescaledCells, 1u);
    for (auto const &node : nodes) {
        EXPECT_TRUE(valencia::admissible(g, node.fluid, p.gamma));
        EXPECT_EQ(node.geometry, g);
    }
    for (std::size_t f = 0; f < u.size(); ++f) {
        double const mean = (nodes[0].fluid[f] + 4 * nodes[1].fluid[f] + nodes[2].fluid[f]) / 6;
        EXPECT_NEAR(mean, f == mass ? 0.75 : u[f], 1e-14);
    }
    for (auto &node : nodes) {
        node.fluid[mass] = -1;
    }
    EXPECT_THROW(limiter.finish(elements, scratch, 1, p, false), std::domain_error);
}

TEST(ValenciaShock, RescalingPreservesLobattoMeanAndRejectsInvalidMean) {
    checkRescaling<valencia::Coupled>();
    checkRescaling<grmhd::Coupled>();
}

template <int N, class Model>
double smoothError(int width) {
    typename Model::Parameters p;
    p.fixedMetric = true;
    fo_ccz4::Dg<1, N, Model> grid(width, p);
    auto const g = fo_ccz4::minkowski();
    auto const rho = [](double x) { return 1 + 0.04 * std::sin(2 * std::numbers::pi * x); };
    constexpr double speed = 0.3;
    grid.initialize([&](auto const &x) {
        return typename Model::State{g, fluid<Model>(g, p.gamma, rho(x[0]), 0.25, speed, {0.5, 0, 0})};
    });
    constexpr double time = 0.125;
    int const steps = 4 * width;
    for (int i = 0; i < steps; ++i) {
        grid.step(time / steps);
    }
    EXPECT_EQ(grid.statistics().limitedCells, 0u);
    EXPECT_EQ(grid.statistics().rescaledCells, 0u);
    double error = 0;
    grid.forEachNode([&](auto const &x, auto const &u, double w) {
        typename Model::Point const gas(u.geometry, u.fluid, p.gamma);
        error += w * std::abs(gas.primitive.rho - rho(x[0] - speed * time));
    });
    return error;
}

TEST(ValenciaShock, SmoothEntropyWavesStayHighOrder) {
    double const gas = smoothError<3, valencia::Coupled>(16);
    double const mhd = smoothError<4, grmhd::Coupled>(16);
    EXPECT_LT((smoothError<3, valencia::Coupled>(32)), 0.20 * gas);
    EXPECT_LT((smoothError<4, grmhd::Coupled>(32)), 0.12 * mhd);
}

TEST(ValenciaShock, BalanceKeepsAppliedSource) {
    valencia::Coupled::Parameters p;
    p.fixedMetric = true;
    fo_ccz4::Dg<1, 3, valencia::Coupled> grid(4, p);
    auto const g = fo_ccz4::minkowski();
    auto equilibrium = [&](auto const &) {
        return valencia::State{g, valencia::fromPrimitive(g, {1., {}, 0.1}, p.gamma)};
    };
    grid.initialize(equilibrium);
    grid.stepBalanced(0.01, equilibrium, [](std::size_t, int, int, auto const &, auto &rate) {
        rate.fluid[mass] += 0.01;
    });
    grid.forEachNode([](auto const &, auto const &u, double) {
        EXPECT_NEAR(u.fluid[mass], 1.0001, 1e-14);
    });
}

// A smooth entropy wave in flat spacetime with a nonuniform coordinate
// X(x). The metric derivative gives a nonzero momentum source. Uniform
// physical velocity, pressure and longitudinal B solve the mapped system.
template <class Model>
double mappedWaveError(int width) {
    typename Model::Parameters p;
    p.fixedMetric = true;
    fo_ccz4::Dg<1, 3, Model> grid(width, p);
    constexpr double k = 2 * std::numbers::pi, speed = 0.3, time = 0.125;
    auto physical = [](double x) { return x + 0.1 * std::sin(k * x) / k; };
    auto jacobian = [](double x) { return 1 + 0.1 * std::cos(k * x); };
    auto density = [&](double x, double t) {
        return 1 + 0.04 * std::sin(k * (physical(x) - speed * t));
    };
    auto state = [&](double x, double rho) {
        double const j = jacobian(x);
        fo_ccz4::AdmData adm;
        adm.spatial[0] = j * j;
        adm.dSpatial[0][0] = -0.2 * k * j * std::sin(k * x);
        auto const g = fo_ccz4::fromAdm(adm);
        return typename Model::State{g,
            fluid<Model>(g, p.gamma, rho, 0.25, speed / j, {0.5 / j, 0, 0})};
    };
    grid.initialize([&](auto const &x) { return state(x[0], density(x[0], 0)); });
    auto equilibrium = [&](auto const &x) { return state(x[0], 1.); };
    int const steps = 4 * width;
    for (int i = 0; i < steps; ++i) {
        grid.stepBalanced(time / steps, equilibrium);
    }
    EXPECT_EQ(grid.statistics().limitedCells, 0u);
    EXPECT_EQ(grid.statistics().predictorRescales, 0u);
    double error = 0;
    grid.forEachNode([&](auto const &x, auto const &u, double w) {
        typename Model::Point const gas(u.geometry, u.fluid, p.gamma);
        error += w * jacobian(x[0]) * std::abs(gas.primitive.rho - density(x[0], time));
    });
    return error;
}

template <class Model>
void mappedConvergence(std::string const &model) {
    double previous = mappedWaveError<Model>(32);
    for (int width : {64, 128}) {
        double const error = mappedWaveError<Model>(width);
        double const order = std::log2(previous / error);
        testing::Test::RecordProperty(model + "_order_" + std::to_string(width), std::to_string(order));
        EXPECT_GT(order, 2.7) << model << " width " << width;
        previous = error;
    }
}

TEST(ValenciaShock, BalancedMappedEntropyWavesConvergeAtThirdOrder) {
    mappedConvergence<valencia::Coupled>("GRHD");
    mappedConvergence<grmhd::Coupled>("GRMHD");
}

template <int N, class Model>
void atmosphereBudget() {
    typename Model::Parameters p;
    p.fixedMetric = true;
    p.gamma = 1.5;
    p.atmosphere.density = 0.01;
    p.atmosphere.pressure = 0.005;
    fo_ccz4::Dg<1, N, Model> grid(cells, p);
    auto g = fo_ccz4::minkowski();
    g[fo_ccz4::logPhi] = std::log(0.5); // sqrt(gamma)=8, coordinate volume=1
    auto const left = fluid<Model>(g, p.gamma, 0.08, 0.04, 0, {0.01, 0, 0});
    auto const right = fluid<Model>(g, p.gamma, 0.001, 0.0005, 0, {0.01, 0, 0});
    initializeTube(grid, g, left, right);
    auto const &stats = grid.statistics();
    EXPECT_EQ(stats.atmosphereResets, static_cast<std::size_t>(N * cells / 2));
    EXPECT_NEAR(stats.massChange, 4 * (0.01 - 0.001), 2e-14);
    EXPECT_NEAR(stats.energyChange, 4 * (0.005 - 0.0005) / (p.gamma - 1), 2e-14);
    for (int i = 0; i < 6; ++i) {
        grid.step(grid.stableStep(0.15));
    }
    double m = 0, energy = 0;
    grid.forEachNode([&](auto const &, auto const &u, double w) {
        typename Model::Point const gas(u.geometry, u.fluid, p.gamma);
        EXPECT_GE(gas.primitive.rho, p.atmosphere.density - 1e-13);
        EXPECT_GE(gas.primitive.pressure, p.atmosphere.pressure - 1e-13);
        if constexpr (magnetized<Model>) {
            EXPECT_NEAR(u.fluid[grmhd::magnetic], 0.08, 1e-13);
        }
        m += w * u.fluid[mass];
        energy += w * u.fluid[tau];
    });
    EXPECT_EQ(stats.limitedCells > 0, N > 1);
    EXPECT_NEAR(m - stats.massChange, 0.5 * (left[mass] + right[mass]), 2e-13);
    EXPECT_NEAR(energy - stats.energyChange, 0.5 * (left[tau] + right[tau]), 2e-13);
}

TEST(ValenciaShock, AtmosphereBudgetIncludesInitializationAndEvolution) {
    atmosphereBudget<1, valencia::Coupled>();
    atmosphereBudget<1, grmhd::Coupled>();
    atmosphereBudget<3, valencia::Coupled>();
    atmosphereBudget<4, grmhd::Coupled>();
}

// The metric responds to the floored matter. Vary both directions so
// the face buffers, the periodic seams and both subcell strides are used.
template <class Model>
void evolvingAtmosphere() {
    typename Model::Parameters p;
    p.atmosphere = {1e-4, 1e-5};
    fo_ccz4::Dg<2, 3, Model> grid(6, p);
    auto const g = fo_ccz4::minkowski();
    grid.initialize([&](auto const &x) {
        double const rho = x[0] + x[1] < 1 ? 1e-3 : 1e-7;
        return typename Model::State{g, fluid<Model>(g, p.gamma, rho, 0.1 * rho, 0, {0.001, 0, 0})};
    });
    double initial = -grid.statistics().massChange;
    grid.forEachNode([&](auto const &, auto const &u, double w) { initial += w * u.fluid[mass]; });
    grid.step(grid.stableStep(0.1));
    grid.step(grid.stableStep(0.1));
    EXPECT_GT(grid.statistics().limitedCells, 0u);
    EXPECT_GT(grid.statistics().atmosphereResets, 0u);
    double final = -grid.statistics().massChange;
    grid.forEachNode([&](auto const &, auto const &u, double w) {
        EXPECT_TRUE(valencia::admissible(u.geometry, u.fluid, p.gamma));
        EXPECT_GT(std::abs(u.geometry[fo_ccz4::K]), 1e-9);
        final += w * u.fluid[mass];
    });
    EXPECT_NEAR(final, initial, 1e-16);
}

TEST(ValenciaShock, CoupledSpacetimeRespondsToTwoDimensionalAtmosphere) {
    evolvingAtmosphere<valencia::Coupled>();
    evolvingAtmosphere<grmhd::Coupled>();
}

} // namespace
