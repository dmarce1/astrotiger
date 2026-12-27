#include <algorithm>
#include <array>
#include <cmath>
#include <numbers>
#include <string>
#include <type_traits>

#include <gtest/gtest.h>

#include "ader.hpp"
#include "hydro_boundary.hpp"
#include "hyper_subgrid.hpp"
#include "options.hpp"
#include "runge_kutta.hpp"
#include "weno_species.hpp"

namespace {

struct WenoSpecies : testing::Test {
    std::string const saved = globalOptions.hydro.reconstruction;
    void SetUp() override {
        globalOptions.hydro.reconstruction = "weno";
    }
    void TearDown() override {
        globalOptions.hydro.reconstruction = saved;
    }
};

constexpr int width = 11;
using Row = std::array<double, width>;
using Gas = EulerStateHLLC<double, 1>;
using RK = Rk3Stage3<double>;

template <typename Method>
using SpeciesLine = HyperSubgrid<double, 1, width, 3, Method, EulerStateHLLC>;

Gas uniformFlow() {
    return Gas({.5, 1., 1.625, Gas::entropyTracer(1.5)});
}

TEST_F(WenoSpecies, FourthOrderReflectsPartialDensitiesAcrossBothWalls) {
    constexpr int n = 5;
    Box<2, int> const box(n);
    species::Field field;
    field.resize(2, n * n, kModeSize<2, 4, Degree::total>);
    forEach(box, [&](auto const& x) {
        auto const i = box.flatten(x);
        field.density[i] = .2 + .1 * x[1];
        field.density[i + field.cells] = 1. - field.density[i];
    });
    weno::speciesModes<2, 4, Degree::total, n>(field, 2, box, HydroBoundary{.reflectY = true});
    for (int const end : {0, n - 1}) {
        auto const ref = weno::reconstruct<double, 1, 4>([&](auto const& offset) {
            int const y = end + offset[0];
            return field.density[y < 0 ? -1 - y : y >= n ? 2 * n - 1 - y : y];
        }, 1. / n);
        EXPECT_NEAR(field.higher[end], ref[1], 1.e-14);
    }
}

// Independent two-species closure for smooth positive mixtures at rho = 1.
// The common correction distributes the residual in the local proportions.
std::array<double, 3> partial(Row const& x, int i) {
    auto const interpolate = [&](bool complement) {
        return weno::reconstruct<double, 1, 3>([&](auto const& p) {
            double const q = x[(width + i + p[0]) % width];
            return complement ? 1. - q : q;
        }, 1. / width);
    };
    auto q = interpolate(false);
    auto const r = interpolate(true);
    for (int m = 1; m < 3; ++m)
        q[m] -= q[0] * (q[m] + r[m]);
    return q;
}

template <typename Method>
void compareTransport() {
    SpeciesLine<Method> grid;
    grid.initialize([](auto const&) { return uniformFlow(); });
    grid.initializeSpecies(2, [](auto const& x, auto f) {
        f[0] = .4 + .19 * std::sin(2 * std::numbers::pi * x[0]);
        f[1] = 1 - f[0];
    });
    Row x;
    std::copy_n(grid.species().begin(), width, x.begin());
    auto const check = [&] {
        auto const q = grid.species();
        auto const modes = grid.speciesModes();
        for (int i = 0; i < width; ++i) {
            auto const p = partial(x, i);
            EXPECT_NEAR(q[i], p[0], 5.e-14);
            EXPECT_NEAR(q[width + i], 1. - p[0], 5.e-14);
            for (int m = 1; m < 3; ++m) {
                EXPECT_NEAR(modes[(m - 1) * width + i], p[m], 5.e-14);
                EXPECT_NEAR(modes[(m + 1) * width + i], -p[m], 5.e-14);
            }
        }
    };
    check();
    constexpr double dt = .04 / width;
    constexpr double courant = .5 * dt * width;
    for (int step = 0; step < 3; ++step) {
        Row const start = x;
        auto const update = [&](double w, double travel) {
            Row flux;
            for (int i = 0; i < width; ++i) {
                auto const q = partial(x, i);
                // For ADER average the upstream quadratic over the exact
                // swept interval [1 - 2*travel, 1]. RK uses its endpoint.
                flux[i] = q[0] + (1 - travel) * q[1] + (1 - travel) * (1 - 2 * travel) * q[2];
            }
            for (int i = 0; i < width; ++i) {
                double const increment = courant * (flux[(width + i - 1) % width] - flux[i]);
                x[i] = (1 - w) * start[i] + w * (x[i] + increment);
            }
        };
        grid.beginStep();
        if constexpr (std::is_same_v<Method, Ader>) {
            update(1., courant);
            grid.aderStep(dt);
        } else {
            int stage = 0;
            for (double const w : {1., .25, 2. / 3}) {
                update(w, 0.);
                grid.subStep(dt, stage++);
            }
            grid.endStep();
        }
        check();
    }
}

TEST_F(WenoSpecies, EveryRkStageUsesCurrentPartialMeans) {
    compareTransport<RK>();
}

TEST_F(WenoSpecies, AderReconstructsBeforeSpaceTimePrediction) {
    compareTransport<Ader>();
}

template <typename Method>
void checkBands() {
    SpeciesLine<Method> grid;
    grid.initialize([](auto const&) { return uniformFlow(); });
    grid.initializeSpecies(3);
    for (int step = 0; step < 3; ++step)
        grid.advanceHydro(0., .04 / width);
    auto const means = grid.species();
    auto const modes = grid.speciesModes();
    std::array<double, 3> masses{};
    for (int i = 0; i < width; ++i) {
        std::array<double, 3> total{};
        for (int s = 0; s < 3; ++s) {
            std::array<double, 3> q{means[s * width + i], modes[2 * s * width + i],
                modes[(2 * s + 1) * width + i]};
            masses[s] += q[0];
            EXPECT_GE(q[0], 0.);
            for (double const value : dgLegendre2Bernstein<double, 1, 3, Degree::total>(q))
                EXPECT_GE(value, -1.e-14);
            for (int k = 0; k < 3; ++k)
                total[k] += q[k];
        }
        for (int k = 0; k < 3; ++k)
            EXPECT_NEAR(total[k], grid.state().getDensity()[k][i], 3.e-14);
    }
    for (double const mass : masses)
        EXPECT_NEAR(mass, width / 3., 5.e-14);
}

TEST_F(WenoSpecies, DiscontinuousMixturesConserveMassAndCloseAtEveryMode) {
    checkBands<RK>();
    checkBands<Ader>();
}

TEST_F(WenoSpecies, PeriodicAndPhysicalSpeciesGhostMeans) {
    struct Wall {
        static bool physical(int d) {
            return d == 1;
        }
    };
    Box<2, int> const box(4);
    species::Field field;
    field.resize(2, 16, 6);
    for (int i = 0; i < 16; ++i) {
        field.density[i] = .25 + .01 * i;
        field.density[16 + i] = 1. - field.density[i];
    }
    std::ranges::fill(field.higher, 999.);
    weno::speciesModes<2, 3, Degree::total, 4>(field, 2, box, Wall{});
    auto const line = [&](bool wall) {
        return weno::reconstruct<double, 1, 3>([&](auto const& p) {
            int const j = wall ? std::max(0, p[0]) : 4 * ((4 + p[0]) % 4);
            return field.density[j];
        }, .25);
    };
    auto const modes = field.load<double, 6>(0, 0);
    EXPECT_EQ(modes[0], .25);
    EXPECT_NEAR(modes[1], line(true)[1], 1.e-15);
    EXPECT_NEAR(modes[2], line(false)[1], 1.e-15);
}

}    // namespace
