#include <array>
#include <cmath>
#include <cstddef>
#include <stdexcept>
#include <utility>

#include <gtest/gtest.h>

#include "mcfld/core.hpp"

namespace {

using namespace mcfld;

Config subcycleCase(Boundary boundary, int roots = 2, int depth = 1) {
    Config c;
    c.nx = c.ny = c.nz = roots;
    c.length = make<Length>(2.);
    c.lightSpeed = make<Velocity>(10.);
    c.amrLevels = depth;
    c.subcycle = true;
    c.hydro = true;
    c.boundary = boundary;
    return c;
}

// Repeatedly refine the corner touching the three low boundaries.
Grid nestedGrid(Config const& c) {
    auto leaves = uniformlyRooted(c.nx);
    for (int level = 1; level <= c.amrLevels; ++level) {
        leaves.front().level = level;
        for (int octant = 1; octant < 8; ++octant) {
            leaves.push_back({{octant & 1, (octant >> 1) & 1, octant >> 2}, level});
        }
    }
    Grid grid(
        c, LeafMesh::build(c.nx, c.boundary == Boundary::periodic, std::move(leaves), c.maxCells));
    for (std::size_t i = 0; i < grid.size(); ++i) {
        grid.gas[i].density = make<Density>(1.);
        grid.gas[i].energy = grid.gas[i].thermalEnergy = make<EnergyDensity>(1.);
        grid.diffusion[i] = 1;
        grid.radiation[i] = make<EnergyDensity>(.5);
    }
    return grid;
}

void setVelocity(Conserved& gas, double u) {
    auto const velocity = make<Velocity>(u);
    gas.momentum[0] = gas.density * velocity;
    gas.energy = gas.thermalEnergy + .5 * gas.density * velocity * velocity;
}

TEST(McfldSubcycle, RootCflAndActualLeafStepCount) {
    auto c = subcycleCase(Boundary::reflecting, 2, 2);
    auto grid = nestedGrid(c);
    ASSERT_EQ(grid.size(), 7u + 7u + 8u);
    auto const dt = hydroTimeStep(grid, c);
    double const acoustic = std::sqrt(c.gamma * (c.gamma - 1.) + 2. / 9.);
    EXPECT_NEAR(dt.value(), c.cfl / (3. * acoustic), 1.e-14);
    Diagnostics d;
    hydroStep(grid, c, dt, d);
    EXPECT_EQ(d.hydroLeafSteps, 7u + 2u * 7u + 4u * 8u);
    for (std::size_t i = 0; i < grid.size(); ++i) {
        EXPECT_NEAR(grid.gas[i].density.value(), 1., 1.e-14);
        EXPECT_NEAR(pressure(grid.gas[i], c.gamma).value(), c.gamma - 1., 1.e-14);
        EXPECT_NEAR(grid.radiation[i].value(), .5, 1.e-14);
    }
    c.subcycle = false;
    auto const fineDt = hydroTimeStep(grid, c);
    EXPECT_NEAR(fineDt.value(), .25 * dt.value(), 1.e-14);
    hydroStep(grid, c, fineDt, d);
    EXPECT_EQ(d.hydroLeafSteps, 53u + grid.size());
}

void perturb(Grid& grid) {
    for (std::size_t i = 0; i < grid.size(); ++i) {
        auto const center = grid.center(i);
        auto& gas = grid.gas[i];
        gas.density = make<Density>(1. + .1 * center[0].value());
        gas.thermalEnergy = make<EnergyDensity>(1. + .2 * center[1].value());
        grid.radiation[i] = make<EnergyDensity>(.2 + .1 * center[2].value());
        setVelocity(gas, .08 * (center[0].value() - 1.));
    }
}

TEST(McfldSubcycle, ClippedApertureRefluxConservesMassMomentumAndCombinedEnergy) {
    for (bool subcycle : {false, true}) {
        auto c = subcycleCase(Boundary::periodic);
        c.subcycle = subcycle;
        c.subcellInterface = true;
        auto grid = nestedGrid(c);
        perturb(grid);
        size_t coarse = grid.size();
        for (size_t i = 0; i < grid.size(); ++i) {
            bool const fine = grid.level(i) == 1;
            auto& r = grid.diffusionRegion[i];
            r.fraction = fine ? .5 : 1.;
            r.cut = fine;
            r.plane = cut_cell::Plane({1., 0., 0.}, grid.center(i)[0]);
            r.centroid = fine ? cut_cell::centroid(diffusionPolyhedron(grid, i)) : grid.center(i);
            if (grid.adjacent(i, 1, -1).size() == 4) coarse = i;
        }
        ASSERT_LT(coarse, grid.size());
        EXPECT_DOUBLE_EQ(sharedDiffusionArea(grid, c, coarse, 1, -1).value(), .5);
        auto totals = [&]() {
            std::array<double, 5> sum{};
            for (size_t i = 0; i < grid.size(); ++i) {
                auto const volume = grid.cellVolume(i);
                auto const& gas = grid.gas[i];
                sum[0] += (volume * gas.density).value();
                sum[1] += (volume * (gas.energy +
                    diffusionFraction(grid, i) * grid.radiation[i])).value();
                for (int j = 0; j < 3; ++j) sum[j + 2] += (volume * gas.momentum[j]).value();
            }
            return sum;
        };
        auto const before = totals();
        Diagnostics d;
        hydroStep(grid, c, make<Time>(.01), d);
        EXPECT_EQ(d.hydroLeafSteps, subcycle ? 23u : 15u);
        auto const after = totals();
        for (size_t k = 0; k < before.size(); ++k)
            EXPECT_NEAR(before[k], after[k], 2.e-13);
    }
}

TEST(McfldSubcycle, FullyRefinedRootMatchesTwoSynchronizedRkSteps) {
    auto c = subcycleCase(Boundary::periodic, 1);
    auto grid = nestedGrid(c);
    perturb(grid);
    auto reference = grid;
    Diagnostics d, synchronized;
    auto const dt = make<Time>(.06);
    hydroStep(grid, c, dt, d);
    c.subcycle = false;
    hydroStep(reference, c, .5 * dt, synchronized);
    hydroStep(reference, c, .5 * dt, synchronized);
    EXPECT_EQ(d.hydroLeafSteps, 16u);
    for (std::size_t i = 0; i < grid.size(); ++i) {
        auto const& expected = reference.gas[i];
        EXPECT_NEAR(grid.gas[i].density.value(), expected.density.value(), 1.e-13);
        EXPECT_NEAR(grid.gas[i].energy.value(), expected.energy.value(), 1.e-13);
        EXPECT_NEAR(grid.radiation[i].value(), reference.radiation[i].value(), 1.e-13);
        for (int axis = 0; axis < 3; ++axis) {
            EXPECT_NEAR(
                grid.gas[i].momentum[axis].value(), expected.momentum[axis].value(), 1.e-13);
        }
    }
}

TEST(McfldSubcycle, PeriodicRefluxConservesMassMomentumAndCombinedEnergy) {
    auto const c = subcycleCase(Boundary::periodic, 2, 2);
    auto grid = nestedGrid(c);
    perturb(grid);
    auto totals = [&]() {
        std::array<double, 5> sum{};
        for (std::size_t i = 0; i < grid.size(); ++i) {
            auto const volume = grid.cellVolume(i);
            auto const& gas = grid.gas[i];
            sum[0] += (volume * gas.density).value();
            sum[1] += (volume * (gas.energy + grid.radiation[i])).value();
            for (int axis = 0; axis < 3; ++axis) {
                sum[2 + axis] += (volume * gas.momentum[axis]).value();
            }
        }
        return sum;
    };
    std::size_t expected = 0;
    for (std::size_t i = 0; i < grid.size(); ++i) {
        expected += 1u << grid.level(i);
    }
    auto const before = totals();
    auto const density = grid.gas.front().density;
    Diagnostics d;
    for (int step = 0; step < 3; ++step) {
        hydroStep(grid, c, make<Time>(.02), d);
    }
    auto const after = totals();
    EXPECT_EQ(d.hydroLeafSteps, 3 * expected);
    EXPECT_NE(grid.gas.front().density.value(), density.value());
    for (std::size_t k = 0; k < after.size(); ++k) {
        EXPECT_NEAR(after[k], before[k], 2.e-13);
    }
    EXPECT_EQ(d.externalWork.value(), 0.);
    EXPECT_EQ(d.escapedGas.value(), 0.);
}

TEST(McfldSubcycle, FineFluxesReplaceCoarsePredictionOnBothSides) {
    auto c = subcycleCase(Boundary::periodic);
    c.hydro = false;
    auto grid = nestedGrid(c);
    for (std::size_t i = 0; i < grid.size(); ++i) {
        setVelocity(grid.gas[i], .5);
        grid.radiation[i] =
            make<EnergyDensity>(grid.level(i) ? (grid.coordinates(i)[0] == 0 ? 3. : 2.) : 1.);
    }
    Diagnostics d;
    hydroStep(grid, c, make<Time>(.2), d);
    // The four strips through the corner each see two fine cells (a,b)
    // followed by a single coarse cell. Constant positive velocity reduces
    // Rusanov to upwind flux. Both fine half-steps have Courant number .1.
    double a = 3., b = 2.;
    for (int step = 0; step < 2; ++step) {
        double const coarse = 1. + .05 * step;
        double const aEuler = a + .1 * (coarse - a);
        double const bEuler = b + .1 * (a - b);
        a = .5 * (a + aEuler + .1 * (coarse + .05 - aEuler));
        b = .5 * (b + bEuler + .1 * (aEuler - bEuler));
    }
    for (std::size_t i = 0; i < grid.size(); ++i) {
        auto const x = grid.coordinates(i)[0];
        double const expected = grid.level(i) ?
            (x == 0 ? a : b) :
            (i == grid.index(1, 0, 0) ? 1. + .5 * (5. - a - b) : 1.);
        EXPECT_NEAR(grid.radiation[i].value(), expected, 2.e-14);
    }
    EXPECT_EQ(d.externalWork.value(), 0.);
    EXPECT_EQ(d.hydroLeafSteps, 23u);
}

TEST(McfldSubcycle, PrescribedFlowAccountsForFineStagePressureWorkOnce) {
    auto c = subcycleCase(Boundary::periodic);
    c.hydro = false;
    auto grid = nestedGrid(c);
    for (std::size_t i = 0; i < grid.size(); ++i) {
        if (grid.level(i)) {
            setVelocity(grid.gas[i], grid.coordinates(i)[0] ? .1 : -.1);
            grid.radiation[i] = make<EnergyDensity>(1.);
        }
    }
    auto const initial = totalEnergy(grid);
    auto const gas = grid.gas;
    Diagnostics d;
    hydroStep(grid, c, make<Time>(.01), d);
    EXPECT_TRUE(grid.gas == gas);
    EXPECT_GT(d.externalWork.value(), 0.);
    EXPECT_NEAR((totalEnergy(grid) + d.externalWork - initial).value(), 0., 1.e-13);
}

TEST(McfldSubcycle, OpenBoundariesAccumulateAcceptedGasEscape) {
    auto const c = subcycleCase(Boundary::outflow);
    auto grid = nestedGrid(c);
    perturb(grid);
    for (std::size_t i = 0; i < grid.size(); ++i) {
        grid.diffusion[i] = 0;
        grid.radiation[i] = EnergyDensity{};
    }
    auto const initial = totalEnergy(grid);
    Diagnostics d;
    hydroStep(grid, c, make<Time>(.02), d);
    EXPECT_GT(d.escapedGas.value(), 0.);
    EXPECT_NEAR((totalEnergy(grid) + d.escapedGas - initial).value(), 0., 1.e-13);
}

TEST(McfldSubcycle, FailedSecondFineStepRollsBackFirstStepAndDiagnostics) {
    auto c = subcycleCase(Boundary::periodic, 1);
    c.hydro = false;
    auto grid = nestedGrid(c);
    for (std::size_t i = 0; i < grid.size(); ++i) {
        setVelocity(grid.gas[i], .5);
        grid.radiation[i] = make<EnergyDensity>(grid.coordinates(i)[0] ? 1. : 3.);
    }
    // On the two-cell periodic stencil, Courant 1.25 amplifies the initial
    // contrast by 1.625 per RK step. The first endpoint stays positive, but
    // the next Euler predictor gives 2 - 1.5*1.625 < 0.
    auto control = grid;
    auto sync = c;
    sync.subcycle = false;
    Diagnostics controlDiagnostics;
    hydroStep(control, sync, make<Time>(2.5), controlDiagnostics);
    EXPECT_NEAR(control.radiation.front().value(), 3.625, 1.e-14);

    auto const gas = grid.gas;
    auto const radiation = grid.radiation;
    Diagnostics d;
    d.hydroLeafSteps = 19;
    d.externalWork = make<Energy>(.35);
    EXPECT_THROW(hydroStep(grid, c, make<Time>(5.), d), std::runtime_error);
    EXPECT_TRUE(grid.gas == gas);
    EXPECT_TRUE(grid.radiation == radiation);
    EXPECT_EQ(d.hydroLeafSteps, 19u);
    EXPECT_EQ(d.externalWork.value(), .35);
}

}    // namespace
