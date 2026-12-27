#include <array>
#include <cmath>
#include <cstddef>
#include <stdexcept>
#include <utility>

#include <gtest/gtest.h>

#include "mcfld/core.hpp"

namespace {

using namespace mcfld;

Config clockConfig() {
    Config c;
    c.nx = c.ny = c.nz = 2;
    c.amrLevels = 1;
    c.subcycle = true;
    c.length = make<Length>(2.);
    c.lightSpeed = make<Velocity>(1.);
    c.cv = make<SpecificHeat>(1.);
    c.radiationConstant = make<RadiationConstant>(1.);
    c.linearTolerance = 1.e-13;
    c.couplingTolerance = 1.e-10;
    c.mode = RadiationMode::diffusion;
    return c;
}

Grid clockGrid(Config const& c) {
    auto leaves = uniformlyRooted(2);
    leaves.erase(leaves.begin());
    for (auto const& child : uniformlyRooted(2))
        leaves.push_back({child.index, 1});
    Grid g(c, LeafMesh::build(2, false, std::move(leaves), c.maxCells));
    for (size_t i = 0; i < g.size(); ++i) {
        auto& gas = g.gas[i];
        gas.density = make<Density>(1.);
        gas.energy = gas.thermalEnergy = make<EnergyDensity>(1.);
        g.kappaScattering[i] = make<MassOpacity>(10.);
        g.radiation[i] = make<EnergyDensity>(1. + i / 16.);
    }
    return g;
}

// Independently integrate the fifteen-cell reflecting problem. Reconstruct
// contacts geometrically, without the production tree or its face queries.
using Values = std::array<double, 15>;

void referenceTick(Grid const& g, Values& field, bool sync) {
    std::array<Values, 15> matrix{};
    Values stage = field;
    for (size_t i = 0; i < field.size(); ++i) {
        double const h = g.level(i) ? .5 : 1.;
        matrix[i][i] = h * h * h;
        stage[i] *= matrix[i][i];
        for (size_t j = 0; j < i; ++j) {
            bool const coarse = !g.level(i) && !g.level(j);
            if (coarse && !sync)
                continue;
            double const distance = .5 * (h + (g.level(j) ? .5 : 1.));
            int contacts = 0;
            for (int d = 0; d < 3; ++d) {
                double const offset = std::abs((g.center(i)[d] - g.center(j)[d]).value());
                if (offset > distance) {
                    contacts = -10;
                    break;
                }
                contacts += offset == distance;
            }
            if (contacts != 1)
                continue;
            // Whole interval .4 s for coarse pairs, .2 s on all fine
            // subfaces. CN midpoint coefficient is half that duration.
            double const k = (coarse ? .2 : .1) * (coarse ? 1. : .25) / (30. * distance);
            matrix[i][i] += k;
            matrix[j][j] += k;
            matrix[i][j] = matrix[j][i] = -k;
        }
    }
    for (size_t i = 0; i < field.size(); ++i) {
        double const pivot = matrix[i][i];
        for (size_t k = i; k < field.size(); ++k)
            matrix[i][k] /= pivot;
        stage[i] /= pivot;
        for (size_t j = 0; j < field.size(); ++j) {
            if (j == i)
                continue;
            double const factor = matrix[j][i];
            for (size_t k = i; k < field.size(); ++k)
                matrix[j][k] -= factor * matrix[i][k];
            stage[j] -= factor * stage[i];
        }
    }
    for (size_t i = 0; i < field.size(); ++i)
        field[i] = 2. * stage[i] - field[i];
}

TEST(McfldClock, MixedFacesIntegrateExactlyOncePerFineTick) {
    auto c = clockConfig();
    auto g = clockGrid(c);
    Radiation radiation(c);
    radiation.initialize(g);
    Values expected;
    for (size_t i = 0; i < g.size(); ++i)
        expected[i] = g.radiation[i].value();
    referenceTick(g, expected, false);
    referenceTick(g, expected, true);
    Diagnostics d;
    auto const initial = totalEnergy(g);
    radiation.step(g, make<Time>(.4), d);
    EXPECT_EQ(d.diffusionLeafSteps, 7u + 2 * 8u);
    EXPECT_EQ(d.radiationSubsteps, 2);
    EXPECT_EQ(d.radiationRetries, 0);
    for (size_t i = 0; i < g.size(); ++i)
        EXPECT_NEAR(g.radiation[i].value(), expected[i], 2.e-12);
    EXPECT_NEAR((totalEnergy(g) - initial).value(), 0., 3.e-12);
}

TEST(McfldClock, ThermalRelaxationUsesEachLeafInterval) {
    auto c = clockConfig();
    auto g = clockGrid(c);
    for (size_t i = 0; i < g.size(); ++i) {
        g.radiation[i] = make<EnergyDensity>(.4);
        g.kappaAbsorption[i] = make<MassOpacity>(.8);
        // Isolate local thermal exchange to roundoff.
        g.kappaScattering[i] = make<MassOpacity>(1.e16);
    }
    Radiation radiation(c);
    radiation.initialize(g);
    Diagnostics d;
    radiation.step(g, make<Time>(.25), d);
    for (size_t i = 0; i < g.size(); ++i) {
        int const n = g.level(i) ? 2 : 1;
        double const dt = .25 / n;
        double u = 1., e = .4;
        for (int tick = 0; tick < n; ++tick) {
            double const a = .8 * dt / (1. + 2. * std::pow(u, 3) * .8 * dt);
            double const delta = a * (std::pow(u, 4) - e) / (1. + .5 * a);
            u -= delta;
            e += delta;
        }
        EXPECT_NEAR(g.gas[i].energy.value(), u, 1.e-12);
        EXPECT_NEAR(g.radiation[i].value(), e, 1.e-12);
    }
}

TEST(McfldClock, StiffCoarseSourceReplaysEarlierFineExchange) {
    auto c = clockConfig();
    c.radiationConstant *= 1.e-30;
    auto g = clockGrid(c);
    // The coarse cells first absorb at the second tick. Their negative
    // centered endpoint forces both ticks to replay with backward Euler.
    for (size_t i = 0; i < g.size(); ++i) {
        g.radiation[i] = make<EnergyDensity>(1.);
        g.kappaAbsorption[i] = make<MassOpacity>(g.level(i) ? .4 : 1.e5);
        g.kappaScattering[i] = make<MassOpacity>(1.e16);
    }
    Radiation radiation(c);
    radiation.initialize(g);
    Diagnostics d;
    auto const initial = totalEnergy(g);
    radiation.step(g, make<Time>(.25), d);
    EXPECT_EQ(d.radiationRetries, 1);
    EXPECT_EQ(d.radiationSubsteps, 2);
    EXPECT_EQ(d.stiffRadiationSteps, 2u);
    EXPECT_EQ(d.diffusionLeafSteps, 7u + 2 * 8u);
    for (size_t i = 0; i < g.size(); ++i) {
        double const expected = g.level(i) ? 1. / (1.05 * 1.05) : 1. / 25001.;
        EXPECT_NEAR(g.radiation[i].value(), expected, 1.e-12);
        EXPECT_NEAR(g.gas[i].energy.value(), 2. - expected, 1.e-12);
    }
    EXPECT_NEAR((totalEnergy(g) - initial).value(), 0., 3.e-12);
}

TEST(McfldClock, SubcycleRequiresAmrAndFollowsActualDepth) {
    auto c = clockConfig();
    c.amrLevels = 0;
    EXPECT_THROW(validateConfig(c), std::invalid_argument);
    c.amrLevels = 5;
    c.problem = "equilibrium";
    Grid g(c);
    initializeProblem(g, c);
    Radiation radiation(c);
    radiation.initialize(g);
    Diagnostics d;
    radiation.step(g, make<Time>(.01), d);
    EXPECT_EQ(d.radiationSubsteps, 1);
}

}    // namespace
