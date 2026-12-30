#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <stdexcept>
#include <utility>

#include <gtest/gtest.h>

#include "mcfld/core.hpp"
#include "mcfld/run_time.hpp"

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

TEST(McfldClock, SphereStopsAtFullStepIncludingRestart) {
    Time const crossing = make<Length>(1.e10) / physical_constants::lightSpeed;
    Time const limit = .05 * crossing;
    Time const end = 10. * crossing;
    Time time{};
    RunTime timeline;
    for (std::size_t i = 0; i < 200; ++i) {
        if (i == 100) {
            timeline = RunTime::resume(time, i, end, limit, false);
        }
        ASSERT_LT(time, end);
        auto const step = timeline.step(time, i, end, limit, false);
        EXPECT_EQ(step.dt, limit);
        time = step.next;
    }
    EXPECT_EQ(time, end);

    // A legacy checkpoint at step 200 can precede the requested end by
    // more than the original snap tolerance even after all 200 full steps.
    Time legacy{};
    for (std::size_t i = 0; i < 200; ++i) {
        legacy += limit;
    }
    RunTime::resume(legacy, 200, end, limit, false);
    EXPECT_EQ(legacy, end);
}

TEST(McfldClock, FractionalEndpointAndOffGridRestart) {
    Time const crossing = make<Length>(1.e10) / physical_constants::lightSpeed;
    Time const limit = .05 * crossing;
    Time const end = 10.025 * crossing;
    Time const before = 200. * limit;
    auto const last = RunTime{}.step(before, 200, end, limit, false);
    EXPECT_EQ(last.dt, end - before);
    EXPECT_EQ(last.next, end);

    Time saved = 10. * crossing;
    auto const resumed = RunTime::resume(saved, 200, end, limit, false);
    EXPECT_EQ(resumed.step(saved, 200, end, limit, false).dt, last.dt);

    Time time = last.next;
    Time const extended = 10.1 * crossing;
    auto const timeline = RunTime::resume(time, 201, extended, limit, false);
    auto const full = timeline.step(time, 201, extended, limit, false);
    EXPECT_EQ(full.dt, limit);
    EXPECT_EQ(full.next, end + limit);
    auto const tail = timeline.step(full.next, 202, extended, limit, false);
    EXPECT_EQ(tail.dt, extended - full.next);
    EXPECT_EQ(tail.next, extended);

    // A small, resolved fraction must not disappear into a broad snap window.
    Time const tiny = before + 1.e-10 * limit;
    auto const step = RunTime{}.step(199. * limit, 199, tiny, limit, false);
    EXPECT_EQ(step.next, before);
    EXPECT_EQ(RunTime{}.step(before, 200, tiny, limit, false).dt, tiny - before);
}

TEST(McfldClock, LegacyClockMatchesScalarAdditionAcrossExponentChanges) {
    for (double value : {.1, 1.25, 0x1.0000000000001p0, 0x1.fffffffffffffp-1}) {
        Time const limit = make<Time>(value);
        Time time{};
        for (std::size_t n = 1; n <= 4096; ++n) {
            time += limit;
            if (n < 32 || n % 137 == 0 || (n & (n - 1)) == 0) {
                EXPECT_EQ(legacyRunTime(n, limit), time);
            }
        }
    }
}

TEST(McfldClock, LegacySphereRestartAtStep300EndsAtStep400) {
    Time const crossing = make<Length>(1.e10) / physical_constants::lightSpeed;
    Time const limit = .05 * crossing;
    Time const end = 20. * crossing;
    Time time{};
    for (int i = 0; i < 300; ++i) {
        time += limit;
    }
    // A genuine partial endpoint only one representable value earlier
    // must not be mistaken for the historical accumulation.
    Time const partial = units::nextafter(time, Time{});
    Time saved = partial;
    RunTime::resume(saved, 300, end, limit, false);
    EXPECT_EQ(saved, partial);

    auto const timeline = RunTime::resume(time, 300, end, limit, false);
    EXPECT_EQ(time, 300. * limit);
    for (std::size_t i = 300; i < 400; ++i) {
        ASSERT_LT(time, end);
        auto const step = timeline.step(time, i, end, limit, false);
        EXPECT_EQ(step.dt, limit);
        time = step.next;
    }
    EXPECT_EQ(time, end);
}

TEST(McfldClock, SecondRestartAfterFractionalEndpointPreservesTail) {
    Time const crossing = make<Length>(1.e10) / physical_constants::lightSpeed;
    Time const limit = .05 * crossing;
    Time const end = 10.15 * crossing;
    Time time = 10.025 * crossing;
    auto const direct = RunTime::resume(time, 201, end, limit, false);
    time = direct.step(time, 201, end, limit, false).next;
    Time saved = time;
    auto const resumed = RunTime::resume(saved, 202, end, limit, false);
    auto const full = direct.step(time, 202, end, limit, false);
    auto const replay = resumed.step(saved, 202, end, limit, false);
    ASSERT_EQ(full.dt, limit);
    EXPECT_EQ(replay.dt, full.dt);
    EXPECT_EQ(replay.next, full.next);
    auto const tail = direct.step(full.next, 203, end, limit, false);
    auto const final = resumed.step(replay.next, 203, end, limit, false);
    EXPECT_EQ(final.next, end);
    EXPECT_EQ(final.dt, tail.dt);
    EXPECT_NEAR(static_cast<double>(final.dt / limit), .5, 1.e-12);
}

TEST(McfldClock, HydroUsesCurrentCflBoundAfterRestart) {
    Time time = make<Time>(.25);
    Time const end = make<Time>(1.);
    auto const timeline = RunTime::resume(time, 4, end, make<Time>(.5), true);
    std::size_t steps = 4;
    for (double bound : {.125, .25, .0625, .5}) {
        Time const limit = make<Time>(bound);
        auto const step = timeline.step(time, steps++, end, limit, true);
        EXPECT_EQ(step.dt, std::min(limit, end - time));
        EXPECT_EQ(step.next, time + step.dt);
        time = step.next;
    }
    EXPECT_EQ(time, end);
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
