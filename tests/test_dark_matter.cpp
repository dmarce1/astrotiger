#include <algorithm>
#include <array>
#include <cfenv>
#include <cmath>
#include <cstddef>
#include <cstring>
#include <filesystem>
#include <limits>
#include <numbers>
#include <numeric>
#include <span>
#include <stdexcept>
#include <string>
#include <vector>

#include <H5Cpp.h>
#include <gtest/gtest.h>
#include <unistd.h>

#include "amr_particle_ids.hpp"
#include "dark_matter.hpp"
#include "dark_matter_detail.hpp"
#include "dark_matter_io.hpp"
#include "dark_matter_run.hpp"

namespace {

using dark_matter::Evolution;
using dark_matter::Particle;
using dark_matter::Particles;
using std::numbers::pi;

TEST(DarkMatter, ExactOrderedIdPairsAndWideFallback) {
    using amr::distributed::ParticleIds;
    constexpr std::size_t wide = std::size_t{1} << 32;
    constexpr std::size_t limit = std::size_t{1} << 53;
    constexpr std::array<std::size_t, 8> ids{0, 1, 7, 7 + (1 << 21), wide - 2, wide - 1,
        wide, limit - 1};
    ParticleIds writer;
    ParticleIds::Size size;
    std::vector<double> packet;
    for (auto id : ids) {
        size.add(id, 1);
        writer.append(packet, id);
        packet.push_back(-double(id));
    }
    EXPECT_EQ(size.words, packet.size());
    EXPECT_EQ(size.words, 2 * ids.size() - 3);
    EXPECT_THROW(writer.append(packet, limit), std::overflow_error);
    std::span<double const> in(packet);
    std::size_t i = 0;
    auto const check = [&](std::size_t id, auto row) {
        ASSERT_LT(i, ids.size());
        EXPECT_EQ(id, ids[i++]);
        EXPECT_EQ(row[0], -double(id));
    };
    ParticleIds::visit(in, 1, check, 4);
    ASSERT_EQ(i, 4u);
    ParticleIds::visit(in, 1, check);
    EXPECT_EQ(i, ids.size());
    auto const discard = [](std::size_t, auto) {};
    in = std::span(packet).first(2);
    EXPECT_THROW(ParticleIds::visit(in, 1, discard), std::runtime_error);
    in = packet;
    EXPECT_THROW(ParticleIds::visit(in, 1, discard, 1), std::runtime_error);
}

TEST(DarkMatter, SharedMassAndUnequalMassKicksAreBitwiseIdentical) {
    static_assert(sizeof(Particle) == 7 * sizeof(double));
    for (bool equal : {true, false}) {
        std::array bodies{Particle{{0.001, 0.7, 0.2}, {-0., -0.1, 0.2}, 0.001},
            Particle{{0.98, 0.5, 0.3}, {0.4, -0.2, -0.}, 0.001},
            Particle{{0.5, 0.5, 0.5}, {}, equal ? 0.001 : std::nextafter(0.001, 1.)}};
        dark_matter::ParticleBlock packed;
        packed.resize(bodies.size());
        for (std::size_t i = 0; i < bodies.size(); ++i)
            packed.put(i, bodies[i]);
        EXPECT_EQ(packed.bytes(), sizeof(double) * (1 + 6 * bodies.size() + !equal));
        Evolution a(bodies, 8, 1., 1.), b(packed, 8, 1., 1.);
        cosmology::State first{1., 0.}, second = first;
        for (int i = 0; i < 3; ++i) {
            auto actual = bodies;
            packed.extract(0, actual);
            EXPECT_EQ(std::memcmp(actual.data(), bodies.data(), bodies.size() * sizeof(Particle)), 0);
            EXPECT_EQ(a.potentialEnergy(), b.potentialEnergy());
            EXPECT_EQ(a.residual(), b.residual());
            EXPECT_EQ(a.advance({}, first, .01), b.advance({}, second, .01));
        }
    }
}

TEST(DarkMatter, PeriodicCornersAndCellCentersAddMassToExistingGas) {
    std::array bodies{Particle{{0, 0, 0}, {}, 3}, Particle{{0.75, 1.25, 0.25}, {}, 2}};
    Particles particles(bodies, 2);
    std::array<double, 64> density;
    density.fill(1.);
    particles.deposit(density, 4);
    for (int i = 0; i < 4; ++i) {
        for (int j = 0; j < 4; ++j) {
            for (int k = 0; k < 4; ++k) {
                bool const corner = i % 3 == 0 && j % 3 == 0 && k % 3 == 0;
                double const extra = i == 1 && j == 2 && k == 0 ? 16 : 0;
                EXPECT_EQ(density[(i * 4 + j) * 4 + k], 1 + 3 * corner + extra);
            }
        }
    }
    EXPECT_EQ(std::accumulate(density.begin(), density.end(), 0.) / 8, 8 + 5);
    EXPECT_THROW(particles.deposit(density, 8), std::invalid_argument);
}

TEST(DarkMatter, GatherSamplesOnlyNonzeroCorners) {
    using dark_matter::Vector;
    dark_matter::detail::Cloud const cloud(8, 4.);
    for (int mask = 0; mask < 8; ++mask) {
        Vector position{3.75, .25, .25};
        int count = 1;
        for (int d = 0; d < 3; ++d) {
            if (mask & (1 << d)) {
                position[d] += .125;
                count *= 2;
            }
        }
        int calls = 0;
        auto const force = cloud.stencil(position).gather([&](int, int, int) {
            ++calls;
            return Vector{1., 2., 3.};
        });
        EXPECT_EQ(calls, count);
        EXPECT_EQ(force, (Vector{1., 2., 3.}));
    }
}

TEST(DarkMatter, RejectsQuietNanBeforeAnOrderedComparison) {
    std::array bodies{Particle{{}, {}, 1.}};
    volatile double const invalid = std::numeric_limits<double>::quiet_NaN();
    std::fenv_t previous;
    ASSERT_EQ(std::feholdexcept(&previous), 0);
    EXPECT_THROW(dark_matter::validateRows(bodies, invalid), std::invalid_argument);
    bodies[0].position[1] = invalid;
    EXPECT_THROW(dark_matter::validateRows(bodies, 1), std::invalid_argument);
    bodies[0].position[1] = 0;
    bodies[0].mass = invalid;
    EXPECT_THROW(dark_matter::validateRows(bodies, 1), std::invalid_argument);
    int const flags = std::fetestexcept(FE_INVALID);
    EXPECT_EQ(std::fesetenv(&previous), 0);
    EXPECT_EQ(flags, 0);
}

TEST(DarkMatter, InvalidSourcesAreRejected) {
    std::array bodies{Particle{{0, 0, 0}, {}, 0}};
    EXPECT_THROW(Particles(bodies, 1), std::invalid_argument);
    bodies[0].mass = 1;
    bodies[0].position[2] = 1;
    EXPECT_THROW(Particles(bodies, 1), std::invalid_argument);
    bodies[0].position[2] = 0;
    bodies[0].momentum[0] = std::numeric_limits<double>::quiet_NaN();
    EXPECT_THROW(Particles(bodies, 1), std::invalid_argument);
    bodies[0].momentum[0] = 0;
    EXPECT_THROW(Evolution(bodies, 2, 1, 1), std::invalid_argument);
    EXPECT_THROW(Evolution(bodies, 8, 1, 1, 3), std::invalid_argument);
    EXPECT_THROW(Evolution({}, 4, 1, 1), std::invalid_argument);
}

TEST(DarkMatter, RejectsMissingOrMismatchedMeshBeforeGathering) {
    std::array bodies{Particle{{0.9, 0.95, 0.96}, {}, 1.}};
    Particles particles(bodies, 1);
    gravity::Solver field(4, 1, {.boundary = gravity::Boundary::periodic});
    EXPECT_THROW(particles.finishKick(field, 0.), std::logic_error);
    EXPECT_THROW(particles.stepLimit(1.), std::logic_error);
    std::array<double, 512> density{};
    particles.deposit(density, 8);
    EXPECT_THROW(particles.kickDrift(field, 0.1, 0.2), std::logic_error);
    EXPECT_THROW(particles.potentialEnergy(field), std::logic_error);
}

TEST(DarkMatter, ChangedPositionsAreCheckedBeforeMeshAccess) {
    std::array bodies{Particle{{.25, .5, .75}, {}, 1.}};
    Particles particles(bodies, 1.);
    gravity::Solver field(4, 1., {.boundary = gravity::Boundary::periodic});
    std::array<double, 64> density{};
    particles.deposit(density, 4);
    auto const prior = density;
    // The caller owns the span and can edit a position after construction.
    bodies[0].position[0] = 1.;
    EXPECT_THROW(particles.deposit(density, 4), std::invalid_argument);
    EXPECT_EQ(density, prior);
    EXPECT_THROW(particles.potentialEnergy(field), std::invalid_argument);
}

TEST(DarkMatter, NonfiniteIntervalsCannotChangeTheKickOrStepLimit) {
    std::array bodies{Particle{{.25, .5, .75}, {.5, 0., 0.}, 1.}};
    Particles particles(bodies, 1.);
    gravity::Solver field(4, 1., {.boundary = gravity::Boundary::periodic});
    std::array<double, 64> density{};
    particles.deposit(density, 4);
    field.solve(density);
    particles.finishKick(field, 0.);
    auto const prior = bodies;
    auto const dt = particles.stepLimit(1.);
    for (double invalid : {std::numeric_limits<double>::quiet_NaN(),
             std::numeric_limits<double>::infinity()}) {
        EXPECT_THROW(particles.finishKick(field, invalid), std::invalid_argument);
        EXPECT_THROW(particles.kickDrift(field, invalid, .1), std::invalid_argument);
        EXPECT_THROW(particles.kickDrift(field, .1, invalid), std::invalid_argument);
        EXPECT_EQ(bodies, prior);
        EXPECT_EQ(particles.stepLimit(1.), dt);
    }
}

TEST(DarkMatter, LargeMassFitsAfterCornerWeighting) {
    std::array bodies{Particle{{}, {}, 0x1p1020}};
    Particles particles(bodies, 1.);
    std::array<double, 64> density{};
    particles.deposit(density, 4);
    EXPECT_EQ(std::count(density.begin(), density.end(), 0x1p1023), 8);
    EXPECT_EQ(std::count(density.begin(), density.end(), 0.), 56);
}

TEST(DarkMatter, SubnormalInverseVolumePreservesFullAndSlabDensities) {
    // 1/V = (64/27) * 2^-1074. Rounding it to double first loses 15.625%.
    constexpr double length = 0x1.8p359;
    std::array bodies{Particle{{}, {}, 27 * 0x1p995}};
    std::array<double, 64> full{}, split{};
    Particles(bodies, length).deposit(full, 4);
    EXPECT_EQ(std::count(full.begin(), full.end(), 0x1p-76), 8);
    EXPECT_EQ(std::accumulate(full.begin(), full.end(), 0.), 0x1p-73);
    for (int first : {0, 2}) {
        auto slab = std::span(split).subspan(first * 16, 32);
        EXPECT_EQ(dark_matter::detail::depositPlanes(bodies, slab, 4, length, first, 2), 0x1p-76);
    }
    EXPECT_EQ(split, full);
}

TEST(DarkMatter, StepLimitRetainsRepresentableHighFrequencies) {
    gravity::Solver field(4, 1., {.boundary = gravity::Boundary::periodic});
    std::array<double, 64> density{};
    field.solve(density);
    std::array bodies{Particle{{.125, .125, .125}, {}, 0x1p1014}};
    Particles particles(bodies, 1.);
    particles.deposit(density, 4);
    particles.finishKick(field, 0.);
    EXPECT_DOUBLE_EQ(particles.stepLimit(2.), 0x1p-510 / (5 * std::sqrt(8 * pi)));
    bodies[0].momentum[1] = 0x1p1022;
    particles.finishKick(field, 0.);
    EXPECT_DOUBLE_EQ(particles.stepLimit(2.), 0x1p-1022 / 10);
}

TEST(DarkMatter, FractionallyShiftedFourierModeMatchesBothCloudTransfers) {
    constexpr int n = 8;
    constexpr double length = 3, h = length / n, constant = 0.5;
    constexpr double fraction = 0.25;
    std::vector<Particle> bodies;
    for (int i = 0; i < n; ++i) {
        double const x = (i + 0.5 + fraction) * h;
        double const mass = h * h * h * (1 + 0.25 * std::sin(2 * pi * x / length));
        for (int j = 0; j < n; ++j) {
            for (int k = 0; k < n; ++k) {
                bodies.push_back({{x, (j + 0.5) * h, (k + 0.5) * h}, {}, mass});
            }
        }
    }
    Particles particles(bodies, length);
    gravity::Solver field(n, length,
        {.boundary = gravity::Boundary::periodic,
            .gravitationalConstant = constant,
            .tolerance = 1.e-11});
    auto density = field.scalarSource();
    std::fill(density.begin(), density.end(), 0.);
    particles.deposit(density, n);
    field.solve(density);
    particles.finishKick(field, 1.);
    double const transfer = 1 - 2 * fraction * (1 - fraction) * (1 - std::cos(2 * pi / n));
    double const amplitude = 2 * pi * constant * 0.25 * h / std::tan(pi / n);
    for (auto const &body : bodies) {
        double const exact = amplitude * transfer * std::cos(2 * pi * body.position[0] / length);
        EXPECT_NEAR(body.momentum[0], exact, 3.e-10);
        EXPECT_NEAR(body.momentum[1], 0, 3.e-10);
        EXPECT_NEAR(body.momentum[2], 0, 3.e-10);
    }
}

TEST(DarkMatter, GatherMatchesIndividualForcesAcrossPeriodicSeams) {
    using dark_matter::Vector;
    constexpr int n = 8;
    double const hi = std::nextafter(1., 0.);
    // Smooth FMM pairs the fourth-order solve setting with sixth-order forces.
    constexpr auto periodic = gravity::Boundary::periodic;
    for (auto const &opts : {gravity::Options{.boundary = periodic, .order = 2},
             gravity::Options{.boundary = periodic, .order = 4},
             gravity::Options{.boundary = periodic, .order = 4, .method = gravity::Method::fmm,
                 .fmm = {.smooth = true}}}) {
        gravity::Solver field(n, 1., opts);
        auto density = field.scalarSource();
        for (std::size_t i = 0; i < density.size(); ++i)
            density[i] = 1. + std::sin(0.37 * i);
        field.solve(density);
        dark_matter::detail::Cloud const cloud(n, 1., field);
        for (Vector const x : {Vector{0., hi, .31}, Vector{hi, 0., hi},
                 Vector{.0625, .9375, .8125}, Vector{.23, .47, .81}}) {
            Vector reference{};
            cloud.visit(x, [&](int i, int j, int k, double w) {
                auto const g = field.acceleration(i, j, k);
                for (int d = 0; d < 3; ++d)
                    reference[d] += w * g[d];
            });
            EXPECT_EQ(cloud.acceleration(field, x), reference);
        }
    }
}

TEST(DarkMatter, SelfForceAndFreeStreamingThroughPeriodicSeams) {
    for (int order : {2, 4}) {
        std::array bodies{Particle{{0.997, 0.002, 0.19}, {0.5, -0.55, 0.1}, 1.e-3}};
        auto const initial = bodies.front();
        Evolution evolution(bodies, 8, 1, 1, order);
        cosmology::ScaleFactor const model{.initial = 0.75, .rate = 0.5};
        auto state = model.at(0);
        constexpr double dt = 0.02;
        ASSERT_EQ(evolution.advance(model, state, dt), dt);
        EXPECT_NEAR(state.a, 0.76, 1.e-15);
        for (int d = 0; d < 3; ++d) {
            double const x = initial.position[d] + dt * initial.momentum[d] / (0.75 * 0.76);
            EXPECT_NEAR(bodies[0].position[d], x - std::floor(x), 1.e-12);
            EXPECT_NEAR(bodies[0].momentum[d], initial.momentum[d], 1.e-12);
        }
    }
}

TEST(DarkMatter, CrossingLimitAndWrappingInBothDirections) {
    std::array bodies{Particle{{0.1, 0.5, 0.75}, {100, -100, 50}, 1}};
    Particles particles(bodies, 1);
    gravity::Solver field(8, 1, {.boundary = gravity::Boundary::periodic});
    auto density = field.scalarSource();
    std::fill(density.begin(), density.end(), 0.);
    particles.deposit(density, 8);
    field.solve(density);
    particles.finishKick(field, 0);
    EXPECT_LE(particles.stepLimit(1), 0.4 / (100 * 8));
    particles.kickDrift(field, 0, 0.125);
    EXPECT_NEAR(bodies[0].position[0], 0.6, 1.e-14);
    EXPECT_EQ(bodies[0].position[1], 0.);
    EXPECT_EQ(bodies[0].position[2], 0.);
}

TEST(DarkMatter, UnequalMassesAttractAndConserveMomentumAcrossTheBoundary) {
    for (int order : {2, 4}) {
        std::array bodies{
            Particle{{0.1, 0.36, 0.52}, {}, 0.01}, Particle{{0.9, 0.36, 0.52}, {}, 0.02}};
        auto const initial = bodies;
        Evolution evolution(bodies, 16, 1, 1, order);
        EXPECT_LT(evolution.potentialEnergy(), 0);
        cosmology::State state{1, 0};
        constexpr double dt = 1.e-3;
        for (int i = 0; i < 8; ++i) {
            ASSERT_EQ(evolution.advance({}, state, dt), dt);
        }
        EXPECT_LT(bodies[0].position[0], initial[0].position[0]);
        EXPECT_GT(bodies[1].position[0], initial[1].position[0]);
        for (int d = 0; d < 3; ++d) {
            double total = 0;
            for (auto &body : bodies) {
                total += body.mass * body.momentum[d];
                body.momentum[d] = -body.momentum[d];
            }
            EXPECT_NEAR(total, 0, 1.e-12);
        }
        for (int i = 0; i < 8; ++i) {
            ASSERT_EQ(evolution.advance({}, state, dt), dt);
        }
        for (int i = 0; i < 2; ++i) {
            for (int d = 0; d < 3; ++d) {
                EXPECT_NEAR(bodies[i].position[d], initial[i].position[d], 1.e-13);
                EXPECT_NEAR(bodies[i].momentum[d], 0, 1.e-13);
            }
        }
    }
}

TEST(DarkMatter, ConstantScaleRescalesBothKicksAndDrift) {
    std::array bodies{Particle{{0.25, 0.62, 0.98}, {0.2, -0.1, 0}, 0.001},
        Particle{{0.48, 0.61, 0.99}, {}, 0.003}};
    auto reference = bodies;
    // At a=2, drift for dt/4 and kick for dt/2. The a=1 system
    // therefore needs twice the gravitational constant over dt/4.
    Evolution scaled(bodies, 8, 1, 1), unscaled(reference, 8, 1, 2);
    cosmology::State first{2., 0.}, second{1., 0.};
    ASSERT_EQ(scaled.advance({.initial = 2}, first, 0.04), 0.04);
    ASSERT_EQ(unscaled.advance({}, second, 0.01), 0.01);
    ASSERT_LT(reference[1].momentum[0], 0.);
    EXPECT_EQ(bodies, reference);
}

TEST(DarkMatter, OffAxisKicksPreserveSpinAndBarycentricMotion) {
    std::array bodies{Particle{{.23, .52, .31}, {.1, -.2, .3}, .3},
        Particle{{.67, .46, .41}, {-.2, .4, -.3}, .2},
        Particle{{.32, .33, .37}, {.4, .3, .1}, .1}};
    auto const totals = [&] {
        std::array<double, 9> result{};
        for (auto const &body : bodies) {
            for (int i = 0; i < 3; ++i) {
                int const j = (i + 1) % 3, k = (i + 2) % 3;
                result[i] += body.mass * body.momentum[i];
                result[i + 3] += body.mass * body.position[i];
                result[i + 6] += body.mass * (body.position[j] * body.momentum[k] -
                    body.position[k] * body.momentum[j]);
            }
        }
        return result;
    };
    auto const initial = totals();
    Evolution evolution(bodies, 8, 1., 1.);
    cosmology::ScaleFactor const scale{.initial = .75, .rate = .5};
    auto state = scale.at(0);
    constexpr double dt = .001;
    for (int i = 0; i < 8; ++i) {
        ASSERT_EQ(evolution.advance(scale, state, dt), dt);
    }
    EXPECT_GT(std::abs(bodies[0].momentum[0] - .1), 1.e-4);
    auto const final = totals();
    double const drift = 8 * dt / (scale.initial * state.a);
    for (int d = 0; d < 3; ++d) {
        EXPECT_NEAR(final[d], initial[d], 2.e-15);
        EXPECT_NEAR(final[d + 3], initial[d + 3] + drift * initial[d], 2.e-15);
        EXPECT_NEAR(final[d + 6], initial[d + 6], 2.e-15);
    }
}

TEST(DarkMatter, ClosePairOffAxisHasNoTransverseSelfImpulse) {
    // The lever arm is much shorter than the distance from the box origin.
    constexpr double h = 0x1p-31;
    std::array bodies{Particle{{.8125, .7, .4}, {}, .3},
        Particle{{.8125 + h, .7 - 2 * h, .4 + h}, {}, .1}};
    Particles particles(bodies, 1.);
    gravity::Solver field(8, 1., {.boundary = gravity::Boundary::periodic});
    auto density = field.scalarSource();
    std::fill(density.begin(), density.end(), 0.);
    particles.deposit(density, 8);
    field.solve(density);
    particles.balance(field);
    particles.finishKick(field, 1.);
    auto const &p = bodies[0].momentum;
    double const scale = std::abs(p[0]);
    ASSERT_GT(scale, 0.);
    EXPECT_NEAR(p[0], p[2], 1.e-13 * scale);
    EXPECT_NEAR(-2 * p[0], p[1], 1.e-13 * scale);
    for (int d = 0; d < 3; ++d) {
        EXPECT_NEAR(3 * p[d], -bodies[1].momentum[d], 1.e-13 * scale);
    }
}

TEST(DarkMatter, EndpointMatchesSeparateBalanceAndKick) {
    constexpr int n = 8, capacity = n * n * n / 3;
    auto const compare = [&](int count, gravity::Method method, int order) {
        SCOPED_TRACE(::testing::Message() << count << " particles, order " << order);
        std::vector<Particle> expected(count);
        for (int i = 0; i < count; ++i) {
            expected[i] = {{(i % 8 + .5) / n, (i * 13 % 71) / 71., (i * 23 % 49) / 49.},
                {.01, -.02, .03}, (1. + i % 3) / count};
        }
        auto bodies = expected;
        Evolution run(bodies, n, 1., 1., order, method);
        Particles reference(expected, 1.);
        gravity::Solver field(n, 1., {.boundary = gravity::Boundary::periodic,
            .order = order, .gravitationalConstant = 1., .tolerance = 1.e-11, .method = method});
        auto const sync = [&](double kick) {
            auto density = field.scalarSource();
            std::fill(density.begin(), density.end(), 0.);
            reference.deposit(density, n);
            auto const result = field.solve(density);
            reference.balance(field);
            reference.finishKick(field, kick);
            EXPECT_EQ(bodies, expected);
            EXPECT_EQ(run.residual(), result.final.relativeResidual);
            EXPECT_EQ(run.potentialEnergy(), reference.potentialEnergy(field));
        };
        sync(0.);
        cosmology::ScaleFactor const model{.initial = .6, .hubbleConstant = .7};
        auto state = model.at(0.);
        for (int step = 0; step < 3; ++step) {
            auto const interval = model.step(state, 1., reference.stepLimit(1., state.a));
            double const first = model.advance(state, .5 * interval.physical).conformal;
            reference.kickDrift(field, first, interval.supercomoving);
            ASSERT_EQ(run.advance(model, state, 1.), interval.physical);
            EXPECT_EQ(state.a, interval.end.a);
            EXPECT_EQ(state.adot, interval.end.adot);
            sync(interval.conformal - first);
        }
    };
    for (int count : {capacity - 1, capacity, capacity + 1, 3 * capacity})
        compare(count, gravity::Method::multigrid, 2);
    compare(capacity + 1, gravity::Method::fmm, 4);
#ifdef OCTOII_GRAVITY_FFTW
    compare(capacity + 1, gravity::Method::fft, 6);
#endif
}

TEST(DarkMatter, LeapfrogIsSecondOrderInAnExpandingUniverse) {
    auto const evolve = [](int steps) {
        std::array bodies{Particle{{0.3, 0.51, 0.64}, {0.02, 0, 0}, 0.001},
            Particle{{0.54, 0.51, 0.64}, {}, 0.002}};
        Evolution evolution(bodies, 8, 1, 0.1);
        cosmology::ScaleFactor const scale{.initial = 0.8, .rate = 0.65};
        auto state = scale.at(0);
        double const dt = 0.12 / steps;
        for (int i = 0; i < steps; ++i) {
            EXPECT_EQ(evolution.advance(scale, state, dt), dt);
        }
        return bodies[0].position[0];
    };
    double const coarse = evolve(4), medium = evolve(8), fine = evolve(16);
    EXPECT_NEAR((coarse - medium) / (medium - fine), 4., 0.1);
}

// Before the first caustic in an Einstein-de Sitter universe the
// Zel'dovich solution is x = q + a D(q), p = a^2 adot D(q).
double planeWaveError(int n) {
    cosmology::ScaleFactor const scale{
        .initial = 0.5, .hubbleConstant = 1., .omegaMatter = 1., .omegaLambda = 0.};
    auto state = scale.at(0);
    double const mass = 3. / (8 * pi * n * n * n);    // H0 = G = L = 1.
    auto const displacement = [](double q) { return -0.04 * std::sin(2 * pi * q) / (2 * pi); };
    std::vector<Particle> bodies;
    bodies.reserve(n * n * n);
    for (int i = 0; i < n; ++i) {
        double const q = double(i) / n;
        double const x = q + state.a * displacement(q);
        double const p = state.a * state.a * state.adot * displacement(q);
        for (int j = 0; j < n; ++j) {
            for (int k = 0; k < n; ++k) {
                bodies.push_back({{x, (j + 0.5) / n, (k + 0.5) / n}, {p, 0, 0}, mass});
            }
        }
    }
    Evolution evolution(bodies, n, 1, 1);
    double const dt = (2. / 3.) * (1 - std::pow(state.a, 1.5)) / 16;
    for (int i = 0; i < 16; ++i) {
        EXPECT_EQ(evolution.advance(scale, state, dt), dt);
    }
    EXPECT_NEAR(state.a, 1., 1.e-11);
    double sum = 0, norm = 0;
    for (std::size_t i = 0; i < bodies.size(); ++i) {
        double const q = double(i / (n * n)) / n;
        double const exact = displacement(q);
        double const error = std::remainder(bodies[i].position[0] - q - exact, 1.);
        sum += error * error;
        norm += exact * exact;
    }
    return std::sqrt(sum / norm);
}

TEST(DarkMatter, EinsteinDeSitterPlaneWaveGrowsAtTheContinuumRate) {
    double const coarse = planeWaveError(8);
    double const fine = planeWaveError(16);
    EXPECT_LT(fine, 0.02);
    EXPECT_LT(fine, 0.5 * coarse);
}

TEST(DarkMatter, NearlyRadialPointKickSurvivesPacking) {
    // One ulp leaves a residual at zero inertia. Three ulps can also
    // leave a positive diagonal in a direction with no physical inertia.
    for (double const y : {std::nextafter(.25, 1.), 0x1.0000000000003p-2}) {
        gravity::KickMoments moments;
        dark_matter::Vector const x{.25, y, 0.};
        dark_matter::Vector const g{.25, .25, 0.};
        moments.add(x, 3., g);
        auto packed = gravity::KickMoments::unpack(moments.pack());
        auto const correction = packed.correction();
        EXPECT_EQ(correction.rotation, dark_matter::Vector{});
        EXPECT_EQ(correction.apply(x, g), dark_matter::Vector{});
        packed.torque[2] += 1.e-8;
        EXPECT_THROW(packed.correction(), std::domain_error);

        // Uncompressed inputs retain the precision of their accumulator.
        moments.torque[2] += 4096 * std::numeric_limits<long double>::epsilon();
        EXPECT_THROW(moments.correction(), std::domain_error);
    }
}

TEST(DarkMatter, KineticEnergyScalesBeforeSquaring) {
    for (double a : {0x1p-600, 1., 0x1p600}) {
        std::array const bodies{Particle{{}, {a, -a, 0.}, 2.}};
        EXPECT_EQ(problems::ParticleTotals(bodies, a).kinetic, 2.);
    }
}

TEST(DarkMatter, CheckpointBlocksPreserveGlobalParticleOrderAndPublishOnlyWhenComplete) {
    auto const path = (std::filesystem::path(testing::TempDir()) /
        ("octoII_dm_blocks_" + std::to_string(getpid()) + ".h5")).string();
    dark_matter::Parameters const config{8, 2, 1., 1., {}};
    dark_matter::Snapshot const state{3, 0.5, config.scale.at(0.5)};
    std::vector<Particle> const bodies{
        {{.1, .2, .3}, {}, 1.}, {{.4, .5, .6}, {}, 2.}, {{.7, .8, .9}, {1., 2., 3.}, 3.}};
    {
        dark_matter::CheckpointWriter writer(path, config, state, bodies.size());
        writer.append(std::span(bodies).first(2));
        writer.append({});
        writer.append(std::span(bodies).last(1));
        EXPECT_FALSE(std::filesystem::exists(path));
        writer.finish();
        EXPECT_THROW(writer.finish(), std::logic_error);
    }
    std::vector<Particle> restored(bodies.size());
    {
        dark_matter::CheckpointReader reader(path, config, 1.);
        ASSERT_EQ(reader.size(), bodies.size());
        EXPECT_EQ(reader.state().time, state.time);
        reader.read(1, std::span(restored).last(2));
        reader.read(0, std::span(restored).first(1));
        reader.read(reader.size(), {});
        EXPECT_EQ(restored, bodies);
        EXPECT_THROW(reader.read(1, restored), std::out_of_range);
        EXPECT_THROW(reader.read(std::numeric_limits<std::size_t>::max(), {}), std::out_of_range);
    }
    {
        dark_matter::CheckpointWriter writer(path, config, state, bodies.size());
        writer.append(std::span(bodies).first(1));
        EXPECT_THROW(writer.finish(), std::logic_error);
    }
    EXPECT_FALSE(std::filesystem::exists(path + ".tmp"));
    {
        dark_matter::CheckpointWriter writer(path, config, state, bodies.size());
        writer.append(std::span(bodies).first(2));
        restored.back().mass = 0;
        EXPECT_THROW(writer.append(std::span(restored).last(1)), std::invalid_argument);
        EXPECT_THROW(writer.finish(), std::logic_error);
    }
    EXPECT_FALSE(std::filesystem::exists(path + ".tmp"));
    EXPECT_EQ(dark_matter::readCheckpoint(path, config, 1., restored).cycle, state.cycle);
    EXPECT_EQ(restored, bodies);
    std::filesystem::remove(path);
}

TEST(DarkMatter, PaddedEdgeChunksCannotHideMissingParticleCoordinates) {
    auto const path = (std::filesystem::path(testing::TempDir()) /
        ("octoII_dm_chunks_" + std::to_string(getpid()) + ".h5")).string();
    dark_matter::Parameters const config{8, 4, 1., 1., {}};
    std::vector<Particle> const bodies{
        {{.1, .2, .3}, {}, 1.}, {{.4, .5, .6}, {}, 2.}, {{.7, .8, .9}, {1., 2., 3.}, 3.}};
    dark_matter::writeCheckpoint(path, config, {1, 0., config.scale.at(0.)}, bodies);
    auto const &type = H5::PredType::NATIVE_DOUBLE;
    {
        H5::H5File file(path, H5F_ACC_RDWR);
        auto space = file.openDataSet("particles").getSpace();
        file.unlink("particles");
        H5::DSetCreatPropList properties;
        hsize_t const chunk[]{1, 3};
        properties.setChunk(2, chunk);
        auto const data = file.createDataSet("particles", type, space, properties);
        // Two complete rows plus only the mass of the last particle allocate
        // seven chunks of three doubles, exactly the size of the full table.
        hsize_t const rows[]{2, 7}, zero[]{0, 0}, one[]{1, 1}, mass[]{2, 6};
        space.selectHyperslab(H5S_SELECT_SET, rows, zero);
        data.write(bodies.data(), type, H5::DataSpace(2, rows), space);
        space.selectHyperslab(H5S_SELECT_SET, one, mass);
        data.write(&bodies.back().mass, type, H5::DataSpace(H5S_SCALAR), space);
        EXPECT_EQ(data.getStorageSize(), bodies.size() * sizeof(Particle));
    }
    auto restored = bodies;
    EXPECT_THROW(dark_matter::readCheckpoint(path, config, 1., restored), std::runtime_error);
    EXPECT_EQ(restored, bodies);
    {
        H5::H5File file(path, H5F_ACC_RDWR);
        file.openDataSet("particles").write(bodies.data(), type);
    }
    restored.clear();
    EXPECT_EQ(dark_matter::readCheckpoint(path, config, 1., restored).cycle, 1);
    EXPECT_EQ(restored, bodies);
    std::filesystem::remove(path);
}

TEST(DarkMatter, ContractingRestartRejectsWrongScaleNearCollapse) {
    auto const path = (std::filesystem::path(testing::TempDir()) /
        ("octoII_dm_scale_" + std::to_string(getpid()) + ".h5")).string();
    dark_matter::Parameters config{8, 4, 1., 1., {.rate = -1.}};
    std::vector<Particle> const bodies{{{.25, .5, .75}, {}, 1.}};
    double const t = 1. - 0x1p-40;
    dark_matter::writeCheckpoint(path, config, {1, t, config.scale.at(t)}, bodies);
    {
        H5::H5File file(path, H5F_ACC_RDWR);
        double const wrong = 0x1p-31;
        file.openAttribute("scale_factor").write(H5::PredType::NATIVE_DOUBLE, &wrong);
    }
    std::vector<Particle> restored;
    EXPECT_THROW(dark_matter::readCheckpoint(path, config, t, restored), std::runtime_error);
    EXPECT_TRUE(restored.empty());
    config.scale = {.initial = 0x1p-600, .hubbleConstant = 1.,
        .omegaRadiation = 1., .omegaMatter = 0., .omegaLambda = 0.};
    auto wrongBranch = config.scale.at(0.);
    wrongBranch.adot *= -1;
    EXPECT_THROW(dark_matter::writeCheckpoint(path, config, {0, 0., wrongBranch}, bodies),
        std::runtime_error);
    std::filesystem::remove(path);
}

TEST(DarkMatter, FriedmannRestartRebuildsIdenticalForcesAndRejectsMismatches) {
    auto const path = (std::filesystem::path(testing::TempDir()) /
        ("octoII_dm_" + std::to_string(getpid()) + ".h5"))
                          .string();
    dark_matter::Parameters const config{8, 4, 2., 0.5, {.initial = 0.5, .hubbleConstant = 0.7}};
    std::vector<Particle> bodies{
        {{0.1, 0.8, 1.}, {0.1, 0.2, 0.3}, 0.02}, {{1.75, 0.55, 1.1}, {0, 0, -0.1}, 0.05}};
    Evolution run(bodies, config.width, config.length, config.constant, config.order);
    dark_matter::Snapshot step{1, 0., config.scale.at(0)};
    step.time = run.advance(config.scale, step.expansion, 0.01);
    dark_matter::writeCheckpoint(path, config, step, bodies);
    std::vector<Particle> restored;
    auto saved = dark_matter::readCheckpoint(path, config, 1, restored);
    EXPECT_EQ(saved.cycle, step.cycle);
    EXPECT_EQ(saved.time, step.time);
    EXPECT_EQ(saved.expansion.a, step.expansion.a);
    EXPECT_EQ(saved.expansion.adot, step.expansion.adot);
    ASSERT_EQ(bodies, restored);
    Evolution resumed(restored, config.width, config.length, config.constant, config.order);
    EXPECT_EQ(run.advance(config.scale, step.expansion, 0.02),
        resumed.advance(config.scale, saved.expansion, 0.02));
    EXPECT_EQ(bodies, restored);
    auto different = config;
    different.method = gravity::Method::fmm;
    EXPECT_THROW(dark_matter::readCheckpoint(path, different, 1, restored), std::runtime_error);
    different = config;
    different.scale.omegaMatter = 0.25;
    EXPECT_THROW(dark_matter::readCheckpoint(path, different, 1, restored), std::runtime_error);
    different = config;
    different.order = 2;
    EXPECT_THROW(dark_matter::readCheckpoint(path, different, 1, restored), std::runtime_error);
    EXPECT_THROW(dark_matter::readCheckpoint(path, config, 0, restored), std::invalid_argument);
    {
        H5::H5File file(path, H5F_ACC_RDWR);
        int const bad = 99;
        file.openAttribute("octoII_dm_version").write(H5::PredType::NATIVE_INT, &bad);
    }
    EXPECT_THROW(dark_matter::readCheckpoint(path, config, 1, restored), std::runtime_error);
    EXPECT_EQ(bodies, restored);
    std::filesystem::remove(path);
}

TEST(DarkMatter, BindingEnergyHalvesBeforeProductAndSumOverflow) {
    struct Field {
        double phi;
        double potential(int, int, int) const { return phi; }
    };
    dark_matter::detail::Cloud const cloud(4, 1.);
    Particle const p{{.125, .125, .125}, {}, 0x1p512};
    EXPECT_EQ(dark_matter::detail::potentialEnergy(std::array{p}, cloud, Field{-0x1p512}),
        -0x1p1023);
    EXPECT_EQ(dark_matter::detail::potentialEnergy(std::array{p, p}, cloud, Field{-0x1p511}),
        -0x1p1023);
    Particle const tiny{p.position, {}, 0x1p-1074};
    EXPECT_EQ(dark_matter::detail::potentialEnergy(std::array{tiny}, cloud, Field{0x1p512}),
        0x1p-563);
}

}    // namespace
