#include <array>
#include <cmath>
#include <cstddef>
#include <filesystem>
#include <numbers>
#include <random>
#include <stdexcept>
#include <vector>

#include <gtest/gtest.h>
#include <unistd.h>

#include "dark_matter_io.hpp"
#include "dark_matter_p3m.hpp"

namespace {

using dark_matter::Evolution;
using dark_matter::Particle;
using dark_matter::Vector;
using gravity::Method;
namespace detail = dark_matter::detail;

TEST(ParticleP3m, DirectComplementMatchesAllPeriodicImages) {
    // Compare the chaining mesh with an independent all-pairs sum, including
    // multiple images on tiny grids, empty bins, and a non-unit box and G.
    constexpr double length = 2.5, G = .75;
    std::mt19937_64 engine(4711);
    std::uniform_real_distribution<double> position(0, length);
    std::array<Particle, 113> bodies{};
    for (auto &p : bodies)
        p = {{position(engine), position(engine), position(engine)}, {}, .001 + position(engine)};
    bodies[0].position = {.01, 2.49, .01};
    bodies[1].position = {2.49, .01, 2.49};
    bodies[2].position = bodies[1].position;
    for (int n : {4, 8, 16, 32, 64}) {
        std::array<std::array<double, 4>, bodies.size()> data{};
        detail::addPairs(bodies.size(), n, length, G, [&](std::size_t i) {
            return detail::PairPoint{bodies[i].position, bodies[i].mass, data[i].data()};
        }, [](detail::PairPoint const &a, double phi) { a.force[3] += phi; });
        double const h = length / n;
        for (std::size_t i = 0; i < bodies.size(); ++i) {
            std::array<double, 4> reference{};
            for (auto const &other : bodies) {
                if (&bodies[i] == &other) continue;
                int const images = n < 5 ? 2 : 1;
                for (int x = -images; x <= images; ++x)
                    for (int y = -images; y <= images; ++y)
                        for (int z = -images; z <= images; ++z) {
                            Vector delta{x * length, y * length, z * length};
                            for (int d = 0; d < 3; ++d)
                                delta[d] += other.position[d] - bodies[i].position[d];
                            double const r = std::hypot(delta[0], delta[1], delta[2]);
                            if (r >= 5 * h) continue;
                            double const u = r / (2 * h);
                            double const core = h / 4;
                            double const phi = r < core ? (3 - r * r / (core * core)) / (2 * core) : 1 / r;
                            double const smooth = r ? std::erf(u) / r : std::numbers::inv_sqrtpi / h;
                            reference[3] -= G * other.mass * (phi - smooth - std::erfc(2.5) / (5 * h));
                            if (!r) continue;
                            double const fraction = r < core ? std::pow(r / core, 3) : 1.;
                            double const force = (fraction - std::erf(u) +
                                2 * u * std::numbers::inv_sqrtpi * std::exp(-u * u)) / (r * r * r);
                            for (int d = 0; d < 3; ++d)
                                reference[d] += G * other.mass * force * delta[d];
                        }
            }
            for (int d = 0; d < 4; ++d)
                EXPECT_NEAR(data[i][d], reference[d], 2.e-10 + 2.e-12 * std::abs(reference[d]))
                    << n << " " << i << " " << d;
        }
    }
}

TEST(ParticleP3m, HostBinsPreservePairOrderAcrossHaloSources) {
#if defined(OCTOII_CUDA) && defined(OCTOII_GRAVITY_FFTW)
    astro_cuda::ScopedMode cpu(astro_cuda::Mode::cpu);
#endif
    // Ten particles straddle the two x bins. Every pair is in range,
    // including coincident points. Only local targets receive a callback.
    std::array<Vector, 10> force{};
    std::vector<int> actual, expected;
    auto const local = [](int i) { return i != 2 && i != 7; };
    detail::addPairs(force.size(), 16, 1., 1., [&](std::size_t i) {
        Vector const x{i % 2 ? .51 : .49, .25, .25};
        return detail::PairPoint{x, double(i + 1), local(i) ? force[i].data() : nullptr};
    }, [&](detail::PairPoint const &a, double) { actual.push_back(int(a.mass) - 1); });
    for (int i = 0; i < int(force.size()); ++i)
        for (int bin = 0; bin < 2; ++bin)
            for (int j = i - 1; j >= 0; --j)
                if (j % 2 == bin) {
                    if (local(i)) expected.push_back(i);
                    if (local(j)) expected.push_back(j);
                }
    EXPECT_EQ(actual, expected);
}

TEST(ParticleP3m, PeriodicCutoffIsIndependentOfPairOrder) {
    // The high coordinate is 1/16 from the seam. Adding a box to the
    // low coordinate would round all three trial gaps to exactly 5/16.
    constexpr double cutoff = 5. / 16;
    for (int axis = 0; axis < 3; ++axis) {
        for (double gap : {std::nextafter(cutoff, 0.), cutoff, std::nextafter(cutoff, 1.)}) {
            auto const evaluate = [&](bool reverse, Method method) {
                std::array<Vector, 2> g{};
                detail::addPairs(2, 16, 1., 1., [&](std::size_t i) {
                    std::size_t const id = reverse ? 1 - i : i;
                    Vector x{};
                    x[axis] = id ? 15. / 16 : gap - 1. / 16;
                    return detail::PairPoint{x, 1., g[id].data()};
                }, [](detail::PairPoint const &, double) {}, method);
                return g;
            };
            auto const force = evaluate(false, Method::p3m);
            EXPECT_EQ(force, evaluate(true, Method::p3m));
            EXPECT_EQ(force, evaluate(false, Method::treepm));
            if (gap < cutoff) {
                EXPECT_LT(force[0][axis], 0.);
            } else {
                EXPECT_EQ(force[0], Vector{});
            }
            EXPECT_EQ(force[1][axis], -force[0][axis]);
        }
    }
}

TEST(ParticleP3m, TinyTransverseForceSurvivesMassWeighting) {
    auto const evaluate = [](double G, double mass) {
        std::array<Vector, 2> g{};
        detail::addPairs(2, 16, 16., G, [&](std::size_t i) {
            return detail::PairPoint{{i * 0x1p-300, double(i), 0.}, mass, g[i].data()};
        }, [](detail::PairPoint const &, double) {});
        return g;
    };
    // G*m is unchanged. Only the unweighted x acceleration underflows.
    auto const reference = evaluate(0x1p-400, 1.);
    ASSERT_GT(reference[0][0], 0.);
    auto const scaled = evaluate(0x1p-900, 0x1p500);
    for (int d = 0; d < 3; ++d) {
        EXPECT_DOUBLE_EQ(scaled[0][d], reference[0][d]);
        EXPECT_EQ(scaled[1][d], -scaled[0][d]);
    }
}

TEST(ParticleP3m, FiniteCombinedScaleAndContinuousCutoff) {
    auto const evaluate = [](double G, double mass) {
        std::array<std::array<double, 4>, 2> data{};
        detail::addPairs(2, 16, 0x1p-16, G, [&](std::size_t i) {
            return detail::PairPoint{{i * 0x1p-21, 0., 0.}, mass, data[i].data()};
        }, [](detail::PairPoint const &a, double phi) { a.force[3] += phi; });
        return data;
    };
    auto const reference = evaluate(1., 1.);
    auto const actual = evaluate(0x1p1000, 0x1p-1000);
    for (int i = 0; i < 2; ++i)
        for (int d = 0; d < 4; ++d)
            EXPECT_DOUBLE_EQ(actual[i][d], reference[i][d]);
    EXPECT_NEAR(detail::pairKernel(std::nextafter(25., 0.)).potential, 0., 1.e-18);
    std::array<Vector, 2> coincident{};
    detail::addPairs(2, 16, 16., 1., [&](std::size_t i) {
        return detail::PairPoint{{}, 0x1p1021, coincident[i].data()};
    }, [](detail::PairPoint const &, double phi) { EXPECT_TRUE(std::isfinite(phi)); });
    for (auto const &g : coincident) EXPECT_EQ(g, Vector{});
}

#ifdef OCTOII_GRAVITY_FFTW

TEST(ParticleP3m, ForceIndependentOfFirstParticleImage) {
    Particle const tracer{{16., 4., 6.}, {}, 1.e-15};
    Particle const a{{31.9375, 4., 6.}, {}, 1.}, b{{.125, 4.25, 6.}, {}, 2.};
    std::array first{a, b, tracer}, last{tracer, a, b};
    for (auto *bodies : {&first, &last}) {
        Evolution run(*bodies, 32, 32., .75, 4, Method::p3m);
        cosmology::State state{1., 0.};
        ASSERT_EQ(run.advance({}, state, 1.e-4), 1.e-4);
    }
    EXPECT_GT(first[0].momentum[1], .001);
    for (int i = 0; i < 3; ++i)
        for (int d = 0; d < 3; ++d)
            EXPECT_NEAR(first[i].momentum[d], last[(i + 1) % 3].momentum[d], 1.e-13);
}

// Independent periodic point-mass reference, Hernquist, Bouchet & Suto
// (1991), section II. Use alpha = 2/L, unrelated to the mesh split h.
double ewald(double distance, double length) {
    constexpr double pi = std::numbers::pi;
    double const x = distance / length;
    double sum = 0;
    for (int i = -4; i <= 4; ++i)
        for (int j = -4; j <= 4; ++j)
            for (int k = -4; k <= 4; ++k) {
                double const r = std::hypot(x + i, j, k);
                sum += (x + i) * (std::erfc(2 * r) + 4 * r * std::numbers::inv_sqrtpi *
                    std::exp(-4 * r * r)) / (r * r * r);
                int const mode = i * i + j * j + k * k;
                if (mode)
                    sum += 2 * i * std::sin(2 * pi * i * x) * std::exp(-pi * pi * mode / 4) / mode;
            }
    return sum / (length * length);
}

TEST(ParticleP3m, PeriodicForceThroughSplitAndCutoff) {
    // Average over mesh phase to measure the radial bias of the split.
    // Distances range from just above softening through the pure PM tail.
    for (int order : {2, 4, 6}) {
        double const tolerance = order == 2 ? .04 : order == 4 ? .015 : .01;
        for (double r : {.35, 1., 2.25, 3.5, 4.95, 5.05, 8.}) {
            double sum = 0;
            for (int i = 0; i < 8; ++i) {
                double const x = 2 + (i + .5) / 8;
                double const y = 4 + ((3 * i) % 8 + .5) / 8;
                double const z = 6 + ((5 * i) % 8 + .5) / 8;
                std::array bodies{Particle{{x, y, z}, {}, 1.}, Particle{{x + r, y, z}, {}, 1.}};
                Evolution run(bodies, 32, 32., 1., order, Method::p3m);
                cosmology::State state{1., 0.};
                constexpr double dt = .001;
                ASSERT_EQ(run.advance({}, state, dt), dt);
                sum += 2 * (bodies[0].position[0] - x) / (dt * dt);
            }
            double const expected = ewald(r, 32.);
            EXPECT_NEAR(sum / 8, expected, tolerance * expected) << order << " separation = " << r;
        }
    }
}

TEST(ParticleP3m, SubcellAttractionAcrossObliqueSeamAndMomentum) {
    // Initial drift measures the first kick directly. This pair is outside
    // the softened core and well inside one cell, at separation 5/16 h.
    for (int order : {2, 4, 6}) {
        std::array bodies{Particle{{31.9375, 4., 6.}, {}, 1.}, Particle{{.125, 4.25, 6.}, {}, 2.}};
        auto const before = bodies;
        Evolution run(bodies, 32, 32., .75, order, Method::p3m);
        EXPECT_TRUE(std::isfinite(run.potentialEnergy()));
        cosmology::State state{1., 0.};
        double const dt = 1.e-4;
        ASSERT_EQ(run.advance({}, state, dt), dt);
        Vector const delta{3./16, 4./16, 0};
        for (int d = 0; d < 3; ++d) {
            double const g = 2 * (bodies[0].position[d] - before[0].position[d]) / (dt * dt);
            double const expected = .75 * 2 * delta[d] / std::pow(5./16, 3);
            EXPECT_NEAR(g, expected, .003 * std::abs(expected) + 1.e-6);
            EXPECT_NEAR(bodies[0].momentum[d] + 2 * bodies[1].momentum[d], 0., 1.e-16);
        }
        for (auto &body : bodies)
            for (auto &p : body.momentum) p = -p;
        ASSERT_EQ(run.advance({}, state, dt), dt);
        for (int i = 0; i < 2; ++i)
            for (int d = 0; d < 3; ++d) {
                EXPECT_NEAR(bodies[i].position[d], before[i].position[d], 1.e-14);
                EXPECT_NEAR(bodies[i].momentum[d], 0., 1.e-14);
            }
    }
}

TEST(ParticleP3m, CoincidentParticlesAndFreeStreaming) {
    for (int count : {1, 2}) {
        std::vector<Particle> bodies(count, {{.998, .003, .8}, {.25, -.5, 0}, 1.e-6});
        Evolution run(bodies, 8, 1., 1., 2, Method::p3m);
        cosmology::State state{1., 0.};
        ASSERT_EQ(run.advance({}, state, .02), .02);
        EXPECT_TRUE(std::isfinite(run.potentialEnergy()));
        for (auto const &p : bodies) {
            EXPECT_NEAR(p.position[0], .003, 1.e-14);
            EXPECT_NEAR(p.position[1], .993, 1.e-14);
            EXPECT_NEAR(p.momentum[0], .25, 1.e-14);
            EXPECT_NEAR(p.momentum[1], -.5, 1.e-14);
        }
    }
}

TEST(ParticleP3m, ForceOverflowStorageAndCheckpointReconstruction) {
    // 177 accelerations exceed the available space in the 8^3 mesh RHS.
    std::vector<Particle> bodies(177);
    for (std::size_t i = 0; i < bodies.size(); ++i)
        bodies[i] = {{(i % 11) / 11., (i % 17) / 17., (i % 19) / 19.}, {}, (i + 1) * 1.e-7};
    dark_matter::Parameters const config{8, 4, 1., .5, {.initial = .75, .rate = .25}, Method::p3m};
    Evolution run(bodies, 8, 1., .5, 4, Method::p3m);
    dark_matter::Snapshot step{1, 0., config.scale.at(0)};
    step.time = run.advance(config.scale, step.expansion, .01);
    auto const path = (std::filesystem::path(testing::TempDir()) /
        ("p3m_" + std::to_string(getpid()) + ".h5")).string();
    dark_matter::writeCheckpoint(path, config, step, bodies);
    std::vector<Particle> restored;
    auto mismatch = config;
    mismatch.method = Method::fft;
    EXPECT_THROW(dark_matter::readCheckpoint(path, mismatch, 1., restored), std::runtime_error);
    auto resume = dark_matter::readCheckpoint(path, config, 1., restored);
    std::filesystem::remove(path);
    dark_matter::ParticleBlock block;
    block.resize(restored.size());
    for (std::size_t i = 0; i < restored.size(); ++i) block.put(i, restored[i]);
    Evolution again(block, 8, 1., .5, 4, Method::p3m);
    EXPECT_EQ(run.potentialEnergy(), again.potentialEnergy());
    EXPECT_EQ(run.advance(config.scale, step.expansion, .01),
        again.advance(config.scale, resume.expansion, .01));
    block.extract(0, restored);
    EXPECT_EQ(restored, bodies);
}
#endif

}    // namespace
