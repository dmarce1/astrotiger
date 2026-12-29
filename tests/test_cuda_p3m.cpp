#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <random>
#include <span>
#include <vector>

#include <gtest/gtest.h>

#include "amr_gravity.hpp"
#include "cuda_backend.hpp"
#include "dark_matter.hpp"
#include "dark_matter_p3m.hpp"
#include "gravity.hpp"

namespace {

using amr::TimeStepping;
using astro_cuda::Mode;
using astro_cuda::ScopedMode;
using dark_matter::Particle;
using gravity::Boundary;
constexpr auto p3m = gravity::Method::p3m;
constexpr double length = 2., G = .75, dt = 1. / 2048;

// Take counters around the operation itself, excluding plan construction.
// A mesh transfer cannot satisfy the separate direct-pair check below.
void checkTransfers(astro_cuda::Transfers before, Mode mode) {
    auto const after = astro_cuda::transfers();
    if (mode == Mode::cpu) {
        EXPECT_EQ(after.uploads, before.uploads);
        EXPECT_EQ(after.downloads, before.downloads);
    } else {
        EXPECT_GT(after.bytesToDevice, before.bytesToDevice);
        EXPECT_GT(after.bytesToHost, before.bytesToHost);
    }
}

void compareGrid(int n, int order, Boundary boundary, bool clouds = false) {
    SCOPED_TRACE(::testing::Message() << n << "^3 order=" << order
        << " boundary=" << int(boundary) << " clouds=" << clouds);
    gravity::Options const options{.boundary = boundary, .order = order,
        .gravitationalConstant = G, .method = p3m, .p3mClouds = clouds};
    ScopedMode const cpu(Mode::cpu);
    gravity::Solver host(n, length, options);
    ScopedMode const gpu(Mode::gpu);
    gravity::Solver device(n, length, options);
    std::vector<double> rho(host.scalarSource().size());
    for (std::size_t i = 0; i < rho.size(); ++i)
        rho[i] = .1 + .08 * std::sin(.713 * i);
    rho.front() += 2.;
    rho[n * n - 1] += .75;
    int const halo = order / 2;
    for (int run = 0; run < 3; ++run) {
        bool const correction = run == 1 && boundary == Boundary::periodic && !clouds;
        auto const solve = [&](gravity::Solver &solver, Mode mode) {
            ScopedMode const select(mode);
            auto source = solver.scalarSource();
            std::copy(rho.begin(), rho.end(), source.begin());
            auto const before = astro_cuda::transfers();
            if (correction)
                solver.solveP3mCorrection();
            else
                solver.solve(source);
            checkTransfers(before, mode);
            if (mode == Mode::gpu) {
                auto const after = astro_cuda::transfers();
                std::size_t const side = boundary == Boundary::periodic ? n : n + 2 * halo;
                EXPECT_EQ(after.uploads - before.uploads, 1u);
                EXPECT_EQ(after.downloads - before.downloads, 1u);
                EXPECT_EQ(after.bytesToDevice - before.bytesToDevice, rho.size() * sizeof(double));
                EXPECT_EQ(after.bytesToHost - before.bytesToHost, side * side * side * sizeof(double));
            }
        };
        solve(host, Mode::cpu);
        solve(device, Mode::gpu);
        // Including all corners catches stale isolated padding after reuse.
        for (int i = -halo; i < n + halo; ++i)
            for (int j = -halo; j < n + halo; ++j)
                for (int k = -halo; k < n + halo; ++k) {
                    ASSERT_NEAR(device.potential(i, j, k), host.potential(i, j, k), 2.e-12)
                        << i << ' ' << j << ' ' << k;
                    if (i < 0 || j < 0 || k < 0 || i >= n || j >= n || k >= n)
                        continue;
                    auto const a = host.acceleration(i, j, k);
                    auto const b = device.acceleration(i, j, k);
                    for (int d = 0; d < 3; ++d)
                        ASSERT_NEAR(a[d], b[d], 2.e-11);
                }
        std::reverse(rho.begin(), rho.end());
    }
}

TEST(CudaP3m, GridPotentialForcesAndGhosts) {
    if (!astro_cuda::available()) GTEST_SKIP() << "CUDA device unavailable";
    compareGrid(4, 2, Boundary::periodic);
    compareGrid(16, 4, Boundary::periodic);
    compareGrid(8, 6, Boundary::periodic, true);
    compareGrid(8, 2, Boundary::multipole);
    compareGrid(8, 6, Boundary::james);
}

auto movingPair() {
    // An oblique subcell encounter through the periodic seam. The first
    // particle crosses it on the first drift, changing the host gas cell.
    return std::array{Particle{{1.99994, .42, .61}, {.25, -.05, .125}, .006},
        Particle{{.025, .45, .596}, {-.125, .015, .02}, .009}};
}

std::vector<Particle> sample() {
    auto const pair = movingPair();
    std::vector<Particle> bodies(pair.begin(), pair.end());
    std::mt19937_64 engine(789);
    std::uniform_real_distribution<double> x(0., length);
    // A partial final block and more than 8^3/3 particle accelerations.
    for (int i = 0; i < 261; ++i)
        bodies.push_back({{x(engine), x(engine), x(engine)}, {}, (1 + i % 7) * 1.e-6});
    bodies.back().position = bodies[2].position;
    // Two unequal subgroups in one compact node, and an observer
    // outside its opening radius on the 8^3 mesh.
    bodies.push_back({{.75, .5, .75}, {}, 1.e-6});
    for (int i = 0; i < 32; ++i)
        bodies.push_back({{1.125 + (i % 2 ? .011 : .004), .5, .75}, {}, (1 + i % 2) * 1.e-6});
    return bodies;
}

void checkCutoffAndRange(gravity::Method method) {
    auto const force = [method](Mode mode, double x, double y, double constant = 1., double mass = 1.) {
        ScopedMode const select(mode);
        std::array<std::array<double, 3>, 2> g{};
        dark_matter::detail::addPairs(2, 16, 16., constant, [&](std::size_t i) {
            return dark_matter::detail::PairPoint{{i * x, i * y, 0.}, mass, g[i].data()};
        }, [](auto const &, double) {}, method);
        return g;
    };
    auto const zero = force(Mode::cpu, 0., 0.);
    EXPECT_EQ(force(Mode::gpu, 0., 0.), zero);
    EXPECT_EQ(force(Mode::gpu, 3., 4.), zero);
    // Rounding the individual squares before addition puts this pair
    // exactly on the boundary. A fused square-add can move it inside.
    EXPECT_EQ(force(Mode::gpu, std::nextafter(3., 0.), 4.), zero);
    EXPECT_GT(force(Mode::gpu, std::nextafter(5., 0.), 0.)[0][0], 0.);
    auto const reference = force(Mode::cpu, 0x1p-300, 1., 0x1p-400);
    ASSERT_GT(reference[0][0], 0.);
    auto const actual = force(Mode::gpu, 0x1p-300, 1., 0x1p-900, 0x1p500);
    for (int d = 0; d < 3; ++d) {
        EXPECT_DOUBLE_EQ(reference[0][d], actual[0][d]);
        EXPECT_EQ(actual[1][d], -actual[0][d]);
    }
}

class CudaP3mParticles : public ::testing::TestWithParam<gravity::Method> {};

INSTANTIATE_TEST_SUITE_P(Split, CudaP3mParticles, ::testing::Values(p3m, gravity::Method::treepm),
    [](auto const &info) { return info.param == p3m ? "P3M" : "TreePM"; });

TEST_P(CudaP3mParticles, RepeatableIncludingTinyBoxes) {
    if (!astro_cuda::available()) GTEST_SKIP() << "CUDA device unavailable";
    checkCutoffAndRange(GetParam());
    auto const bodies = sample();
    for (int n : {4, 8, 32}) {
        SCOPED_TRACE(n);
        auto const evaluate = [&](Mode mode) {
            ScopedMode const select(mode);
            // Both the acceleration and potential can already contain a
            // mesh contribution. The pair sum must add to it in place.
            std::vector<std::array<double, 4>> data(bodies.size(), {.125, -.25, .5, -.75});
            auto const before = astro_cuda::transfers();
            dark_matter::detail::addPairs(bodies.size(), n, length, G, [&](std::size_t i) {
                auto const &body = bodies[i];
                return dark_matter::detail::PairPoint{body.position, body.mass, data[i].data()};
            }, [](dark_matter::detail::PairPoint const &target, double phi) {
                target.force[3] += phi;
            }, GetParam());
            checkTransfers(before, mode);
            return data;
        };
        auto const expected = evaluate(Mode::cpu);
        auto const actual = evaluate(Mode::gpu);
        EXPECT_EQ(actual, evaluate(Mode::gpu));
        for (std::size_t i = 0; i < bodies.size(); ++i)
            for (int d = 0; d < 4; ++d)
                ASSERT_NEAR(expected[i][d], actual[i][d], 2.e-12 * std::max(1., std::abs(expected[i][d])))
                    << "particle " << i << " component " << d;
    }
}

void compareParticles(std::span<Particle const> host, std::span<Particle const> device) {
    ASSERT_EQ(host.size(), device.size());
    for (std::size_t i = 0; i < host.size(); ++i) {
        ASSERT_EQ(host[i].mass, device[i].mass);
        for (int d = 0; d < 3; ++d) {
            ASSERT_NEAR(host[i].position[d], device[i].position[d], 2.e-13) << i << ' ' << d;
            ASSERT_NEAR(host[i].momentum[d], device[i].momentum[d], 2.e-13) << i << ' ' << d;
        }
    }
}

TEST_P(CudaP3mParticles, StandaloneKicksAndWrappedDrifts) {
    if (!astro_cuda::available()) GTEST_SKIP() << "CUDA device unavailable";
    for (int n : {8, 32}) {
        SCOPED_TRACE(n);
        auto a = sample(), b = a;
        ScopedMode const cpu(Mode::cpu);
        dark_matter::Evolution host(a, n, length, G, 4, GetParam());
        ScopedMode const gpu(Mode::gpu);
        dark_matter::Evolution device(b, n, length, G, 4, GetParam());
        cosmology::State state{1., 0.}, other = state;
        EXPECT_NEAR(host.potentialEnergy(), device.potentialEnergy(), 2.e-13);
        for (int step = 0; step < 3; ++step) {
            {
                ScopedMode const select(Mode::cpu);
                ASSERT_EQ(host.advance({}, state, dt), dt);
            }
            auto const before = astro_cuda::transfers();
            ASSERT_EQ(device.advance({}, other, dt), dt);
            checkTransfers(before, Mode::gpu);
            ASSERT_LT(b.front().position[0], .001);
            compareParticles(a, b);
            EXPECT_NEAR(host.potentialEnergy(), device.potentialEnergy(), 2.e-13);
        }
    }
}

// PeriodicGravity reports binding per box volume. Sum gas and particle
// energies independently of its work calculation at every accepted endpoint.
long double energy(auto const &mesh, double binding, std::span<Particle const> bodies) {
    long double total = binding;
    for (std::size_t p = 0; p < mesh.size(); ++p) {
        long double const h = 1.L / (mesh.baseWidth() << mesh.region(p).level);
        for (double e : mesh.state(p)[4][0])
            total += e * h * h * h;
    }
    for (auto const &body : bodies)
        for (double v : body.momentum)
            total += .5L * body.mass * v * v / (length * length * length);
    return total;
}

template <typename Mesh>
void compareMixed(TimeStepping mode, gravity::Method method) {
    using Gas = EulerStateHLLC<double, 3>;
    ScopedMode const cpu(Mode::cpu);
    Mesh host(4, 1);
    host.reset({{0, {{0, 0, 0}, {2, 4, 4}}}, {1, {{4, 0, 0}, {8, 8, 8}}}});
    host.initialize([](auto x) {
        return Gas({0., 0., 0., 1. + .125 * x[0] * x[1], 1.5, Gas::entropyTracer(1.5)});
    });
    auto device = host;
    auto const split = host.layout();
    auto a = movingPair(), b = a;
    amr::PeriodicGravity reference(host, length, G, a, method);
    ScopedMode const gpu(Mode::gpu);
    auto const before = astro_cuda::transfers();
    amr::PeriodicGravity mixed(device, length, G, b, method);
    checkTransfers(before, Mode::gpu);
    auto const initial = energy(host, reference.potentialEnergy(), a);
    auto const compare = [&] {
        ASSERT_EQ(host.size(), device.size());
        EXPECT_NEAR(mixed.potentialEnergy(), reference.potentialEnergy(), 2.e-13);
        EXPECT_NEAR(energy(device, mixed.potentialEnergy(), b), initial, 2.e-13);
        compareParticles(a, b);
        for (std::size_t p = 0; p < host.size(); ++p) {
            ASSERT_EQ(host.region(p).level, device.region(p).level);
            ASSERT_EQ(host.region(p).box.volume(), device.region(p).box.volume());
            auto const &x = host.state(p);
            auto const &y = device.state(p);
            for (std::size_t f = 0; f < x.size(); ++f)
                for (std::size_t m = 0; m < x[f].size(); ++m)
                    for (std::size_t i = 0; i < x[f][m].size(); ++i)
                        ASSERT_NEAR(x[f][m][i], y[f][m][i], 3.e-12)
                            << "patch " << p << " field " << f << " mode " << m << " cell " << i;
        }
    };
    compare();
    for (int step = 0; step < 3; ++step) {
        SCOPED_TRACE(step);
        double const time = step * dt;
        {
            ScopedMode const select(Mode::cpu);
            ASSERT_EQ(reference.advance(time, time + dt, mode), dt);
        }
        ASSERT_EQ(mixed.advance(time, time + dt, mode), dt);
        ASSERT_LT(b[0].position[0], .001);
        compare();
        if (step == 2) break;
        typename Mesh::Layout const coarse{{0, amr::Region<3>(4)}};
        auto const &layout = step ? split : coarse;
        {
            ScopedMode const select(Mode::cpu);
            reference.regrid(layout);
        }
        mixed.regrid(layout);
        ASSERT_EQ(mixed.width(), step ? 8 : 4);
        compare();
    }
}

TEST_P(CudaP3mParticles, MixedParticlesAndGasThroughRegrids) {
    if (!astro_cuda::available()) GTEST_SKIP() << "CUDA device unavailable";
    for (auto mode : {TimeStepping::synchronized, TimeStepping::subcycle}) {
        SCOPED_TRACE(int(mode));
        compareMixed<amr::Hydro3D>(mode, GetParam());
        compareMixed<amr::AderHydro3D>(mode, GetParam());
    }
}

}    // namespace
