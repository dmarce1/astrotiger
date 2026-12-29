#include <array>
#include <cmath>
#include <cstddef>
#include <span>
#include <vector>

#include <gtest/gtest.h>

#include "amr_gravity.hpp"
#ifdef OCTOII_CUDA
#include "cuda_backend.hpp"
#endif
#include "dark_matter.hpp"
#include "dark_matter_p3m.hpp"
#include "gravity.hpp"

namespace {

using dark_matter::Particle;
using gravity::Method;
using Row = std::array<double, 4>;
constexpr double G = .75;

class TreePm : public ::testing::Test {
#ifdef OCTOII_CUDA
    astro_cuda::ScopedMode cpu_{astro_cuda::Mode::cpu};
#endif
};

auto evaluate(std::span<Particle const> bodies, int n, Method method, bool halos = false) {
    std::vector<Row> data(bodies.size());
    dark_matter::detail::addPairs(bodies.size(), n, 1., G, [&](std::size_t i) {
        auto const &p = bodies[i];
        return dark_matter::detail::PairPoint{p.position, p.mass, halos && i ? nullptr : data[i].data()};
    }, [](auto const &target, double phi) { target.force[3] += phi; }, method);
    return data;
}

TEST_F(TreePm, LeafPairsIncludePeriodicImagesAndCoincidentSources) {
    std::array bodies{Particle{{.996, .41, .99}, {}, .01}, Particle{{.015, .43, .01}, {}, .02},
        Particle{{.015, .43, .01}, {}, .03}, Particle{{.51, .47, .025}, {}, .04}};
    for (int n : {4, 8, 16}) {
        auto const exact = evaluate(bodies, n, Method::p3m);
        auto const tree = evaluate(bodies, n, Method::treepm);
        EXPECT_GT(tree[0][0], 0.);
        for (std::size_t i = 0; i < bodies.size(); ++i)
            for (int d = 0; d < 4; ++d)
                EXPECT_NEAR(tree[i][d], exact[i][d], 2.e-12) << n << ' ' << i << ' ' << d;
    }
}

TEST_F(TreePm, CutoffIsStrict) {
    std::array bodies{Particle{{}, {}, 1.}, Particle{{3./16, 4./16, 0.}, {}, 1.}};
    EXPECT_EQ(evaluate(bodies, 16, Method::treepm)[0], Row{});
    bodies[1].position = {std::nextafter(5./16, 0.), 0., 0.};
    EXPECT_GT(evaluate(bodies, 16, Method::treepm)[0][0], 0.);
}

// Two unequal clumps within a single h/16 octree cell. The observer sees
// a finite higher moment. If the tree always opens, the error vanishes.
auto cluster(int n, double separation) {
    constexpr double center = 6.03125;
    std::vector<Particle> bodies{{{(center - separation) / n, .25, .375}, {}, .001}};
    for (int i = 0; i < 64; ++i) {
        double const x = center + (i % 2 ? .015625 : -.015625);
        bodies.push_back({{x / n, .25, .375}, {}, (i % 2 ? 3. : 1.) / 16384});
    }
    return bodies;
}

TEST_F(TreePm, AcceptsCompactHaloNodeAndOpensAcrossCutoff) {
    for (double separation : {1.5, 5.}) {
        auto const bodies = cluster(16, separation);
        auto const exact = evaluate(bodies, 16, Method::p3m);
        auto const tree = evaluate(bodies, 16, Method::treepm, true);
        ASSERT_GT(exact[0][0], 0.);
        ASSERT_LT(exact[0][3], 0.);
        for (std::size_t i = 1; i < bodies.size(); ++i) EXPECT_EQ(tree[i], Row{});
        // A node straddling 5h must separate the two clumps. Each alone
        // is a point mass, so that case is exact even if approximated.
        if (separation == 1.5)
            EXPECT_GT(std::abs(tree[0][0] - exact[0][0]), 1.e-11 * exact[0][0]);
        double const relative = separation == 1.5 ? 1.e-3 : 1.e-11;
        for (int d = 0; d < 4; ++d)
            EXPECT_NEAR(tree[0][d], exact[0][d], relative * std::abs(exact[0][d]) + 1.e-15);
    }
}

#ifdef OCTOII_GRAVITY_FFTW
TEST_F(TreePm, StandaloneAndMixedUseTheSameTreeAndConserveEnergyOnRemap) {
    using Gas = EulerStateHLLC<double, 3>;
    amr::Hydro3D mesh(4, 1);
    mesh.reset({{0, {{0, 0, 0}, {2, 4, 4}}}, {1, {{4, 0, 0}, {8, 8, 8}}}});
    mesh.initialize([](auto) { return Gas({0., 0., 0., 1., 1.5, Gas::entropyTracer(1.5)}); });
    auto a = cluster(8, 1.5), b = a, c = a;
    dark_matter::Evolution tree(a, 8, 1., G, 2, Method::treepm);
    dark_matter::Evolution direct(b, 8, 1., G, 2, Method::p3m);
    amr::PeriodicGravity mixed(mesh, 1., G, c, Method::treepm);
    auto const total = [&] {
        long double sum = mesh.totals()[4] + mixed.potentialEnergy();
        for (auto const &p : c)
            for (double v : p.momentum) sum += .5L * p.mass * v * v;
        return sum;
    };
    auto const initial = total();
    EXPECT_NEAR(mixed.potentialEnergy(), tree.potentialEnergy(), 3.e-15);
    constexpr double dt = 1. / 2048;
    cosmology::State state{1., 0.}, other = state;
    ASSERT_EQ(tree.advance({}, state, dt), dt);
    ASSERT_EQ(direct.advance({}, other, dt), dt);
    constexpr auto mode = amr::TimeStepping::subcycle;
    ASSERT_EQ(mixed.advance(0., dt, mode), dt);
    // Uniform gas adds no initial field. Relative drift removes the
    // possibly different translations used to balance the total impulse.
    auto const drift = [](auto const &p) { return p[0].position[0] - p[1].position[0]; };
    EXPECT_NEAR(drift(a), drift(c), 2.e-15);
    EXPECT_GT(std::abs(drift(a) - drift(b)), 2.e-15);
    EXPECT_NEAR(total(), initial, 1.e-13);
    mixed.regrid({{0, amr::Region<3>(4)}});
    ASSERT_EQ(mixed.width(), 4);
    EXPECT_NEAR(total(), initial, 1.e-13);
    ASSERT_EQ(mixed.advance(dt, 2 * dt, mode), dt);
    EXPECT_NEAR(total(), initial, 1.e-13);
}
#endif

}    // namespace
