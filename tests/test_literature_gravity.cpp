#include <algorithm>
#include <array>
#include <cmath>
#include <numbers>
#include <vector>

#include <gtest/gtest.h>

#include "binary_components.hpp"
#include "binary_rotation.hpp"
#include "literature_gravity.hpp"
#include "smooth_gravity.hpp"

namespace {

using namespace problems::self_gravity;

TEST(LiteratureGravity, TaperedMassAndSphericalLimit) {
    double const radius = .375, mass = 4 * pi * radius * radius * radius / 3;
    EXPECT_DOUBLE_EQ(ferrersDensity({}, radius, radius), 15015. / 1024);
    EXPECT_EQ(ferrersDensity({radius, 0, 0}, radius, radius), 0);
    for (Vec const &x : std::array<Vec, 5>{{{}, {.125, .25, 0}, {0, 0, radius},
             {.375, -.25, .5}, {.01, 0, -.125}}}) {
        auto const ellipsoid = ferrers(x, radius, radius);
        auto const sphere = smoothSphere(x, radius, mass);
        EXPECT_NEAR(ellipsoid.phi, sphere.phi, 2e-13);
        for (int d = 0; d < 3; ++d)
            EXPECT_NEAR(ellipsoid.g[d], sphere.g[d], 2e-12);
    }
}

TEST(LiteratureGravity, FerrersCenterAndExteriorAxis) {
    double const a = .375, c = a * std::sqrt(1 - .9 * .9), f = a * .9;
    double const k = 2 * pi * a * a * c * (15015. / 1024);
    auto const center = ferrers({}, a, c);
    EXPECT_EQ(center.g, Vec{});
    EXPECT_NEAR(center.phi, -k * std::atan(f / c) / (7 * f), 1.e-14);

    // At z=f>c, y=f/sqrt(c^2+u) is in [0,1]. Integrate (1-y^2)^n
    // with and without the denominator (1+y^2) by recurrence.
    long double i = std::numbers::pi_v<long double> / 4, j = 1;
    for (int n = 1; n <= 6; ++n) {
        i = 2 * i - j;
        j *= 2.L * n / (2 * n + 1);
    }
    auto const axis = ferrers({0, 0, f}, a, c);
    EXPECT_NEAR(axis.phi, -k * (2 * i - j) / (7 * f), 1.e-14);
    EXPECT_EQ(axis.g[0], 0);
    EXPECT_EQ(axis.g[1], 0);
    EXPECT_NEAR(axis.g[2], -2 * k * (j - i) / (f * f), 5.e-14);
}

TEST(LiteratureGravity, SphericalLimitOfOblateField) {
    auto const center = spheroid({}, 1, 1);
    EXPECT_DOUBLE_EQ(center.phi, -2 * pi);
    EXPECT_EQ(center.g, Vec{});
    auto const exterior = spheroid({2, 0, 0}, 1, 1);
    EXPECT_DOUBLE_EQ(exterior.phi, -2 * pi / 3);
    EXPECT_DOUBLE_EQ(exterior.g[0], -pi / 3);
}

TEST(LiteratureGravity, ExactIsolatedFieldsAndCutCells) {
    auto const cube = prism({}, {1, 1, 1});
    EXPECT_NEAR(
        cube.phi, 2 * pi - 24 * std::log((1 + std::sqrt(3.0)) / std::numbers::sqrt2), 1e-13);
    EXPECT_LT(norm2(cube.g), 1e-25);
    EXPECT_NEAR(fraction({}, 0.25, 1, 0.5), 1, 1e-13);
    EXPECT_EQ(fraction({2, 0, 0}, 0.25, 1, 0.5), 0);
    double const cut = fraction({0, 0, 0.5}, 0.25, 1, 0.5);
    EXPECT_GT(cut, 0.45);
    EXPECT_LT(cut, 0.5);
    EXPECT_NEAR(sphere({3, 0, 0}, 1, 2).g[0], -2.0 / 9, 1e-15);
    EXPECT_NEAR(sphere({0, 0, 0}, 1, 2).phi, -3, 1e-15);
    // Interior and exterior accelerations must be the negative gradient.
    auto const check = [](auto field, Vec x) {
        constexpr double h = 1.e-5;
        Field const exact = field(x);
        for (int d = 0; d < 3; ++d) {
            Vec a = x, b = x;
            a[d] += h;
            b[d] -= h;
            EXPECT_NEAR(exact.g[d], (field(b).phi - field(a).phi) / (2 * h), 1e-8);
        }
    };
    for (Vec const x : {Vec{0.2, -0.1, 0.15}, Vec{-0.9, 1.2, 0.8}}) {
        check([](Vec const& x) { return prism(x, {0.4, 0.8, 0.5}); }, x);
        check([](Vec const& x) { return spheroid(x, 1, std::sqrt(0.19)); }, x);
    }
    double const c = std::sqrt(0.19);
    EXPECT_NEAR(
        2 * spheroid({0.1, 0, 0}, 1, c).g[0] + spheroid({0, 0, 0.1}, 1, c).g[2], -0.4 * pi, 1.e-13);
}

TEST(LiteratureGravity, TravellingSlabBalancesItsOwnGravity) {
    constexpr double h = 1.e-5;
    for (double x : {-1.25, 0.1, 1.43}) {
        auto const profile = [](double t) { return periodicGas({3 * t, 0, 0}, 0, true, false); };
        auto const u = profile(x);
        double const gradient = (profile(x + h).pressure - profile(x - h).pressure) / (2 * h);
        double const g = -0.3 * std::sin(x) - 0.015 * std::sin(2 * x);
        EXPECT_NEAR(gradient, u.rho * g, 1.e-9);
        EXPECT_NEAR(periodicGas({3 * x, 0, 0}, 3 * pi, true, false).rho, u.rho, 1.e-14);
    }
}

TEST(LiteratureGravity, DispersionAndColdCollapseReferences) {
    Vec const x{0.75, 0, 0};
    EXPECT_NEAR(periodicGas(x, 2 / std::numbers::sqrt3, false, false).rho, 1 + 1.e-6, 1.e-15);
    EXPECT_NEAR(periodicGas(x, 1 / (pi * std::sqrt(5.)), false, true).rho,
        1 + std::numbers::e * 1.e-6, 1.e-15);
    EXPECT_NEAR(freeFallDensity(0), 3 / (4 * pi), 1.e-14);
    EXPECT_NEAR(freeFallDensity(fallTime * (0.5 + 1 / pi)), 6 / pi, 1.e-13);
}

namespace binary = binary_components;
using binary::Component;

TEST(BinaryRotation, TracksTheInertialOrbitWithoutChangingIt) {
    // Nonzero axis offset, unequal masses and a common translation.
    double const axis = 2, initial = 0.5;
    std::array<Vec, 2> const positions{{{1, -0.5, 0}, {4, 1, 0}}};
    std::array<std::array<double, 6>, 2> gas{{
        {2, -1, 0.5, 2, 5, 1},
        {-0.5, 2.5, 0, 1, 6, 2},
    }};
    auto const inertial = [&](double omega) {
        binary::Pair stars{};
        for (int s = 0; s < 2; ++s) {
            auto const &u = gas[s];
            auto const &x = positions[s];
            stars[s].add(u[3], x,
                {u[0] - omega * x[1] * u[3], u[1] + omega * (x[0] - axis) * u[3], u[2]});
        }
        return stars;
    };
    auto const before = inertial(initial);
    binary::Orbit const orbit(before);
    FrameChange const change(initial, orbit.separation, orbit.omega);
    EXPECT_DOUBLE_EQ(change.omega, 1.5);
    double angular = 0, energyChange = 0;
    for (int s = 0; s < 2; ++s) {
        Vec x = positions[s];
        x[0] -= axis;
        auto &u = gas[s];
        auto const old = u;
        auto const internal = [](auto const &a) {
            return a[4] - 0.5 * norm2({a[0], a[1], a[2]}) / a[3];
        };
        angular += binary::crossZ(x, before[s].momentum);
        change.apply(u, x[0], x[1]);
        EXPECT_DOUBLE_EQ(internal(u), internal(old));
        EXPECT_EQ(u[2], old[2]);
        EXPECT_EQ(u[3], old[3]);
        EXPECT_EQ(u[5], old[5]);
        energyChange += u[4] - old[4] -
            0.5 * u[3] * (change.omega * change.omega - initial * initial) * norm2(x);
    }
    auto const after = inertial(change.omega);
    for (int s = 0; s < 2; ++s)
        EXPECT_EQ(after[s].momentum, before[s].momentum);
    EXPECT_DOUBLE_EQ(energyChange, change.work(angular));
}

TEST(BinaryRotation, KeepsLastRateOnlyWhenOrbitIsUnresolved) {
    FrameChange const missing(1.25, 0, 0);
    EXPECT_EQ(missing.omega, 1.25);
    EXPECT_EQ(missing.work(3), 0);
    EXPECT_EQ(FrameChange(1.25, 0.75, 0).omega, 0);
    EXPECT_EQ(FrameChange(1.25, 0.75, -0.25).omega, -0.25);
}

TEST(BinaryComponents, BoundedOriginThroughFlow) {
    Mesh3 const mesh{3, 1};
    for (int d = 0; d < 3; ++d)
        for (int sign : {-1, 1}) {
            int const stride = d == 0 ? 9 : d == 1 ? 3 : 1;
            int const mid = 13, source = mid - sign * stride, sink = mid + sign * stride;
            std::vector<Vec> flux(mesh.size());
            std::vector<double> donor(mesh.size()), scratch(mesh.size());
            donor[source] = 1;
            flux[std::min(source, mid)][d] = sign * 1.2;
            flux[std::min(mid, sink)][d] = sign * 1.1;
            // The middle cell loses more than its starting mass (1).
            // Outflow-only material leaves the source's fraction unchanged.
            auto const density = [&](int p, double left) {
                if (p == source)
                    return 0.7 + 1.3 * left;
                if (p == mid)
                    return 1.1 - 0.1 * left;
                return p == sink ? 2.1 - 1.1 * left : 1.;
            };
            binary::advectOrigin(mesh, flux, donor, scratch, density);
            EXPECT_EQ(donor[source], 1.);
            EXPECT_GE(donor[mid], 0.);
            EXPECT_LE(donor[mid], 1.);
            EXPECT_GT(donor[sink], 0.);
            EXPECT_LE(donor[sink], 1.);
            EXPECT_NEAR(0.7 + 1.1 * donor[mid] + 2.1 * donor[sink] + 0.1, 2., 1.e-14);
        }
}

TEST(BinaryComponents, MajorityAndEffectiveGravity) {
    EXPECT_EQ(binary::majority(0.25), Component::accretor);
    EXPECT_EQ(binary::majority(0.5), Component::neither);
    EXPECT_EQ(binary::majority(0.75), Component::donor);
    binary::Pair seed{};
    seed[0].add(1, {-1, 0, 0}, {});
    seed[1].add(1, {1, 0, 0}, {});
    binary::Partition const owner(binary::Orbit(seed), seed, {});
    // One-quarter of the equal-mass Eggleton radius is about 0.18946.
    EXPECT_EQ(owner({-1, 0, 0}, {}), Component::accretor);
    EXPECT_EQ(owner({1.189, 0, 0}, {1, 0, 0}), Component::donor);
    EXPECT_EQ(owner({1.190, 0, 0}, {1, 0, 0}), Component::neither);
    EXPECT_EQ(owner({}, {}), Component::neither);
    EXPECT_EQ(owner({}, {0, 0, 1}), Component::neither);
    EXPECT_EQ(owner({0, 0, 1}, {0, 0, -1}), Component::donor);
    EXPECT_EQ(owner({0.6, 1, 0}, {-1, -1, 0}), Component::accretor);
    // Both point inward. Comparing unnormalized products would pick star one.
    EXPECT_EQ(owner({0.6, 1, 0}, {-0.1, -1, 0}), Component::donor);
    EXPECT_EQ(owner({0.6, 1, 0}, {1, 1, 0}), Component::neither);
}

TEST(BinaryComponents, OffsetAxisAndThreeDimensionalOrbit) {
    binary::Pair seed{};
    seed[0].add(2, {4, 7, -1}, {6, 4, 0});
    seed[1].add(1, {6, 7, 1}, {3, -2, 0});
    binary::Orbit const orbit(seed);
    EXPECT_DOUBLE_EQ(orbit.separation, std::sqrt(8.));
    EXPECT_DOUBLE_EQ(orbit.omega, -1.);
    binary::Partition const owner(orbit, seed, {5, 7, 0});
    EXPECT_EQ(owner({4, 7, -1}, {}), Component::accretor);
    EXPECT_EQ(owner({5, 7, 0}, {}), Component::neither);
    EXPECT_EQ(owner({5.5, 7, 0}, {}), Component::donor);
    EXPECT_EQ(owner({5.5, 7, 0}, {-0.6, 0, 0}), Component::accretor);
    EXPECT_EQ(owner({5, 7, 2}, {0, 0, -1}), Component::accretor);
}

TEST(BinaryComponents, ReassignsStreamAndExcludesExteriorGas) {
    binary::Pair seed{};
    seed[0].add(2, {-1, 0, 0}, {0, 2, 0});
    seed[1].add(2, {1, 0, 0}, {0, -2, 0});
    // Donor-origin material on the donor side flows toward the accretor.
    seed[1].add(0.2, {0.25, 0, 0}, {0, -0.05, 0});
    int passes = 1;
    auto const result = binary::identify(seed, {}, [&](auto visit) {
        ++passes;
        visit({-1, 0, 0}, {}, 2, {0, 2, 0});
        visit({1, 0, 0}, {}, 2, {0, -2, 0});
        visit({0.25, 0, 0}, {-1, 0, 0}, 0.2, {0, -0.05, 0});
        visit({3, 0, 0}, {}, 0.1, {0, 0.2, 0});
    });
    ASSERT_TRUE(result);
    EXPECT_EQ(passes, 5);
    EXPECT_EQ(result->partition({0.25, 0, 0}, {-1, 0, 0}), Component::accretor);
    EXPECT_EQ(result->partition({3, 0, 0}, {}), Component::neither);
    EXPECT_DOUBLE_EQ(result->stars[0].mass, 2.2);
    EXPECT_DOUBLE_EQ(result->stars[1].mass, 2);
    EXPECT_DOUBLE_EQ(result->orbit.center[0][0], -1.95 / 2.2);
    EXPECT_DOUBLE_EQ(result->orbit.separation, 1 + 1.95 / 2.2);
    EXPECT_DOUBLE_EQ(result->orbit.omega, -1);
    EXPECT_DOUBLE_EQ(result->angular[0], -2.0125);
    EXPECT_DOUBLE_EQ(result->angular[1], -2);
    EXPECT_DOUBLE_EQ(result->outsideMass, 0.1);
    EXPECT_DOUBLE_EQ(result->outsideAngular, 0.6);
}

TEST(BinaryComponents, UnresolvedStars) {
    binary::Pair seed{};
    seed[0].add(1, {-1, 0, 0}, {});
    auto const noPass = [](auto) { FAIL() << "Invalid seed visited the mesh"; };
    EXPECT_FALSE(binary::identify(seed, {}, noPass));
    seed[1] = seed[0];
    EXPECT_FALSE(binary::identify(seed, {}, noPass));
    seed[1].first[0] = 1;
    EXPECT_FALSE(binary::identify(seed, {}, [](auto visit) {
        visit({-1, 0, 0}, {}, 1, {});
    }));
}

}    // namespace
