#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <stdexcept>

#include <gtest/gtest.h>

#include "dust_transport.hpp"

namespace {

using dust::Mesh;
using dust::State;
using dust::Vector;

TEST(DustTransport, PressurelessRiemannFlux) {
    using dust::transport_detail::transfer;
    // dt/dx = 1/8. A denser right stream wins despite moving more slowly.
    State const a{1, {2, 3, -1}}, b{16, {-16, 4, 8}};
    auto const f = transfer(a, b, 0, .03125, 4);
    EXPECT_DOUBLE_EQ(f.rho, -2);
    EXPECT_EQ(f.momentum, (Vector{2, -.5, -1}));
    EXPECT_EQ(transfer(b, a, 0, .03125, 4).momentum, Vector{});
    EXPECT_DOUBLE_EQ(transfer(b, a, 0, .03125, 4).rho, 0);

    // Equal and opposite incident speeds at equal density give zero mass
    // flux but transport normal and transverse momentum through the shock.
    auto const shock = transfer(a, {1, {-2, -1, -1}}, 0, .03125, 4);
    EXPECT_DOUBLE_EQ(shock.rho, 0);
    EXPECT_EQ(shock.momentum, (Vector{.5, .5, 0}));
    EXPECT_DOUBLE_EQ(transfer(a, State{}, 0, .03125, 4).rho, .25);
    EXPECT_DOUBLE_EQ(transfer(State{}, a, 0, .03125, 4).rho, 0);
    EXPECT_DOUBLE_EQ(transfer(a, {1, {3, 1, 1}}, 0, .03125, 4).rho, .25);
}

TEST(DustTransport, EqualIncidentMomentumFluxesCenterTheCollision) {
    // Both m^2/rho are exactly 2. Dividing by rounded square roots
    // separately can choose a single donor instead of the stationary shock.
    Mesh mesh(2);
    auto const right = mesh.index({1, 0, 0});
    mesh[0] = {2, {2, 0, 0}};
    mesh[right] = {18, {-6, 0, 0}};
    auto const flux = [&](double m) {
        return dust::transport_detail::transfer(mesh[0], {18, {m, 0, 0}}, 0, .25, 2).rho;
    };
    EXPECT_DOUBLE_EQ(flux(-6), -1);
    EXPECT_DOUBLE_EQ(flux(std::nextafter(-6., 0.)), 1);
    EXPECT_DOUBLE_EQ(flux(std::nextafter(-6., -7.)), -3);
    mesh.transport(mesh.timeStep());
    EXPECT_DOUBLE_EQ(mesh[0].rho, 3);
    EXPECT_DOUBLE_EQ(mesh[right].rho, 17);
    EXPECT_DOUBLE_EQ(mesh[0].momentum[0], 1);
    EXPECT_DOUBLE_EQ(mesh[right].momentum[0], -5);
}

TEST(DustTransport, ResolveCollisionsBeyondExtendedPrecision) {
    using dust::transport_detail::transfer;
    auto const flux = [](State const& l, State const& r) {
        return transfer(l, r, 0, .25, 1).rho;
    };
    // Both incident fluxes equal scale * a^2. Rounding a^2 alone loses
    // the last bit before the density factor enters the comparison.
    double const a = 1 + 0x1p-32, p = 1 + 0x1p-8;
    for (double const scale : {0x1p-850, 1., 0x1p850}) {
        State const l{scale * p * p, {scale * a * p, 0, 0}};
        State const r{scale, {-scale * a, 0, 0}};
        EXPECT_EQ(flux(l, r), .5 * (flux(l, {}) + flux({}, r)));
        EXPECT_EQ(flux(r, l), 0.);
    }
    // A nonzero difference of 2^-104 in the cross products is not a tie.
    State const l{1 + 0x1p-51, {1 + 0x1p-52, 0, 0}};
    State const r{1, {-1, 0, 0}};
    EXPECT_EQ(flux(l, r), flux(l, {}));
    EXPECT_EQ(flux({1, {1, 0, 0}}, {l.rho, {-l.momentum[0], 0, 0}}), -flux(l, {}));
}

TEST(DustTransport, UniformTransportCancelsBeforeUpdatingLargeFields) {
    Mesh mesh(2);
    for (double const velocity : {-1., 1.}) {
        State const uniform{0x1.8p1023, {velocity * 0x1.8p1023, 0., 0.}};
        for (std::size_t i = 0; i < mesh.size(); ++i)
            mesh[i] = uniform;
        mesh.transport(mesh.timeStep());
        for (std::size_t i = 0; i < mesh.size(); ++i) {
            EXPECT_EQ(mesh[i].rho, uniform.rho);
            EXPECT_EQ(mesh[i].momentum, uniform.momentum);
        }
    }
}

TEST(DustTransport, UnsplitPeriodicAdvectionIntoVacuum) {
    Mesh mesh(4);
    EXPECT_TRUE(std::isinf(mesh.timeStep()));
    auto const start = mesh.index({3, 0, 3});
    mesh[start] = {8, {8, -16, 8}, 12};
    ASSERT_DOUBLE_EQ(mesh.timeStep(), .03125);
    mesh.transport(mesh.timeStep());
    EXPECT_DOUBLE_EQ(mesh[start].rho, 4);
    EXPECT_DOUBLE_EQ(mesh[mesh.index({0, 0, 3})].rho, 1);
    EXPECT_DOUBLE_EQ(mesh[mesh.index({3, 3, 3})].rho, 2);
    EXPECT_DOUBLE_EQ(mesh[mesh.index({3, 0, 0})].rho, 1);
    double mass = 0;
    for (std::size_t i = 0; i < mesh.size(); ++i) {
        auto const& u = mesh[i];
        EXPECT_EQ(u.momentum, (Vector{u.rho, -2 * u.rho, u.rho}));
        EXPECT_EQ(u.thermal, 1.5 * u.rho);
        mass += u.rho;
    }
    EXPECT_DOUBLE_EQ(mass, 8);
}

TEST(DustTransport, NonuniformCounterflowsConserveAllFiveFields) {
    Mesh mesh(5);
    for (std::size_t i = 0; i < mesh.size(); ++i) {
        if (i % 7)
            mesh[i] = {1. + (i % 5), {double(i % 3) - 1, double(i % 4) - 1, double(i % 6) - 3},
                .125 * (i % 19)};
    }
    auto const totals = [&] {
        std::array<long double, 5> sum{};
        for (std::size_t i = 0; i < mesh.size(); ++i) {
            sum[0] += mesh[i].rho;
            sum[4] += mesh[i].thermal;
            for (int d = 0; d < 3; ++d)
                sum[d + 1] += mesh[i].momentum[d];
        }
        return sum;
    };
    auto const before = totals();
    for (int n = 0; n < 20; ++n)
        mesh.transport(mesh.timeStep());
    for (std::size_t i = 0; i < mesh.size(); ++i)
        EXPECT_GE(mesh[i].rho, 0);
    auto const after = totals();
    for (int d = 0; d < 5; ++d)
        EXPECT_NEAR(after[d], before[d], 2.e-12);
}

TEST(DustTransport, AllBinsUseOneMeshAndTheFastestBinSetsTheStep) {
    Mesh mesh(4, 9);
    ASSERT_EQ(mesh.size(), 64u);
    ASSERT_EQ(mesh.bins(), 9u);
    ASSERT_EQ(mesh.cell(0).size(), mesh.bins());
    for (std::size_t s = 0; s < mesh.bins(); ++s)
        mesh(0, s) = {2., {s % 2 ? -1. : 1., -double(s), 0.}};
    double const limit = .125 / 4.5;
    ASSERT_DOUBLE_EQ(mesh.timeStep(), limit);
    EXPECT_THROW(mesh.transport(2 * limit), std::invalid_argument);
    mesh.transport(limit);
    for (std::size_t s = 0; s < mesh.bins(); ++s) {
        Mesh reference(4);
        reference[0] = {2., {s % 2 ? -1. : 1., -double(s), 0.}};
        reference.transport(limit);
        for (std::size_t i = 0; i < mesh.size(); ++i) {
            EXPECT_EQ(mesh.cell(i)[s].rho, reference[i].rho);
            EXPECT_EQ(mesh(i, s).momentum, reference[i].momentum);
        }
    }
}

TEST(DustTransport, InvalidInputsAndRejectedSteps) {
    constexpr auto inf = std::numeric_limits<double>::infinity();
    EXPECT_THROW(Mesh(2, 0), std::invalid_argument);
    EXPECT_THROW(Mesh(2, std::numeric_limits<std::size_t>::max()), std::length_error);
    EXPECT_THROW(Mesh(0), std::invalid_argument);
    EXPECT_THROW(Mesh(-1), std::invalid_argument);
    EXPECT_THROW(Mesh(std::numeric_limits<int>::max()), std::length_error);
    EXPECT_THROW(dust::validate({-1, {}}), std::domain_error);
    EXPECT_THROW(dust::validate({inf, {}}), std::domain_error);
    EXPECT_THROW(dust::validate({1, {0, 0, inf}}), std::domain_error);
    EXPECT_THROW(dust::validate({0, {0, 1, 0}}), std::domain_error);
    EXPECT_THROW(dust::validate({0, {}, 1.}), std::domain_error);
    EXPECT_THROW(dust::validate({1, {}, -1.}), std::domain_error);
    EXPECT_THROW(dust::validate({1, {}, inf}), std::domain_error);
    EXPECT_THROW(dust::validate({1, {}, std::numeric_limits<double>::quiet_NaN()}), std::domain_error);
    Mesh mesh(2);
    mesh[0] = {1, {0, -1, 0}};
    mesh.transport(0);
    EXPECT_THROW(mesh.transport(-.01), std::invalid_argument);
    EXPECT_THROW(mesh.transport(inf), std::invalid_argument);
    EXPECT_THROW(mesh.transport(std::nextafter(mesh.timeStep(), inf)), std::invalid_argument);
    mesh[7].rho = -1;
    EXPECT_THROW(mesh.transport(.01), std::domain_error);
    EXPECT_DOUBLE_EQ(mesh[0].rho, 1);
    EXPECT_EQ(mesh[0].momentum, (Vector{0, -1, 0}));
    EXPECT_DOUBLE_EQ(mesh[2].rho, 0);
}

}    // namespace
