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

TEST(DustTransport, UnsplitPeriodicAdvectionIntoVacuum) {
    Mesh mesh(4);
    EXPECT_TRUE(std::isinf(mesh.timeStep()));
    auto const start = mesh.index({3, 0, 3});
    mesh[start] = {8, {8, -16, 8}};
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
        mass += u.rho;
    }
    EXPECT_DOUBLE_EQ(mass, 8);
}

TEST(DustTransport, NonuniformCounterflowsConserveAllFourFields) {
    Mesh mesh(5);
    for (std::size_t i = 0; i < mesh.size(); ++i) {
        if (i % 7)
            mesh[i] = {1. + (i % 5), {double(i % 3) - 1, double(i % 4) - 1, double(i % 6) - 3}};
    }
    auto const totals = [&] {
        std::array<long double, 4> sum{};
        for (std::size_t i = 0; i < mesh.size(); ++i) {
            sum[0] += mesh[i].rho;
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
    for (int d = 0; d < 4; ++d)
        EXPECT_NEAR(after[d], before[d], 2.e-12);
}

TEST(DustTransport, InvalidInputsAndRejectedSteps) {
    constexpr auto inf = std::numeric_limits<double>::infinity();
    EXPECT_THROW(Mesh(0), std::invalid_argument);
    EXPECT_THROW(Mesh(-1), std::invalid_argument);
    EXPECT_THROW(Mesh(std::numeric_limits<int>::max()), std::length_error);
    EXPECT_THROW(dust::validate({-1, {}}), std::domain_error);
    EXPECT_THROW(dust::validate({inf, {}}), std::domain_error);
    EXPECT_THROW(dust::validate({1, {0, 0, inf}}), std::domain_error);
    EXPECT_THROW(dust::validate({0, {0, 1, 0}}), std::domain_error);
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
