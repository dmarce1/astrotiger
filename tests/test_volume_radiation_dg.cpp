#include <array>
#include <cmath>
#include <cstddef>
#include <vector>

#include <gtest/gtest.h>

#include "volume_radiation_dg.hpp"

namespace {

using namespace problems::volume;
namespace p2 = problems::volume::p2;

TEST(VolumeRadiationDg, ExactQuadraticMassAndFaceWeights) {
    constexpr p2::Modes inverse{1, 3, 3, 3, 5, 5, 5, 9, 9, 9};
    // Extend each face rule through the cell with independent normal Gauss nodes.
    double const g = std::sqrt(.6);
    double const normal[]{-g, 0., g}, weight[]{5. / 18, 4. / 9, 5. / 18};
    for (int face = 0; face < 6; ++face) {
        SCOPED_TRACE(face);
        std::array<p2::Modes, 10> mass{};
        for (int q = 0; q < 9; ++q) {
            auto const &node = p2::nodes[9 * face + q];
            Point x{node.value[1], node.value[2], node.value[3]};
            EXPECT_EQ(x[face / 2], face % 2 ? 1. : -1.);
            for (int m = 0; m < 10; ++m)
                EXPECT_NEAR(node.lift[m], node.lift[0] * inverse[m] * node.value[m], 1.e-14);
            for (int k = 0; k < 3; ++k) {
                x[face / 2] = normal[k];
                auto const b = p2::basis(x);
                for (int m = 0; m < 10; ++m)
                    for (int n = 0; n < 10; ++n)
                        mass[m][n] += weight[k] * node.lift[0] * b[m] * b[n];
            }
        }
        for (int m = 0; m < 10; ++m)
            for (int n = 0; n < 10; ++n)
                EXPECT_NEAR(mass[m][n] * inverse[m], m == n ? 1. : 0., 1.e-14);
    }
}

TEST(VolumeRadiationDg, ExactWeakAdvectionOfContinuousQuadratic) {
    // Prescribe one polynomial across a cell and its six neighbors. GLF jumps
    // vanish, leaving the exact derivative, including mixed and pure modes.
    Box const full({8, 32, 8}, {1, 4, 1});
    p2::Stage<p2::Pair> s(full, nullptr);
    int const i = 1 + s.box.stride[1] + s.box.stride[2];
    p2::Modes const c{4., .12, -.09, .13, .03, -.02, .01, .06, -.07, .04};
    double const dt = .04 * s.box.h[0];
    auto const predict = [&](int j, p2::Modes const &m) {
        for (int k = 0; k < 10; ++k)
            s.u[j][k] = {m[k], m[k]};
        s.predict(j, dt, 0);
        EXPECT_FALSE(s.limited[j]);
    };
    predict(i, c);
    for (int d = 0; d < 3; ++d) {
        for (int sign : {-1, 1}) {
            double const offset = 2 * sign;
            auto neighbor = c;
            neighbor[0] += offset * c[1 + d] + 6 * c[4 + d];
            neighbor[1 + d] += 3 * offset * c[4 + d];
            for (int j = 0; j < 3; ++j)
                if (j != d)
                    neighbor[1 + j] += offset * c[10 - d - j];
            predict(i + sign * s.box.stride[d], neighbor);
        }
    }
    s.correct(i, dt, 0);
    for (int ray = 0; ray < 2; ++ray) {
        double const y = std::sqrt(.5), x = ray == 0 ? y : -y;
        p2::Modes const derivative{x * c[1] + y * c[2], 3 * x * c[4] + y * c[9],
            x * c[9] + 3 * y * c[5], x * c[8] + y * c[7]};
        for (int k = 0; k < 10; ++k)
            EXPECT_NEAR(s.u[i][k][ray], c[k] - 2 * dt / s.box.h[0] * derivative[k], 1.e-14);
    }
}

TEST(VolumeRadiationDg, LimiterPreservesMeanAndCommonScale) {
    p2::Cell<M1> u{}, rhs{};
    p2::Packets<M1> out{};
    u[0] = {1, .1, 0, 0};
    u[1] = {0, 0, .02, 0};
    // Positive on every face, but negative at the cell center.
    for (int k = 4; k <= 6; ++k)
        u[k][0] = .8;
    auto const original = u;
    ASSERT_FALSE(p2::valid(p2::evaluate(u, p2::basis({}))));
    ASSERT_TRUE(p2::prepare(u, out, rhs, 0, 0., nullptr));
    EXPECT_EQ(u[0], original[0]);
    double const theta = u[4][0] / original[4][0];
    EXPECT_GT(theta, 0.);
    EXPECT_LT(theta, 1.);
    for (int k = 1; k < 10; ++k)
        for (int f = 0; f < 4; ++f)
            EXPECT_NEAR(u[k][f], theta * original[k][f], 1.e-14);
    EXPECT_TRUE(p2::valid(p2::evaluate(u, p2::basis({}))));
    for (auto const &node : p2::nodes)
        EXPECT_TRUE(p2::valid(p2::evaluate(u, node.value)));
}

TEST(VolumeRadiationDg, SphereEmissionUpdatesOnlyMeanAndDampsEveryMode) {
    Box const full({4, 4, 4}, {4, 4, 4});
    problems::volume::Setup const sphere("emitting_sphere", 1, 4);
    p2::Stage<M1> emitter(full, &sphere);
    int const i = emitter.box.size() - 1;
    ASSERT_EQ(emitter.kappa[i], 8.);
    emitter.u[i][0] = {.5, .08, .03, -.04};
    for (int k = 1; k < 10; ++k)
        emitter.u[i][k] = {.001 * k, -.002, .003, -.001};
    auto transparent = emitter;
    transparent.kappa[i] = 0;
    double const dt = .01;
    emitter.predict(i, dt, 0);
    transparent.predict(i, dt, 0);
    ASSERT_FALSE(emitter.limited[i]);
    EXPECT_NEAR(emitter.budget[i], 8 * dt * (1 - .5), 1.e-14);
    for (int k = 0; k < 10; ++k)
        for (int f = 0; f < 4; ++f) {
            double const equilibrium = k == 0 && f == 0 ? 1. : 0.;
            EXPECT_NEAR(emitter.u[i][k][f] - transparent.u[i][k][f],
                8 * dt * (equilibrium - emitter.saved[i][k][f]), 1.e-14);
        }
}

template <class U>
void checkBeamFlux() {
    for (p2::Pair const a : {p2::Pair{1., 0.}, p2::Pair{0., 1.}, p2::Pair{.23, .84},
             p2::Pair{.5, .5}}) {
        U const u = p2::moments<U>(a);
        auto const direct = fluxes(u, false);
        auto const pair = p2::physical(a);
        for (int d = 0; d < 3; ++d) {
            U const reduced = p2::moments<U>(pair[d]);
            for (std::size_t f = 0; f < u.size(); ++f)
                EXPECT_NEAR(reduced[f], direct[d][f], 2.e-13);
        }
    }
}

TEST(VolumeRadiationDg, TwoIntensitiesMatchFullMomentFluxes) {
    checkBeamFlux<M2>();
    checkBeamFlux<M3>();
}

template <class U>
void checkInlet() {
    Box const full({4, 16, 4}, {1, 4, 1});
    p2::Stage<U> s(full, nullptr);
    double const dt = .01;
    for (int i = 0; i < s.box.size(); ++i)
        s.predict(i, dt, 0);
    double net = 0;
    for (int i = 0; i < s.box.size(); ++i) {
        s.correct(i, dt, 0);
        net += s.budget[i];
    }
    std::vector<M1> field(full.size());
    s.extract(field, full);
    double sum = 0;
    for (int i = 0; i < full.size(); ++i) {
        auto const pos = full.index(i);
        int const j = i + full.n[0] - 1 - 2 * pos[0];
        EXPECT_NEAR(field[i][0], field[j][0], 1.e-15);
        EXPECT_NEAR(field[i][1], -field[j][1], 1.e-15);
        sum += field[i][0];
    }
    double const h = full.h[0];
    EXPECT_NEAR(sum, 4 * net, 1.e-14);
    EXPECT_NEAR(sum * h * h * h, 2 * .1 * .1 * std::sqrt(.5) * dt, 1.e-15);
}

TEST(VolumeRadiationDg, VacuumStartupConservesBothBeamApertures) {
    checkInlet<M1>();
    checkInlet<p2::Pair>();
}

}    // namespace
