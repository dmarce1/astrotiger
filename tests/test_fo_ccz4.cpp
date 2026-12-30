#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <stdexcept>
#include <string>

#include <gtest/gtest.h>

#include "fo_ccz4_dg.hpp"
#include "fo_ccz4_wave.hpp"
#include "problems.hpp"

namespace fo_ccz4 {
namespace {

TEST(FoCcz4, ProjectionAndInvalidMetric) {
    auto u = minkowski();
    u[metric(0, 0)] = 4;
    u[metric(0, 1)] = 2;
    u[metric(1, 1)] = 3;
    for (int start : {at(0, 0), D(0, 0, 0), D(1, 0, 0), D(2, 0, 0)}) {
        u[start] = 2;
        u[start + 1] = 3;
        u[start + 3] = -1;
    }
    project(u);
    EXPECT_NEAR(u[metric(0, 0)], 2, 1e-14);
    EXPECT_NEAR(u[metric(0, 1)], 1, 1e-14);
    EXPECT_NEAR(u[metric(1, 1)], 1.5, 1e-14);
    EXPECT_NEAR(u[metric(2, 2)], 0.5, 1e-14);
    for (int start : {at(0, 0), D(0, 0, 0), D(1, 0, 0), D(2, 0, 0)}) {
        double const tr = 0.75 * u[start] - u[start + 1] + u[start + 3] + 2 * u[start + 5];
        EXPECT_NEAR(tr, 0, 2e-14);
    }
    u[metric(1, 1)] = -1;
    u[metric(2, 2)] = -1;
    EXPECT_THROW(project(u), std::domain_error);
}

TEST(FoCcz4, DampingAndSignalSpeeds) {
    auto u = minkowski();
    Parameters p;
    p.k1 = 0.4;
    p.k2 = 0.5;
    u[theta] = 0.2;
    u[gammaHat + 1] = -0.25;
    auto const r = rhs(u, {}, p);
    EXPECT_NEAR(r[theta], -0.2, 1e-15);
    EXPECT_NEAR(r[K], -0.36, 1e-15);
    EXPECT_NEAR(r[gammaHat + 1], 0.1, 1e-15);
    EXPECT_DOUBLE_EQ(r[logAlpha], 0.4);
    EXPECT_DOUBLE_EQ(maxSpeed(u, 0, p), 1);
    p.harmonic = false;
    p.frozenShift = false;
    EXPECT_DOUBLE_EQ(maxSpeed(u, 0, p), std::sqrt(2.0));
    p.f = 3;
    u[beta + 1] = -0.25;
    EXPECT_DOUBLE_EQ(maxSpeed(u, 1, p), 2.25);
    p.mu = 18;
    EXPECT_DOUBLE_EQ(maxSpeed(u, 1, p), 3.25);
    p.mu = 0;
    EXPECT_THROW(p.validate(), std::invalid_argument);
}

TEST(FoCcz4, ExtremeGeometryCurvature) {
    // (12e-g) with K=3t and diagonal shear (2,-1,-1)t. Both terms
    // in 2K^2/3 - A_ij A^ij exceed double, but cancel exactly.
    constexpr double t = 0x1p512;
    auto u = minkowski();
    u[logAlpha] = std::log(1. / 16);
    u[K] = 3 * t;
    u[at(0, 0)] = 2 * t;
    u[at(1, 1)] = u[at(2, 2)] = -t;
    double const v = (std::exp(u[logAlpha]) * t) * t;
    auto const r = rhs(u, {});
    EXPECT_DOUBLE_EQ(r[K], 9 * v);
    EXPECT_EQ(r[theta], 0.);
    EXPECT_DOUBLE_EQ(r[at(0, 0)], -2 * v);
    EXPECT_DOUBLE_EQ(r[at(1, 1)], -5 * v);
    EXPECT_DOUBLE_EQ(r[at(2, 2)], -5 * v);
    EXPECT_DOUBLE_EQ(r[logAlpha], -3 * (v / t));
    EXPECT_DOUBLE_EQ(r[logPhi], v / t);
    EXPECT_DOUBLE_EQ(r[metric(0, 0)], -4 * (v / t));
}

TEST(FoCcz4, ExtremeGeometrySmallLapse) {
    auto u = minkowski();
    u[logAlpha] = std::log(0x1p-192);
    u[K] = 0x1p600;
    u[theta] = 0x1p598;
    Parameters p;
    p.k0 = -0x1p599;
    p.k1 = 0x1p598;
    double const a = std::exp(u[logAlpha]);
    double const v = (a * u[K]) * u[K];
    auto const r = rhs(u, {}, p);
    EXPECT_DOUBLE_EQ(r[logAlpha], -a * u[K]);
    EXPECT_DOUBLE_EQ(r[K], (5. / 16) * v);
    EXPECT_NEAR(r[theta] / v, -1. / 24, 1.e-15);
}

TEST(FoCcz4, ExtremeGeometryShift) {
    // The two unrepresentable products in each entry of B^2 cancel.
    constexpr double t = 0x1p512;
    auto u = minkowski();
    u[B(0, 0)] = u[B(0, 1)] = t;
    u[B(1, 0)] = u[B(1, 1)] = -t;
    u[beta] = 0.5;
    u[driver] = t;
    Parameters p;
    p.frozenShift = false;
    p.f = 0.5;
    p.eta = t / 4;
    State expected{};
    expected[metric(0, 0)] = 2 * t;
    expected[metric(1, 1)] = -2 * t;
    expected[beta] = t;
    expected[beta + 1] = t / 2;
    expected[driver] = -0x1p1022;
    EXPECT_EQ(rhs(u, {}, p), expected);
}

TEST(FoCcz4, ExtremeGeometryDerivatives) {
    // For d_x P_x = d, Ricci = diag(2,1,1)d. Exercise the derivative
    // trigger alone before cancelling R against the shear norm.
    auto u = minkowski();
    u[logAlpha] = std::log(1. / 8);
    Gradient du{};
    du[0][P] = 0x1p1023;
    double const v = std::exp(u[logAlpha]) * du[0][P];
    auto const r = rhs(u, du);
    EXPECT_DOUBLE_EQ(r[K], 4 * v);
    EXPECT_DOUBLE_EQ(r[theta], 2 * v);
    EXPECT_NEAR(r[at(0, 0)] / v, 2. / 3, 1.e-15);
    auto const face = normalProduct(u, du[0], 0);
    for (std::size_t i = 0; i < r.size(); ++i) {
        EXPECT_EQ(face[i], -r[i]) << i;
    }
    u[at(0, 0)] = 0x1p512;
    u[at(1, 1)] = -0x1p512;
    EXPECT_EQ(rhs(u, du)[theta], 0.);
    EXPECT_EQ(constraints(u, du).hamiltonian, 0.);
}

TEST(FoCcz4, OrderingModesAndTraceGradient) {
    Parameters p;
    p.frozenShift = false;
    p.harmonic = false;
    Gradient du{};
    du[0][D(1, 0, 2)] = 1;
    du[0][B(1, 2)] = 1;
    auto const r = rhs(minkowski(), du, p);
    EXPECT_DOUBLE_EQ(r[B(1, 2)], p.mu);
    EXPECT_DOUBLE_EQ(r[D(1, 0, 2)], 0.25);
    du = {};
    du[0][at(1, 1)] = 3;
    auto const t = rhs(minkowski(), du, p);
    EXPECT_DOUBLE_EQ(t[A], -6);
    EXPECT_DOUBLE_EQ(t[P], 1);
    EXPECT_DOUBLE_EQ(t[gammaHat], 6);
    EXPECT_DOUBLE_EQ(t[driver], 6);
    EXPECT_DOUBLE_EQ(t[D(0, 0, 0)], 1);
    EXPECT_DOUBLE_EQ(t[D(0, 1, 1)], -2);
    EXPECT_DOUBLE_EQ(t[D(0, 2, 2)], 1);
    EXPECT_DOUBLE_EQ(rhs(minkowski(), du)[D(0, 0, 0)], 1);
}

TEST(FoCcz4, ExtremeFaceShiftSpeed) {
    Parameters p;
    p.frozenShift = false;
    p.f = 0x1p1023;
    auto const left = minkowski();
    auto right = left;
    right[driver] = 2;
    // Both 4f/3 and f times the jump exceed double. The characteristic
    // speed and the two half contributions in the B equation are finite.
    double const speed = 2 * std::sqrt(p.f / 3);
    EXPECT_DOUBLE_EQ(maxSpeed(left, 0, p), speed);
    auto const face = fluctuations(left, right, 0, p);
    EXPECT_EQ(face.left[B(0, 0)], -p.f);
    EXPECT_EQ(face.right[B(0, 0)], -p.f);
    EXPECT_DOUBLE_EQ(face.left[driver], -speed);
    EXPECT_DOUBLE_EQ(face.right[driver], speed);
}

TEST(FoCcz4, ExtremeFaceLapseAndCleaning) {
    auto u = minkowski();
    Parameters p;
    p.harmonic = false;
    // 2 alpha overflows before the gauge speed is multiplied by phi.
    u[logAlpha] = 709.5;
    u[logPhi] = -u[logAlpha];
    EXPECT_DOUBLE_EQ(maxSpeed(u, 0, p), 1.);
    EXPECT_EQ(fluctuations(u, u, 0, p).left, State{});

    // The inverse metric factor 1/4 brings the cleaning speed back
    // into range. e^2 cannot be evaluated in double even for zero R.
    u = minkowski();
    u[metric(0, 0)] = u[metric(1, 1)] = u[metric(2, 2)] = 16;
    u[logAlpha] = std::log(4.);
    p.e = 0x1p1023;
    State jump{};
    jump[A] = 1;
    EXPECT_DOUBLE_EQ(maxSpeed(u, 0, p), p.e);
    EXPECT_EQ(normalProduct(u, jump, 0, p)[theta], 0.);
    auto v = u;
    v[A] = 1;
    auto const face = fluctuations(u, v, 0, p);
    EXPECT_EQ(face.left[theta], 0.);
    EXPECT_DOUBLE_EQ(face.left[A], -p.e / 2);
    EXPECT_DOUBLE_EQ(face.right[A], p.e / 2);
}

TEST(FoCcz4, ExtremeFaceMovingDriver) {
    constexpr double t = 0x1p1023;
    Parameters p;
    p.frozenShift = false;
    p.f = 0.25;
    for (int d = 0; d < 3; ++d) {
        auto l = minkowski(), r = l;
        l[beta + d] = r[beta + d] = 0.25;
        l[driver] = -t;
        r[driver] = t;
        for (bool advect : {false, true}) {
            p.advectShift = advect;
            auto const face = fluctuations(l, r, d, p);
            EXPECT_EQ(face.left[driver], (advect ? -1.5 : -1.25) * t);
            EXPECT_EQ(face.right[driver], (advect ? 1. : 1.25) * t);
            EXPECT_EQ(face.left[B(d, 0)], -t / 4);
            EXPECT_EQ(face.right[B(d, 0)], -t / 4);
            auto const reverse = fluctuations(r, l, d, p);
            for (std::size_t i = 0; i < l.size(); ++i) {
                EXPECT_EQ(face.left[i], -reverse.left[i]);
                EXPECT_EQ(face.right[i], -reverse.right[i]);
            }
        }
        // A finite, equal shift must survive midpoint formation. Here
        // advection cancels viscosity exactly on one side.
        l[beta + d] = r[beta + d] = t;
        l[driver] = 0;
        r[driver] = 1.5;
        auto const face = fluctuations(l, r, d, p);
        EXPECT_EQ(face.left[driver], -1.5 * t);
        EXPECT_EQ(face.right[driver], 0.);
        EXPECT_EQ(face.left[B(d, 0)], -3. / 16);
    }
}

TEST(FoCcz4, ExtremeFaceViscosity) {
    constexpr double t = 0x1p1023;
    auto l = minkowski(), r = l;
    l[beta + 1] = -t;
    r[beta + 1] = t;
    // The transverse shift has no principal column, and a frozen
    // driver must stay fixed for either choice of numerical viscosity.
    l[driver] = -t;
    r[driver] = t;
    auto const hllem = fluctuations(l, r, 0);
    EXPECT_EQ(hllem.left, State{});
    EXPECT_EQ(hllem.right, State{});
    auto const rusanov = fluctuations(l, r, 0, {}, Viscosity::rusanov);
    EXPECT_EQ(rusanov.left[beta + 1], -t);
    EXPECT_EQ(rusanov.right[beta + 1], t);
    EXPECT_EQ(rusanov.left[driver], 0.);
    EXPECT_EQ(rusanov.right[driver], 0.);
}

TEST(FoCcz4, PrincipalPartAndPathFluctuations) {
    auto u = minkowski();
    Gradient du{};
    for (std::size_t i = 0; i < u.size(); ++i) {
        u[i] += 0.05 * std::sin(3.7 * i);
        for (int k = 0; k < 3; ++k) {
            du[k][i] = std::cos(0.9 * i + k);
        }
    }
    for (bool frozen : {false, true}) {
        Parameters p;
        p.frozenShift = frozen;
        p.harmonic = frozen;
        p.k0 = 0.2;
        p.invTau = 1.5;
        auto const source = rhs(u, {}, p);
        auto const r = rhs(u, du, p);
        auto sum = r;
        for (int k = 0; k < 3; ++k) {
            auto const action = normalProduct(u, du[k], k, p);
            for (std::size_t f = 0; f < sum.size(); ++f) {
                sum[f] += action[f];
            }
        }
        for (std::size_t i = 0; i < u.size(); ++i) {
            EXPECT_NEAR(sum[i], source[i], 2e-14) << i;
        }
        auto v = u;
        for (int i = 0; i < firstPde; ++i) {
            v[i] += 0.01;
        }
        auto const stationary = fluctuations(u, v, 1, p);
        EXPECT_EQ(stationary.left, State{});
        EXPECT_EQ(stationary.right, State{});
        v[theta] += 0.1;
        auto const a = fluctuations(u, v, 1, p);
        auto const b = fluctuations(v, u, 1, p);
        EXPECT_LT(a.left[theta], 0);
        EXPECT_GT(a.right[theta], 0);
        for (std::size_t f = 0; f < u.size(); ++f) {
            EXPECT_NEAR(a.left[f] + b.left[f], 0, 1e-15);
            EXPECT_NEAR(a.right[f] + b.right[f], 0, 1e-15);
        }
        State mid{}, jump{};
        for (std::size_t f = 0; f < u.size(); ++f) {
            mid[f] = (u[f] + v[f]) / 2;
            jump[f] = v[f] - u[f];
        }
        auto const path = normalProduct(mid, jump, 1, p);
        for (std::size_t f = 0; f < u.size(); ++f) {
            EXPECT_NEAR(a.left[f] + a.right[f], path[f], 1e-15);
        }
    }
}

TEST(FoCcz4Dg, FlatSpacetime) {
    Parameters p;
    p.harmonic = p.frozenShift = false;
    Dg<3, 3> grid(2, p);
    EXPECT_THROW(grid.step(0.01), std::logic_error);
    grid.initialize([](auto const &) { return minkowski(); });
    EXPECT_THROW(grid.step(0), std::invalid_argument);
    EXPECT_THROW(grid.stableStep(-1), std::invalid_argument);
    double const dt = grid.stableStep(0.5);
    EXPECT_NEAR(dt, 0.5 / (30 * std::sqrt(2.0)), 1e-15);
    grid.step(dt);
    double volume = 0;
    grid.forEachNodeWithGradient([&](auto const &, State const &u, double weight, Gradient const &du) {
        EXPECT_EQ(u, minkowski());
        EXPECT_EQ(du, Gradient{});
        volume += weight;
    });
    EXPECT_NEAR(volume, 1, 1e-14);
}

template <int dimensions, int order>
double waveError(int cells, int axis, double end) {
    Dg<dimensions, order> grid(cells);
    grid.initialize([&](auto const &x) { return gaugeWave(x, 0, 0.1, axis); });
    for (double t = 0; t < end;) {
        double const dt = std::min(grid.stableStep(0.5), end - t);
        grid.step(dt);
        t += dt;
    }
    double error = 0;
    grid.forEachNode([&](auto const &x, State const &u, double weight) {
        auto const exact = gaugeWave(x, end, 0.1, axis);
        for (std::size_t i = 0; i < u.size(); ++i) {
            error += weight * (u[i] - exact[i]) * (u[i] - exact[i]);
        }
    });
    return std::sqrt(error);
}

TEST(FoCcz4Dg, ProblemDriver) {
    std::string const restart;
    problems::Run run{"gauge_wave", 0.1, 8, 1, false, 0, restart, 0};
    EXPECT_THROW(problems::runFoCcz4(run), std::invalid_argument);
    for (int n : {2, 3, 4}) {
        run.order = n;
        EXPECT_NO_THROW(problems::runFoCcz4(run));
    }
}

TEST(FoCcz4Dg, GaugeWaveRefinement) {
    double const coarse = waveError<1, 3>(8, 0, 0.2);
    double const fine = waveError<1, 3>(16, 0, 0.2);
    EXPECT_LT(fine, 0.32 * coarse);
    EXPECT_LT(fine, 0.01);
    double const high = waveError<1, 4>(16, 0, 0.2);
    EXPECT_LT(high, 0.2 * fine);
}

TEST(FoCcz4Dg, PeriodicFaceOrdering) {
    // One identical step in each direction exercises all streamed face traces.
    double const reference = waveError<1, 2>(3, 0, 0.005);
    for (int axis = 0; axis < 3; ++axis) {
        EXPECT_NEAR((waveError<3, 2>(3, axis, 0.005)), reference, 1e-14);
    }
    EXPECT_NEAR((waveError<2, 2>(3, 1, 0.005)), reference, 1e-14);
}

} // namespace
} // namespace fo_ccz4
