// Pointwise checks independent of the DG discretization.
#include <array>
#include <cmath>
#include <cstddef>
#include <numbers>
#include <stdexcept>

#include <gtest/gtest.h>

#include "fo_ccz4_wave.hpp"

namespace fo_ccz4 {
namespace {

using Position = std::array<double, 3>;

// Differentiate the exact data in each direction separately. The evolution
// operator never supplies a derivative to the reference solution.
State derivative(auto const &sample) {
    constexpr double h = 3e-5;
    auto const a = sample(-2 * h), b = sample(-h), c = sample(h), d = sample(2 * h);
    State result{};
    for (std::size_t i = 0; i < result.size(); ++i) {
        result[i] = (8 * (c[i] - b[i]) - (d[i] - a[i])) / (12 * h);
    }
    return result;
}

void checkVacuum(auto const &exact, Position const &x, double time, Parameters const &parameters,
    double clockRate = 1) {
    auto const u = exact(x, time);
    Gradient grad{};
    constexpr double tol = 2e-8;
    for (int k = 0; k < 3; ++k) {
        grad[k] = derivative([&](double offset) {
            auto shifted = x;
            shifted[k] += offset;
            return exact(shifted, time);
        });
        EXPECT_NEAR(u[A + k], grad[k][logAlpha], tol);
        EXPECT_NEAR(u[P + k], grad[k][logPhi], tol);
        for (int i = 0; i < 3; ++i) {
            EXPECT_NEAR(u[B(k, i)], grad[k][beta + i], tol);
            for (int j = i; j < 3; ++j) {
                EXPECT_NEAR(u[D(k, i, j)], 0.5 * grad[k][metric(i, j)], tol);
            }
        }
    }
    auto const residual = constraints(u, grad);
    EXPECT_NEAR(residual.hamiltonian, 0, tol);
    for (double m : residual.momentum) {
        EXPECT_NEAR(m, 0, tol);
    }
    auto const dt = derivative([&](double offset) { return exact(x, time + offset); });
    auto const actual = rhs(u, grad, parameters);
    for (std::size_t i = 0; i < u.size(); ++i) {
        double const expected = clockRate * dt[i];
        EXPECT_NEAR(actual[i], expected, tol * (1 + std::abs(expected))) << "field " << i;
    }
}

TEST(FoCcz4Wave, AdmInitialData) {
    AdmData data;
    EXPECT_EQ(fromAdm(data), minkowski());
    data.lapse = 0;
    EXPECT_THROW(fromAdm(data), std::domain_error);

    // Directly differentiate the physical line element (52).
    Position const x{0.4, 0.08, 0.7};
    for (int axis = 0; axis < 3; ++axis) {
        double const phase = 2 * std::numbers::pi * x[axis];
        double const h = 1 - 0.5 * std::sin(phase);
        double const dh = -std::numbers::pi * std::cos(phase);
        int const f = metric(axis, axis);
        AdmData wave;
        wave.lapse = std::sqrt(h);
        wave.dLapse[axis] = dh / (2 * wave.lapse);
        wave.spatial[f] = h;
        wave.dSpatial[axis][f] = dh;
        wave.extrinsic[f] = dh / (2 * wave.lapse);
        auto const u = fromAdm(wave);
        auto const exact = gaugeWave(x, 0, 0.5, axis);
        for (std::size_t i = 0; i < u.size(); ++i) {
            EXPECT_NEAR(u[i], exact[i], 1e-14) << axis << " field " << i;
        }
    }

    // Shear X = x + s(y), s' = 0.5 and s'' = -2 at the evaluation point.
    AdmData shear;
    shear.spatial[metric(0, 1)] = 0.5;
    shear.spatial[metric(1, 1)] = 1.25;
    shear.dSpatial[1][metric(0, 1)] = -2;
    shear.dSpatial[1][metric(1, 1)] = -2;
    shear.shift[0] = -0.5;
    shear.dShift[1][0] = 2;
    auto const u = fromAdm(shear);
    EXPECT_DOUBLE_EQ(u[gammaHat], -2);
    EXPECT_DOUBLE_EQ(u[gammaHat + 1], 0);
    EXPECT_DOUBLE_EQ(u[beta], -0.5);
    EXPECT_DOUBLE_EQ(u[B(1, 0)], 2);
    EXPECT_DOUBLE_EQ(u[P + 1], 0);
}

TEST(FoCcz4Wave, HarmonicGaugeAllAxes) {
    for (int axis = 0; axis < 3; ++axis) {
        SCOPED_TRACE(axis);
        auto const wave = [axis](Position const &x, double t) { return gaugeWave(x, t, 0.5, axis); };
        EXPECT_NEAR(wave({}, 0)[K], -0.5 * std::numbers::pi, 1e-15);
        checkVacuum(wave, {0.24, 0.49, 0.85}, 0.07, {});
    }
    EXPECT_EQ(gaugeWave({}, 0, 0), minkowski());
    EXPECT_THROW(gaugeWave({}, 0, 1), std::invalid_argument);
    EXPECT_THROW(gaugeWave({}, 0, 0.1, 3), std::invalid_argument);
}

TEST(FoCcz4Wave, ObliqueHarmonicGauge) {
    // Rotate the longitudinal and transverse projectors to exercise all the
    // mixed spatial derivatives and off-diagonal tensor components.
    auto const wave = [](Position const &x, double t) {
        constexpr Position n{2. / 7, -3. / 7, 6. / 7};
        double const s = n[0] * x[0] + n[1] * x[1] + n[2] * x[2];
        auto const v = gaugeWave({s, 0, 0}, t, 0.4);
        State u{};
        u[logAlpha] = v[logAlpha];
        u[logPhi] = v[logPhi];
        u[K] = v[K];
        for (int i = 0; i < 3; ++i) {
            u[A + i] = n[i] * v[A];
            u[P + i] = n[i] * v[P];
            u[gammaHat + i] = n[i] * v[gammaHat];
            for (int j = i; j < 3; ++j) {
                auto const rotate = [&](int longitudinal, int transverse) {
                    return n[i] * n[j] * (v[longitudinal] - v[transverse])
                        + (i == j ? v[transverse] : 0);
                };
                u[metric(i, j)] = rotate(metric(0, 0), metric(1, 1));
                u[at(i, j)] = rotate(at(0, 0), at(1, 1));
                for (int k = 0; k < 3; ++k) {
                    u[D(k, i, j)] = n[k] * rotate(D(0, 0, 0), D(0, 1, 1));
                }
            }
        }
        return u;
    };
    checkVacuum(wave, {0.29, 0.35, 0.48}, 0.09, {});
}

TEST(FoCcz4Wave, TransverseGammaDriver) {
    // Minkowski in sheared coordinates X = x + s(y,t), Y = y, Z = z.
    // beta^x = s_t, GammaHat^x = b^x = s_yy. With eta = 0, the driver
    // equations (12c,i) reduce to s_tt = f s_yy, even for finite shear.
    Parameters p;
    p.frozenShift = false;
    p.harmonic = false;
    p.f = 0.75;
    p.eta = 0;
    auto const shear = [&](Position const &x, double t) {
        double const v = std::sqrt(p.f);
        constexpr double k = 2 * std::numbers::pi;
        double const phase = k * (x[1] - v * t);
        double const sy = 0.25 * std::cos(phase);
        double const syy = -0.25 * k * std::sin(phase);
        State u = minkowski();
        u[metric(0, 1)] = sy;
        u[metric(1, 1)] += sy * sy;
        u[D(1, 0, 1)] = 0.5 * syy;
        u[D(1, 1, 1)] = sy * syy;
        u[beta] = -v * sy;
        u[B(1, 0)] = -v * syy;
        u[driver] = u[gammaHat] = syy;
        return u;
    };
    checkVacuum(shear, {0, 0.45, 0}, 0.11, p);
}

TEST(FoCcz4Wave, StaticSchwarzschildExterior) {
    // Isotropic coordinates, M = 1, r > 1/2 (astro-ph/0511366, Eq. 33).
    // Spatial Ricci curvature balances the lapse Hessian in the Atilde equation.
    auto const exterior = [](Position const &x, double) {
        double const r2 = x[0] * x[0] + x[1] * x[1] + x[2] * x[2];
        double const z = 0.5 / std::sqrt(r2);
        State u = minkowski();
        u[logAlpha] = std::log((1 - z) / (1 + z));
        u[logPhi] = -2 * std::log1p(z);
        for (int i = 0; i < 3; ++i) {
            u[A + i] = 2 * z * x[i] / (r2 * (1 - z * z));
            u[P + i] = 2 * z * x[i] / (r2 * (1 + z));
        }
        return u;
    };
    checkVacuum(exterior, {0.37, -0.63, 0.52}, 0, {});
}

TEST(FoCcz4Wave, KasnerOnePlusLog) {
    // Kasner in proper time tau (gr-qc/0505028, Eqs. 70–72). With K = -1/tau
    // and alpha(1) = 1, 1+log slicing gives d tau/dt = alpha = 1 + 2 log(tau).
    auto const kasner = [](Position const &, double tau) {
        constexpr Position exponents{-2. / 7, 3. / 7, 6. / 7};
        State u{};
        u[logAlpha] = std::log(1 + 2 * std::log(tau));
        u[logPhi] = -std::log(tau) / 3;
        u[K] = -1 / tau;
        for (int i = 0; i < 3; ++i) {
            double const q = exponents[i] - 1. / 3;
            u[metric(i, i)] = std::pow(tau, 2 * q);
            u[at(i, i)] = -q * u[metric(i, i)] / tau;
        }
        return u;
    };
    Parameters p;
    p.harmonic = false;
    p.frozenShift = false;
    double const tau = 1.45;
    checkVacuum(kasner, {}, tau, p, 1 + 2 * std::log(tau));
}

} // namespace
} // namespace fo_ccz4
