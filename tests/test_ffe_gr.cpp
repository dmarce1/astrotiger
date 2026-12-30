#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <numbers>
#include <stdexcept>

#include <gtest/gtest.h>

#include "ffe_gr.hpp"
#include "fo_ccz4.hpp"
#include "rotating_star.hpp"

namespace {

using namespace ffe::gr;
constexpr double pi = std::numbers::pi;
constexpr double omega = 0.01509;

tov::RotatingStar const &model() {
    static tov::RotatingStar const star(omega, tov::gamma, 128, 6);
    return star;
}

TEST(GrFfe, TransportCurrentRetainsFieldScale) {
    // The lapse and shift give E_y = s/4. The D.curlE term subtracts
    // s/4 from the parallel current independently of that shift.
    Point const g{1., 0.75, -0.125, 1., 1., 1., 0.};
    for (double s : {0x1p-520, 0x1p-400, 1., 0x1p400, 0x1p500}) {
        ffe::Fields const f{{0, 0.5 * s, 0}, {s, 0, 0}};
        auto const j = transportCurrent(g, f, s, {0, 0.5 * s, 0}, {s, 0, 0});
        EXPECT_EQ(j.x, 0.75 * s);
        EXPECT_EQ(j.y, 0.);
        EXPECT_EQ(j.z, -0.25 * s);
    }
}

TEST(GrFfe, ActualSurfaceMetricAndShift) {
    auto const &star = model();
    auto const mesh = rotatingMesh({13, 12, 16, 40}, star);
    auto const &s = star.equilibrium();
    EXPECT_NEAR(s.pole / s.equator, 0.9, 0.01);
    EXPECT_GT(mesh.point(0, 5).r - mesh.point(0, 0).r, 0.5);
    EXPECT_GT(mesh.point(0, 3).tilt, 0.01);
    EXPECT_DOUBLE_EQ(mesh.point(12, 3).tilt, 0.);
    for (int j = 0; j < 12; ++j) {
        auto const &g = mesh.point(0, j);
        double const x = g.r * std::sin(mesh.theta(j)), z = g.r * std::cos(mesh.theta(j));
        EXPECT_GT(star.sample({x * 0.99999, 0, z * 0.99999}).rho, 0);
        EXPECT_EQ(star.sample({x * 1.00001, 0, z * 1.00001}).rho, 0);
        // Sample on the other Cartesian meridian, independently of the adapter.
        auto const u = star.sample({0, x, z}).geometry;
        double const scale = std::exp(-2 * u[fo_ccz4::logPhi]);
        EXPECT_NEAR(g.alpha, std::exp(u[fo_ccz4::logAlpha]), 2.e-13);
        EXPECT_NEAR(g.c * g.c, scale * x * x * u[fo_ccz4::metric(0, 0)], 1.e-10);
        EXPECT_NEAR(g.b * g.b, scale * g.r * g.r * u[fo_ccz4::metric(1, 1)], 1.e-10);
        EXPECT_NEAR(g.beta / g.c, -u[fo_ccz4::beta] / x, 2.e-13);
        EXPECT_LT(g.beta, 0);
        EXPECT_LT(g.alpha, 1);
        ffe::Vector const v{0.2, -1.4, 3.1};
        auto const error = g.physical(g.density(v)) - v;
        EXPECT_LT(dot(error, error), 1.e-28);
    }
}

Budget evolve(Magnetosphere &shell, double end) {
    Budget total;
    while (shell.time() < end) {
        auto const b = shell.step<true>(std::min(end - shell.time(), shell.mesh().maxStep()));
        total.injected += b.injected;
        total.escaped += b.escaped;
        total.killingLoss += b.killingLoss;
        total.local.caps += b.local.caps;
        total.local.nulls += b.local.nulls;
    }
    return total;
}

// Isotropic Schwarzschild in rotating coordinates. The inertial angular
// velocity is fixed. A constant shift changes Killing power but not torque.
TEST(GrFfe, SchwarzschildWindInTwoFrames) {
    constexpr double q = 0.8, rate = 0.06, expectedTorque = 8 * pi / 3 * q * q * rate;
    for (double shift : {0., 0.025}) {
        double const spin = rate - shift;
        auto metric = [=](double r, double) {
            double const u = 0.5 / r, a = (1 + u) * (1 + u);
            return Metric{(1 - u) / (1 + u), shift, a, a};
        };
        Magnetosphere shell(
            Mesh({13, 16, 8, 19}, [](double) { return 4.; }, metric), spin, MichelWind{q});
        auto const initial = shell.diagnostics();
        auto const budget = evolve(shell, 2.);
        auto const d = shell.diagnostics();
        EXPECT_NEAR(d.killingEnergy, initial.killingEnergy, 1.e-12);
        EXPECT_NEAR(budget.injected, budget.escaped, 1.e-12);
        EXPECT_LT(std::abs(budget.killingLoss), 1.e-13);
        EXPECT_LT(d.maxDivB, 1.e-13);
        EXPECT_LT(d.maxEB, 1.e-13);
        EXPECT_EQ(budget.local.caps + budget.local.nulls, 0u);
        for (int i : {0, 6, 12}) {
            auto const power = shell.flux(i);
            EXPECT_NEAR(power.power / (spin * expectedTorque), 1, 3.e-5);
            EXPECT_NEAR(power.torque / expectedTorque, 1, 3.e-5);
            double const r = shell.mesh().point(i, 7).r;
            double const areal = r * std::pow(1 + 0.5 / r, 2);
            double const alpha = std::sqrt(1 - 2 / areal);
            double const et = -q * rate * std::sin(shell.mesh().theta(7)) / (alpha * areal);
            auto const f = shell.fields(i, 7, 2);
            EXPECT_NEAR(f.e.y, et, 2.e-13);
            EXPECT_NEAR(f.b.z, et, 2.e-13);
            EXPECT_NEAR(f.b.x, q / (areal * areal), 2.e-13);
        }
        std::cout << std::setprecision(12) << "wind shift " << shift << " power "
                  << shell.flux(12).power << " expected " << spin * expectedTorque << " torque "
                  << shell.flux(12).torque << '\n';
    }
}

struct Mode {
    double mean{}, cosine{}, sine{};
};

// Normal magnetic flux on an oblate shell is not simply the radial field.
Mode mode(Magnetosphere const &shell, int j) {
    auto const &m = shell.mesh();
    auto const &g = m.point(0, j);
    Mode out;
    for (int k = 0; k < m.grid().azimuth; ++k) {
        auto const f = shell.fields(0, j, k);
        double const x = g.density(f.b).x / m.grid().azimuth;
        out.mean += x;
        out.cosine += 2 * x * std::cos(m.phi(k));
        out.sine += 2 * x * std::sin(m.phi(k));
    }
    return out;
}

TEST(GrFfe, ObliqueStarAdvectsFluxThroughFaraday) {
    constexpr double phase = 0.3, end = 12;
    Magnetosphere shell(rotatingMesh({19, 10, 12, 42}, model()), omega, Dipole{1, pi / 3, phase});
    auto const before = mode(shell, 3);
    auto const initial = shell.diagnostics();
    auto const original = shell.fields(2, 3, 0);
    EXPECT_LT(initial.maxDivB, 1.e-13);
    EXPECT_GT(std::hypot(before.cosine, before.sine), 0.01);
    EXPECT_NEAR(std::atan2(before.sine, before.cosine), phase, 1.e-13);
    auto const budget = evolve(shell, end);
    auto const after = mode(shell, 3);
    double const phaseError = std::atan2(after.sine, after.cosine) - phase - omega * end;
    double const amplitude =
        std::hypot(after.cosine, after.sine) / std::hypot(before.cosine, before.sine);
    EXPECT_NEAR(after.mean, before.mean, 1.e-14);
    EXPECT_NEAR(amplitude, 1, 1.e-7);
    EXPECT_NEAR(phaseError, 0, 1.e-8);
    auto const d = shell.diagnostics();
    EXPECT_LT(d.maxDivB, 2.e-13);
    EXPECT_LT(d.maxEB, 2.e-13);
    EXPECT_LT(d.maxDrift2, 1.);
    EXPECT_GT(d.minInvariant, 0.);
    EXPECT_GT(std::abs(shell.fields(2, 3, 0).b.z - original.b.z), 1.e-7);
    auto const surface = shell.flux(0);
    EXPECT_NEAR(surface.power, omega * surface.torque, 1.e-16);
    EXPECT_GT(std::abs(surface.torque), 1.e-9);
    for (int j = 0; j < 10; ++j) {
        auto const &g = shell.mesh().point(0, j);
        for (int k = 0; k < 12; ++k) {
            auto const f = shell.fields(0, j, k);
            auto const e = g.covector(g.electric(f));
            EXPECT_NEAR(e.y, -omega * g.density(f.b).x, 1.e-16);
            EXPECT_EQ(e.z, 0);
        }
    }
    double const residual = d.killingEnergy - initial.killingEnergy - budget.injected +
        budget.escaped + budget.killingLoss;
    std::cout << std::setprecision(12) << "star phase error " << phaseError << " amplitude "
              << amplitude << " maxDivB " << d.maxDivB << " maxEB " << d.maxEB << " residual/E0 "
              << residual / initial.killingEnergy << " surface power " << surface.power << '\n';
    EXPECT_LT(std::abs(residual), 0.05 * initial.killingEnergy);
}

double flatError(int n) {
    // At zero rotation the exact flat dipole is static. Probe r=2 away
    // from either boundary while refining all three directions together.
    Magnetosphere shell(flatMesh({n + 1, n, n, 3}, 1), 0, Dipole{1, pi / 2});
    evolve(shell, 0.15);
    double sum = 0;
    for (int j = n / 4; j < 3 * n / 4; ++j) {
        double const t = shell.mesh().theta(j);
        for (int k = 0; k < n; ++k) {
            double const p = shell.mesh().phi(k);
            ffe::Vector const exact{0.25 * std::sin(t) * std::cos(p),
                -0.125 * std::cos(t) * std::cos(p), 0.125 * std::sin(p)};
            auto const f = shell.fields(n / 2, j, k);
            auto const db = f.b - exact;
            sum += dot(db, db) + dot(f.e, f.e);
        }
    }
    return std::sqrt(2 * sum) / n;
}

TEST(GrFfe, OrthogonalDipoleConverges) {
    double const a = flatError(8), b = flatError(16), c = flatError(32);
    std::cout << "orthogonal RMS " << a << ' ' << b << ' ' << c << '\n';
    EXPECT_GT(a / b, 3);
    EXPECT_GT(b / c, 3);
    EXPECT_LT(c, 0.001);
}

TEST(GrFfe, AlignedSymmetryAndReversedRotation) {
    Magnetosphere aligned(flatMesh({11, 8, 8, 3}, 1), 0.2, Dipole{1, 0});
    Magnetosphere tilted(flatMesh({11, 8, 8, 3}, 1), -0.2, Dipole{1, pi / 2});
    for (int j = 0; j < 8; ++j) {
        double const angle = tilted.mesh().theta(j);
        EXPECT_NEAR(tilted.fields(0, j, 0).b.x, 2 * std::sin(angle), 1.e-13);
        EXPECT_NEAR(aligned.fields(0, j, 0).b.x, 2 * std::cos(angle), 1.e-13);
    }
    evolve(aligned, 0.6);
    evolve(tilted, 0.6);
    auto const m = mode(tilted, 4);
    EXPECT_NEAR(std::atan2(m.sine, m.cosine), -0.12, 1.e-8);
    EXPECT_NEAR(m.mean, 0, 1.e-14);
    EXPECT_NEAR(mode(aligned, 4).cosine, 0, 1.e-14);
    EXPECT_NEAR(tilted.flux(0).power, -0.2 * tilted.flux(0).torque, 1.e-13);
    EXPECT_LT(tilted.diagnostics().maxDivB, 1.e-11);
}

TEST(GrFfe, RejectInvalidGeometryAndDrives) {
    Grid const shape{10, 8, 8, 3};
    Dipole const dipole{1, 0};
    EXPECT_THROW(flatMesh({10, 8, 7, 3}, 1), std::invalid_argument);
    EXPECT_THROW(rotatingMesh(shape, model()), std::invalid_argument);
    EXPECT_THROW(Magnetosphere(flatMesh(shape, 1), 1., dipole), std::invalid_argument);
    EXPECT_THROW(Magnetosphere(flatMesh(shape, 1), 0., Dipole{0, 0}), std::invalid_argument);
    EXPECT_THROW(Magnetosphere(flatMesh(shape, 1), 0., Dipole{1, -0.1}), std::invalid_argument);
    EXPECT_THROW(Magnetosphere(rotatingMesh({7, 8, 8, 30}, model()), omega, MichelWind{1}),
        std::invalid_argument);
    Magnetosphere shell(flatMesh(shape, 1), 0., dipole);
    EXPECT_THROW(shell.step(1.1 * shell.mesh().maxStep()), std::invalid_argument);
}

}    // namespace
