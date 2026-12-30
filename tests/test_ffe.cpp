#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <numbers>
#include <span>
#include <stdexcept>
#include <vector>

#include <gtest/gtest.h>

#include "ffe_magnetosphere.hpp"

namespace {

using ffe::Fields;
using ffe::Vector;
constexpr double pi = std::numbers::pi;

TEST(ForceFree, DriftAndParallelCurrent) {
    // Tilt a traveling Alfvén wave relative to the derivative direction.
    // Both terms are nonzero, but their z currents cancel.
    Fields const f{{-0.24, 0.18, 0}, {0.6, 0.8, 0.3}};
    double const q = -0.8;
    auto const j = ffe::current(f, q, {0, 0, 0.6}, {0, -1, 0});
    EXPECT_NEAR(j.x, 0.6 * q, 2.e-15);
    EXPECT_NEAR(j.y, 0.8 * q, 2.e-15);
    EXPECT_NEAR(j.z, 0, 2.e-15);
    auto const force = q * f.e + cross(j, f.b);
    EXPECT_LT(dot(force, force), 1.e-29);
    EXPECT_NEAR(dot(j, f.e), 0, 1.e-15);
}

TEST(ForceFree, CurrentRetainsFieldScale) {
    // Both contributions are linear in s, even when s^3 is out of range.
    for (double s : {0x1p-520, 0x1p-400, 1., 0x1p400, 0x1p500}) {
        Fields const f{{0, 0.5 * s, 0}, {s, 0, 0}};
        auto const j = ffe::current(f, s, {}, {s, 0, 0});
        EXPECT_EQ(j.x, s);
        EXPECT_EQ(j.y, 0.);
        EXPECT_EQ(j.z, -0.5 * s);
    }
}

double lineError(int n, bool alfven) {
    std::vector<Fields> u(n), work(n);
    double const dx = 1. / n;
    auto exact = [=](int i, double t) -> Fields {
        double const a = 0.2 * std::sin(2 * pi * (i * dx - (alfven ? 0.6 : 1) * t));
        if (alfven) {
            return {{-0.8 * a, 0.6 * a, 0}, {0.6, 0.8, a}};
        }
        return {{0, a, 0}, {0, 0, 1 + a}};
    };
    for (int i = 0; i < n; ++i) {
        u[i] = exact(i, 0);
    }
    for (int step = 0; step < n; ++step) {
        auto const loss = ffe::periodicStep<true>(u, work, dx, 0.4 * dx);
        EXPECT_EQ(loss.caps + loss.nulls, 0u);
    }
    double sum = 0;
    for (int i = 0; i < n; ++i) {
        auto const f = exact(i, 0.4);
        Vector const de = u[i].e - f.e, db = u[i].b - f.b;
        sum += dot(de, de) + dot(db, db);
        EXPECT_NEAR(dot(u[i].e, u[i].b), 0, 2.e-15);
        EXPECT_DOUBLE_EQ(u[i].b.x, f.b.x);
    }
    return std::sqrt(sum / n);
}

TEST(ForceFree, FastAndChargedAlfvenConverge) {
    for (bool alfven : {false, true}) {
        double const a = lineError(32, alfven), b = lineError(64, alfven),
                     c = lineError(128, alfven);
        std::cout << (alfven ? "Alfven" : "fast") << " rms " << a << ' ' << b << ' ' << c << '\n';
        EXPECT_GT(a / b, 3.7);
        EXPECT_GT(b / c, 3.7);
        EXPECT_LT(c, 3.e-4);
    }
}

TEST(ForceFree, SeparateCorrectionLossesAndNullFallback) {
    Vector e{3, 0, 4};
    Vector const b{0, 0, 2};
    ffe::Corrections loss;
    ffe::constrain<true>(e, b, loss, 0.5);
    EXPECT_DOUBLE_EQ(loss.parallel, 4);
    EXPECT_NEAR(loss.dominance, 0.25 * (9 - 4 * ffe::maxDrift2), 1.e-15);
    EXPECT_EQ(loss.caps, 1u);
    EXPECT_DOUBLE_EQ(dot(e, b), 0);
    EXPECT_LT(dot(e, e), dot(b, b));
    auto const j = ffe::current({e, {}}, 1, {1, 0, 0}, {1, 2, 3});
    EXPECT_DOUBLE_EQ(dot(j, j), 0);
    ffe::constrain<true>(e, {}, loss, 0.5);
    EXPECT_DOUBLE_EQ(dot(e, e), 0);
    EXPECT_EQ(loss.nulls, 1u);
    EXPECT_NEAR(loss.removed(), 6.25, 1.e-14);
}

TEST(ForceFree, ReversingSheetTriggersDissipation) {
    std::vector<Fields> u(16), work(16);
    for (int i = 0; i < 16; ++i) {
        u[i] = {{0, 0.95, 0}, {0, 0, i < 8 ? -1. : 1.}};
    }
    auto const loss = ffe::periodicStep<true>(u, work, 1, 0.3);
    EXPECT_GT(loss.caps, 0u);
    EXPECT_GT(loss.dominance, 0);
    EXPECT_DOUBLE_EQ(loss.parallel, 0);
    for (auto const &f : u) {
        EXPECT_LT(dot(f.e, f.e), dot(f.b, f.b));
        EXPECT_DOUBLE_EQ(dot(f.e, f.b), 0);
    }
}

void evolve(ffe::Magnetosphere &grid, double t) {
    while (grid.time() < t) {
        grid.step(std::min(grid.maxStep(), t - grid.time()));
    }
}

double windError(int n) {
    // Measure the outgoing pulse while it is inside the shell. Only the
    // rotating conductor drives the wind, with no exterior wave at t=0.
    ffe::Star const star{ffe::Topology::monopole, 1, 1, 0.4, 1};
    ffe::Magnetosphere grid(star, 3, n + 1, 12);
    evolve(grid, 1.5);
    double sum = 0;
    for (int i = 0; i <= n; ++i) {
        double const r = grid.radius(i);
        auto const f = grid.fields(i, 4);
        double const exact = -star.rotation(2.5 - r) * std::sin(grid.theta(4));
        sum += std::abs(r * f.e.y - exact) + std::abs(r * f.b.z - exact);
    }
    return sum / (2 * (n + 1));
}

TEST(ForceFree, RetardedSpinUpConverges) {
    double const a = windError(32), b = windError(64), c = windError(128);
    std::cout << "wind L1 " << a << ' ' << b << ' ' << c << '\n';
    EXPECT_GT(a / b, 3.);
    EXPECT_GT(b / c, 3.);
    EXPECT_LT(c, 0.001);
}

double michelLoss(int n, double stepScale) {
    ffe::Star const star{ffe::Topology::monopole, 1.25, -0.6, -0.4, 1};
    ffe::Magnetosphere grid(star, 3.25, n + 1, 24);
    double const initial = grid.diagnostics().energy;
    double supplied = 0, escaped = 0, lost = 0;
    std::size_t interventions = 0;
    while (grid.time() < 4) {
        auto const b = grid.step<true>(std::min(stepScale * grid.maxStep(), 4 - grid.time()));
        supplied += b.injected;
        escaped += b.escaped;
        lost += b.losses.removed();
        interventions += b.losses.caps + b.losses.nulls;
    }
    double const q = star.polarField * star.radius * star.radius;
    double const exact = 8 * pi / 3 * q * q * star.omega * star.omega;
    auto const d = grid.diagnostics();
    double const residual = d.energy - initial - supplied + escaped + lost;
    std::cout << std::setprecision(12) << "Michel nodes " << n + 1 << " step scale " << stepScale
              << " reference " << exact << " surface " << grid.flux(0).power << " outer "
              << grid.flux(n).power << " torque " << grid.flux(n).torque << " supplied " << supplied
              << " projection " << lost << " budget residual " << residual << '\n';
    for (int i : {0, n / 2, n}) {
        auto const flux = grid.flux(i);
        EXPECT_NEAR(flux.power / exact, 1, 0.005);
        EXPECT_NEAR(flux.torque * star.omega / exact, 1, 0.005);
    }
    EXPECT_GT(escaped, 0);
    EXPECT_GT(supplied, escaped);
    EXPECT_LT(std::abs(residual), 0.002 * supplied);
    EXPECT_EQ(interventions, 0u);
    EXPECT_LT(d.maxDivB, 1.e-11);
    EXPECT_LT(d.maxEB, 1.e-13);
    EXPECT_GT(d.minInvariant, 0);
    return lost;
}

TEST(ForceFree, MichelPowerTorqueAndEnergyBalance) {
    // Separate time refinement at fixed spacing from joint refinement.
    double const coarse = michelLoss(80, 1), half = michelLoss(80, 0.5), fine = michelLoss(160, 1);
    EXPECT_LT(half, coarse);
    EXPECT_LT(fine, 1.e-9);
    EXPECT_LT(fine, coarse / 2);
}

TEST(ForceFree, AlignedDipoleAndConductor) {
    ffe::Star star{ffe::Topology::dipole, 1, 1, 0, 1};
    ffe::Magnetosphere stationary(star, 4, 49, 24);
    double const initial = stationary.diagnostics().energy;
    evolve(stationary, 1);
    EXPECT_DOUBLE_EQ(stationary.diagnostics().energy, initial);
    EXPECT_DOUBLE_EQ(stationary.flux(0).power, 0);
    star.omega = 0.25;
    ffe::Magnetosphere grid(star, 4, 49, 24);
    evolve(grid, 1.5);
    for (int j = 0; j < 24; ++j) {
        auto const f = grid.fields(0, j);
        double const v = star.omega * std::sin(grid.theta(j));
        EXPECT_NEAR(f.b.x, std::cos(grid.theta(j)), 1.e-15);
        EXPECT_NEAR(f.e.y, -v * f.b.x, 1.e-15);
        EXPECT_NEAR(f.e.x, v * f.b.y, 1.e-15);
        EXPECT_DOUBLE_EQ(f.e.z, 0);
    }
    auto const d = grid.diagnostics();
    EXPECT_GT(std::abs(grid.fields(6, 7).b.y - stationary.fields(6, 7).b.y), 1.e-7);
    EXPECT_GT(grid.flux(6).power, 0);
    EXPECT_NEAR(grid.flux(0).power, star.omega * grid.flux(0).torque, 1.e-13);
    EXPECT_LT(d.maxDivB, 2.e-12);
    EXPECT_LT(d.maxEB, 1.e-13);
    EXPECT_LT(d.maxDrift2, 1);
    EXPECT_GT(d.minInvariant, 0);
}

TEST(ForceFree, InvalidInputs) {
    ffe::Star star;
    EXPECT_THROW(ffe::Magnetosphere(star, 1, 10, 10), std::invalid_argument);
    EXPECT_THROW(ffe::Magnetosphere(star, 3, -1, 10), std::invalid_argument);
    ffe::Magnetosphere grid(star, 3, 10, 10);
    EXPECT_THROW(grid.step(2 * grid.maxStep()), std::invalid_argument);
    star.omega = -1;
    EXPECT_THROW(ffe::Magnetosphere(star, 3, 10, 10), std::invalid_argument);
    std::vector<Fields> v(4);
    EXPECT_THROW(ffe::periodicStep(v, v, 1, 0.1), std::invalid_argument);
    std::span<Fields> const view(v);
    EXPECT_THROW(ffe::periodicStep(view.first(3), view.last(3), 1, 0.1), std::invalid_argument);
}

}    // namespace
