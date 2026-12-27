#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <numbers>
#include <stdexcept>
#include <string>
#include <string_view>

#include <gtest/gtest.h>

#include "gravity.hpp"
#include "scf.hpp"

namespace {
constexpr gravity::Options field{.order = 4, .degree = 8};

// Recompute gravity from the returned source. Check the hydrostatic first
// integral against that independent solve, not the last iterate's field.
void checkBalance(scf::Model const& model, scf::Parameters const& p) {
    int const n = model.width;
    double const h = model.spacing, dv = h * h * h;
    ASSERT_EQ(model.density.size(), std::size_t(n) * n * n);
    gravity::Solver gravity(n, n * h, field);
    ASSERT_FALSE(gravity.solve(model.density).outsideExpansion);
    std::array<double, 2> sum{}, core{};
    double residual = 0, norm = 0;
    auto const x = [&](int i) { return (i + 0.5 - n / 2) * h; };
    std::size_t cell = 0;
    for (int i = 0; i < n; ++i) {
        int const s = model.component(i);
        auto const& a = model.star[s];
        for (int j = 0; j < n; ++j) {
            auto const v = model.velocity(x(i), x(j));
            for (int k = 0; k < n; ++k) {
                double const rho = model.density[cell++];
                if (!rho)
                    continue;
                ASSERT_TRUE(rho > 0 && std::isfinite(rho));
                ASSERT_GT(std::min({i, j, k, n - i - 1, n - j - 1, n - k - 1}), 0);
                double const h0 = a.eos.enthalpy(rho);
                double const phi = gravity.potential(i, j, k) - 0.5 * (v[0] * v[0] + v[1] * v[1]);
                sum[s] += rho * dv;
                if (a.eos.core(rho))
                    core[s] += rho * dv;
                residual += rho * std::abs(h0 + phi - a.constant);
                norm += rho * h0;
            }
        }
    }
    EXPECT_LT(residual / norm, 5 * p.tolerance);
    EXPECT_LE(model.defect, p.tolerance);
    EXPECT_LT(model.virialError, 0.016);
    EXPECT_LT(model.binding, 0);
    EXPECT_NEAR(sum[0] + sum[1], 1, p.tolerance);
    for (int s = 0; s < (p.binary ? 2 : 1); ++s) {
        EXPECT_NEAR(sum[s], model.star[s].mass, 1.e-12);
        EXPECT_NEAR(core[s], model.star[s].coreMass, 1.e-12);
        EXPECT_EQ(core[s] > 0, p.star[s].coreIndex > 0);
        EXPECT_LT(core[s], sum[s]);
    }
    if (!p.binary)
        return;
    auto const &a = model.star[0], &b = model.star[1];
    EXPECT_NEAR(sum[1] / sum[0], p.massRatio, p.tolerance);
    EXPECT_LT(model.l3.x, a.center);
    EXPECT_LT(a.center, model.l1.x);
    EXPECT_LT(model.l1.x, b.center);
    EXPECT_LT(b.center, model.l2.x);
    EXPECT_NEAR(model.axis, a.mass * a.center + b.mass * b.center, 2 * p.tolerance);
    EXPECT_NEAR(model.omega * std::pow(b.center - a.center, 2), std::sqrt(p.size), 5 * p.tolerance);
    bool gap = false;
    for (int i = 0; i < n; ++i) {
        if (x(i) > a.center && x(i) < b.center)
            gap |= model.density[(i * n + n / 2) * n + n / 2] == 0;
    }
    if (p.contact) {
        EXPECT_FALSE(gap);
        double const level = std::lerp(
            model.l1.potential, std::min(model.l2.potential, model.l3.potential), p.contact);
        EXPECT_DOUBLE_EQ(a.constant, level);
        EXPECT_DOUBLE_EQ(b.constant, level);
        EXPECT_DOUBLE_EQ(a.eos.amplitude, b.eos.amplitude);
        double const neck = level - model.l1.potential;
        EXPECT_GT(neck, 0);
        EXPECT_DOUBLE_EQ(a.eos.pressure(a.eos.density(neck)), b.eos.pressure(b.eos.density(neck)));
    } else if (p.star[0].fill < 1 && p.star[1].fill < 1) {
        EXPECT_TRUE(gap);
        EXPECT_LT(a.constant, model.l1.potential);
        EXPECT_LT(b.constant, model.l1.potential);
    }
}

TEST(Scf, StructuralEos) {
    scf::Star const star{.index = 1.5, .coreIndex = 3, .interface = 0.4, .densityJump = 2};
    auto const e = scf::Structure::make(star, 5, 0.75);
    EXPECT_EQ(e.density(-1), 0);
    EXPECT_EQ(e.pressure(0), 0);
    EXPECT_EQ(e.density(2), e.envelopeDensity);
    EXPECT_DOUBLE_EQ(e.coreDensity, 2 * e.envelopeDensity);
    EXPECT_NEAR(e.pressure(e.coreDensity), e.pressure(e.envelopeDensity), 1.e-14);
    EXPECT_THROW(e.enthalpy(1.5 * e.envelopeDensity), std::domain_error);
    for (double h : {0.2, 1.9, 2.1, 3., 5.}) {
        double const rho = e.density(h);
        EXPECT_NEAR(e.enthalpy(rho), h, 1.e-13);
        double const dh = 1.e-5;
        double const dp = e.pressure(e.density(h + dh)) - e.pressure(e.density(h - dh));
        EXPECT_NEAR(dp / (2 * dh), rho, 1.e-8 * rho);
    }
}

TEST(Scf, PolytropicScaleCancelsBeforeRounding) {
    for (int const k : {-400, 400}) {
        double const h = std::ldexp(1., k);
        double const amplitude = std::ldexp(1., -2 * k);
        // rho = A h^3 = h, even when h^3 or rho/A is out of range.
        auto const e = scf::Structure::make({.index = 3}, h, amplitude);
        EXPECT_EQ(e.density(h), h);
        EXPECT_NEAR(e.enthalpy(h) / h, 1., 1.e-13);
        EXPECT_NEAR(e.pressure(h) / (h * h), .25, 1.e-13);
        auto const two = scf::Structure::make(
            {.index = 3, .coreIndex = 1, .densityJump = 2}, 2 * h, amplitude);
        EXPECT_EQ(two.envelopeDensity, h);
        EXPECT_EQ(two.coreDensity, 2 * h);
        EXPECT_NEAR(two.pressure(two.coreDensity) / (h * h), .25, 1.e-13);
        EXPECT_NEAR(two.pressure(two.envelopeDensity) / (h * h), .25, 1.e-13);
    }
}

TEST(Scf, CoreRatiosRetainTheirScaleUntilTheFinalProduct) {
    auto const e = scf::Structure::make(
        {.index = 1, .coreIndex = 1, .interface = 0x1p-900, .densityJump = 0x1p200},
        0x1p400, 0x1p-400);
    ASSERT_EQ(e.coreH, 0x1p-700);
    ASSERT_EQ(e.coreDensity, 0x1p-700);
    // The ratios reach 2^1100, but rho, H and P all fit in double.
    EXPECT_EQ(e.density(0x1p400), 0x1p400);
    EXPECT_EQ(e.enthalpy(0x1p400), 0x1p400);
    EXPECT_EQ(e.pressure(0x1p400), 0x1p799);
}

TEST(Scf, PressureRetainsFiniteQuotient) {
    auto const e = scf::Structure::make({.index = 1}, 0x1p512, 1.);
    EXPECT_EQ(e.pressure(0x1p512), 0x1p1023);
}

TEST(Scf, LaneEmdenOne) {
    scf::Parameters p;
    p.star[0].index = 1;
    p.tolerance = 1.e-7;
    constexpr double pi = std::numbers::pi;
    double const radius = p.size;
    double const rho0 = pi / (4 * std::pow(radius, 3));
    double previous = 1;
    for (int n : {16, 32}) {
        auto const m = scf::solve(n, 1, 1, p, field);
        checkBalance(m, p);
        EXPECT_EQ(m.omega, 0);
        double const k = 0.5 / m.star[0].eos.amplitude;
        EXPECT_NEAR(k, 2 * radius * radius / pi, 4.e-4);
        double error = 0;
        auto const r2 = [&](int i) { return std::pow((i + 0.5 - n / 2) * m.spacing, 2); };
        std::size_t cell = 0;
        for (int i = 0; i < n; ++i)
            for (int j = 0; j < n; ++j)
                for (int l = 0; l < n; ++l) {
                    double const u = pi * std::sqrt(r2(i) + r2(j) + r2(l)) / radius;
                    double const exact = u < pi ? rho0 * std::sin(u) / u : 0;
                    error += std::abs(m.density[cell++] - exact);
                }
        error *= std::pow(m.spacing, 3);
        EXPECT_LT(error, previous / 2);
        previous = error;
    }
    EXPECT_LT(previous, 0.003);
}

TEST(Scf, SpinningBipolytrope) {
    scf::Parameters p;
    p.axisRatio = 0.85;
    p.star[0] = {.coreIndex = 3, .interface = 0.55, .densityJump = 1.4};
    auto const m = scf::solve(32, 1, 1, p, field);
    checkBalance(m, p);
    EXPECT_GT(m.omega, 0);
    EXPECT_GT(m.kinetic, 0);
    EXPECT_LT(m.velocity(0, 1)[0], 0);
    EXPECT_GT(m.velocity(1, 0)[1], 0);
}

TEST(Scf, BinaryEnvelopes) {
    for (bool composite : {false, true})
        for (double contact : {0., 0.25}) {
            SCOPED_TRACE(
                ::testing::Message() << "bipolytrope=" << composite << " contact=" << contact);
            scf::Parameters p;
            p.binary = true;
            p.contact = contact;
            if (composite)
                for (auto& s : p.star)
                    s = {.coreIndex = 3, .interface = 0.55};
            checkBalance(scf::solve(32, 1, 1, p, field), p);
        }
}

TEST(Scf, UnequalMasses) {
    scf::Parameters p;
    p.binary = true;
    p.massRatio = 0.5;
    p.star[1].fill = 1;
    p.tolerance = 1.e-4;
    auto const semi = scf::solve(32, 1, 1, p, field);
    checkBalance(semi, p);
    EXPECT_DOUBLE_EQ(semi.star[1].constant, semi.l1.potential);
    EXPECT_LT(semi.star[0].constant, semi.l1.potential);
    p.massRatio = 0.8;
    p.contact = 0.25;
    for (auto& s : p.star)
        s = {.coreIndex = 3, .interface = 0.55};
    auto const shared = scf::solve(32, 1, 1, p, field);
    checkBalance(shared, p);
    EXPECT_NE(shared.star[0].eos.interfaceH, shared.star[1].eos.interfaceH);
}

TEST(Scf, AsymmetricPolytropicContact) {
    // This finite-grid root exercises the unsymmetrized common EOS.
    // Its contact depth depends on resolution and the gravity boundary.
    scf::Parameters p;
    p.binary = true;
    p.massRatio = 0.98;
    p.contact = 0.840235;
    for (auto& star : p.star)
        star.index = 0.3;
    auto const m = scf::solve(32, 1, 1, p, field);
    checkBalance(m, p);
    EXPECT_LT(m.star[1].mass, m.star[0].mass);
    EXPECT_NEAR(m.star[1].mass / m.star[0].mass, p.massRatio, p.massRatio * p.tolerance);
}

TEST(Scf, SingleEosContactMassRatio) {
    scf::Parameters p;
    p.binary = true;
    p.massRatio = 0.8;
    p.contact = 0.25;
    p.maxIterations = 32;
    // The mass-constrained density settles, but the unscaled enthalpy
    // integrals give q near 0.62. A two-normalization model must fail.
    try {
        scf::solve(32, 1, 1, p, field);
        FAIL() << "Accepted incompatible masses with a common polytrope";
    } catch (std::runtime_error const& error) {
        std::string const message = error.what();
        constexpr std::string_view label = "common EOS predicts ";
        auto const pos = message.find(label);
        ASSERT_NE(pos, std::string::npos) << message;
        EXPECT_NEAR(std::stod(message.substr(pos + label.size())), 0.619, 0.005);
    }
}

TEST(Scf, MarginalContact) {
    // Light curves from symmetric, polytropic contact binaries, Table A4,
    // n=1.5, z_B=0. Use dimensionless ratios independent of the grid units.
    scf::Parameters p;
    p.binary = true;
    p.star[0].fill = p.star[1].fill = 1;
    auto const m = scf::solve(32, 1, 1, p, field);
    double const d = m.star[1].center - m.star[0].center;
    EXPECT_NEAR(
        m.omega * m.omega * d * d * d, 0.070367 * std::pow(2 * 0.5521, 3) / 0.092698, 0.005);
    EXPECT_NEAR(-m.kinetic / m.binding, 0.10101, 0.002);
}

TEST(Scf, RejectsInvalidAndUnconvergedModels) {
    scf::Parameters p;
    EXPECT_THROW(scf::solve(12, 1, 1, p), std::invalid_argument);
    EXPECT_THROW(scf::solve(32, 1, 0, p), std::invalid_argument);
    EXPECT_THROW(
        scf::solve(32, 1, 1, p, {.boundary = gravity::Boundary::periodic}), std::invalid_argument);
    p.maxIterations = 1;
    EXPECT_THROW(scf::solve(16, 1, 1, p), std::runtime_error);
    p.contact = 0.2;
    EXPECT_THROW(scf::solve(32, 1, 1, p), std::invalid_argument);
    p.binary = true;
    p.star[0].index = 2;
    EXPECT_THROW(scf::solve(32, 1, 1, p), std::invalid_argument);
    p.star[0].index = 1.5;
    p.star[0].coreIndex = 3;
    p.massRatio = 0.5;
    EXPECT_THROW(scf::solve(32, 1, 1, p), std::invalid_argument);
    p.contact = 0;
    p.star[1].fill = std::numeric_limits<double>::quiet_NaN();
    EXPECT_THROW(scf::solve(32, 1, 1, p), std::invalid_argument);
}
}    // namespace
