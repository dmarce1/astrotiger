#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <fstream>
#include <iomanip>
#include <limits>
#include <numbers>
#include <sstream>
#include <stdexcept>
#include <string>
#include <string_view>

#include <gtest/gtest.h>
#include <unistd.h>

#include "physical_constants.hpp"
#include "../src/scf_cells.hpp"
#include "gravity.hpp"
#include "scf.hpp"

namespace {
constexpr gravity::Options field{.order = 4, .degree = 8};

// Recompute gravity from the returned source. Check the hydrostatic first
// integral against that independent solve, not the last iterate's field.
void checkBalance(scf::Model const& model, scf::Parameters const& p,
    gravity::Options options = field, double virialLimit = .016) {
    int const n = model.width;
    double const h = model.spacing, dv = h * h * h;
    ASSERT_EQ(model.density.size(), std::size_t(n) * n * n);
    gravity::Solver gravity(n, n * h, options);
    ASSERT_FALSE(gravity.solve(model.density).outsideExpansion);
    std::array<double, 2> sum{}, core{};
    std::array<double, 2> moment{};
    double residual = 0, norm = 0, pressure = 0;
    double const G = options.gravitationalConstant;
    double binding = 0, virial = 0, kinetic = 0;
    std::array<double, 2> acc{};
    for (int s = 0; s < 2; ++s) {
        auto const& pt = model.star[s].particle;
        if (!pt.mass)
            continue;
        sum[s] = core[s] = pt.mass;
        moment[s] = pt.mass * pt.x;
        double const vy = model.omega * (pt.x - model.axis);
        kinetic += .5 * pt.mass * vy * vy;
        acc[s] = model.omega * vy;
        auto const& other = model.star[1 - s].particle;
        if (other.mass) {
            double const d = other.x - pt.x;
            acc[s] += std::copysign(G * other.mass / (d * d), d);
            binding -= .5 * pt.mass * G * other.mass / std::abs(d);
        }
    }
    virial = binding;
    auto const x = [&](int i) { return (i + 0.5 - n / 2) * h; };
    std::size_t cell = 0;
    for (int i = 0; i < n; ++i) {
        double const stop =
            p.binary ? std::clamp(model.l1.x, x(i) - .5 * h, x(i) + .5 * h) : x(i) + .5 * h;
        double const l = (stop - (x(i) - .5 * h)) / h;
        EXPECT_NEAR(model.primaryFraction(i), l, 1.e-13);
        for (int j = 0; j < n; ++j) {
            for (int k = 0; k < n; ++k) {
                double const rho = model.density[cell++];
                if (!rho)
                    continue;
                ASSERT_TRUE(rho > 0 && std::isfinite(rho));
                ASSERT_GT(std::min({i, j, k, n - i - 1, n - j - 1, n - k - 1}), 0);
                auto const v = model.velocity(x(i), x(j), x(k));
                auto const state = model.state(i, j, k);
                double const h0 = state.enthalpy;
                ASSERT_GT(state.pressure, 0.);
                pressure += state.pressure * dv;
                double const gas = gravity.potential(i, j, k), dmGas = rho * dv;
                double const T = .5 * (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]);
                double phi = gas -
                    .5 * model.omega * model.omega *
                        ((x(i) - model.axis) * (x(i) - model.axis) + x(j) * x(j));
                kinetic += dmGas * T;
                binding += .5 * dmGas * gas;
                virial += .5 * dmGas * gas;
                for (int t = 0; t < 2; ++t) {
                    auto const& pt = model.star[t].particle;
                    if (!pt.mass)
                        continue;
                    double const dx = x(i) - pt.x;
                    double const r = std::sqrt(dx * dx + x(j) * x(j) + x(k) * x(k));
                    phi += pt.potential(r, G);
                    binding += dmGas * pt.potential(r, G);
                    double const w = G * pt.enclosedMass(r) * dmGas / r;
                    virial -= w;
                    acc[t] += w * dx / (r * r * pt.mass);
                }
                for (int side = 0; side < 2; ++side) {
                    double const dm = rho * dv * (side ? 1 - l : l);
                    sum[side] += dm;
                    moment[side] += .5 * dm * (stop + x(i) + (side ? .5 : -.5) * h);
                    if (state.core)
                        core[side] += dm;
                }
                residual += rho * std::abs(h0 + phi - model.level(x(i), x(j), x(k)));
                norm += rho * h0;
            }
        }
    }
    EXPECT_LT(residual / norm, 5 * p.tolerance);
    EXPECT_LE(model.defect, p.tolerance);
    EXPECT_LT(model.virialError, virialLimit);
    EXPECT_NEAR(pressure, model.pressureIntegral, 2.e-12);
    EXPECT_LT(model.binding, 0);
    if (model.star[0].flow || model.star[1].flow || p.star[0].mesaParticle ||
        p.star[1].mesaParticle) {
        EXPECT_NEAR(model.kinetic, kinetic, 1.e-11);
        EXPECT_NEAR(model.binding / binding, 1., 5 * p.tolerance);
        EXPECT_NEAR(model.virial / virial, 1., 5 * p.tolerance);
        for (int s = 0; s < 2; ++s)
            EXPECT_NEAR(model.star[s].particle.acceleration, acc[s], 1.e-10);
    }
    EXPECT_NEAR(sum[0] + sum[1], 1, p.tolerance);
    for (int s = 0; s < (p.binary ? 2 : 1); ++s) {
        EXPECT_NEAR(sum[s], model.star[s].mass, 1.e-12);
        EXPECT_NEAR(moment[s] / sum[s], model.star[s].center, 1.e-12);
        EXPECT_NEAR(core[s], model.star[s].coreMass, 1.e-12);
        EXPECT_EQ(core[s] > 0, p.star[s].coreIndex > 0 || p.star[s].mesaCoreRadius > 0);
        EXPECT_LT(core[s], sum[s]);
    }
    if (!p.binary)
        return;
    auto const &a = model.star[0], &b = model.star[1];
    if (!p.freeMassRatio) {
        EXPECT_NEAR(sum[1] / sum[0], p.massRatio, p.tolerance);
    }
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

// Use private files to exercise the same parser and lifetime as the CLI.
class MesaFile {
public:
    std::string const path;

    explicit MesaFile(std::string const& data, std::string const& suffix = "")
      : path(testing::TempDir() + "octoii_mesa_" + std::to_string(getpid()) + "_" +
            testing::UnitTest::GetInstance()->current_test_info()->name() + suffix + ".data") {
        std::ofstream out(path, std::ios::out | std::ios::noreplace);
        out.exceptions(std::ios::badbit | std::ios::failbit);
        out << data;
        out.close();
    }

    ~MesaFile() {
        std::remove(path.c_str());
    }
};

std::string analyticProfile(double gamma) {
    std::ostringstream s;
    s << "1 2\nmodel_number star_age\n10 2.3D+09\n\n1 2 3 4 5\n"
         "zone logP logT logRho radius_cm\n"
      << std::setprecision(17);
    for (int i = 0; i <= 32; ++i) {
        double const r = 1. - i / 32.;
        double const d = std::max(1.e-10, std::pow(1 - r * r, 3));
        s << i + 1 << ' ' << 15 + gamma * std::log10(d) << " 6.5 " << std::log10(100 * d) << ' '
          << r * 7.e10 << '\n';
    }
    return s.str();
}

TEST(Scf, MesaParticleSpline) {
    // Directly test both spline knots and the potential derivative,
    // including a nonunit gravitational constant.
    scf::Particle const pt{.mass = 2, .softening = .25};
    EXPECT_DOUBLE_EQ(pt.enclosedMass(0), 0.);
    EXPECT_NEAR(pt.enclosedMass(.25), 2 * 19. / 30, 1.e-14);
    EXPECT_DOUBLE_EQ(pt.enclosedMass(.5), 2.);
    EXPECT_NEAR(pt.potential(0, 3), -1.4 * 24, 1.e-14);
    EXPECT_NEAR(pt.potential(.25, 3), -14. / 15 * 24, 1.e-14);
    EXPECT_DOUBLE_EQ(pt.potential(.5, 3), -12.);
    EXPECT_DOUBLE_EQ(pt.potential(2, 3), -3.);
    for (double r : {.01, .1125, .25, .375, .5, .75}) {
        double const dr = 1.e-6;
        double const derivative = (pt.potential(r + dr, 3) - pt.potential(r - dr, 3)) / (2 * dr);
        EXPECT_NEAR(derivative, 3 * pt.enclosedMass(r) / (r * r), 2.e-8);
    }
}

// Analytic loaded n=1 envelope. In stellar units H=sin(k(1-r))/(kr).
// Only the region outside the cut enters the fit. Values inside the
// cut deliberately continue the singular envelope instead of the core.
constexpr double solarMass = PhysicalConstants::solarMass<double>(), solarRadius = PhysicalConstants::solarRadius<double>();
constexpr double Hunit = PhysicalConstants::gravitationalConstant<double>() * solarMass / solarRadius;
constexpr double Dunit = solarMass / (solarRadius * solarRadius * solarRadius);
constexpr double kR = 1.3;
std::string loadedEnvelope(bool header = true, bool column = false, bool spin = false) {
    std::ostringstream out;
    if (header)
        out << "model_number star_mass\n7 1D0\n";
    out << "zone rho pressure " << (column ? "radius_cm mass" : "radius")
        << (spin ? " i_rot omega dm_bar" : "") << "\n"
        << std::setprecision(17);
    for (int i = 64; i > 0; --i) {
        double const r = i / 64.;
        double const h = std::max(1.e-12, std::sin(kR * (1 - r)) / (kR * r));
        double const rho = kR * kR * h * Dunit / (4 * std::numbers::pi);
        out << 65 - i << ' ' << rho << ' ' << .5 * rho * h * Hunit << ' '
            << r * (column ? solarRadius : 1.);
        if (column)
            out << ' ' << r * (h + std::cos(kR * (1 - r)));
        if (spin)
            out << ' ' << .6 * solarRadius * solarRadius * r * r << ' '
                << -.04 * (1 - .25 * r * r) * std::sqrt(Hunit) / solarRadius << ' ' << rho * r * r;
        out << '\n';
    }
    return out.str();
}

// An n=1 sphere with a prescribed shellular spin, both supplied in CGS.
// The exact face weights also give an independent check on total spin.
std::string spinningProfile(double speed, double& mean, bool useJ = false) {
    std::ostringstream out;
    out << "star_mass\n1\nzone radius rho pressure dm_bar " << (useJ ? "j_rot" : "omega") << '\n'
        << std::setprecision(17);
    mean = 0;
    double total = 0;
    for (int i = 128; i > 0; --i) {
        double const r = i / 128.;
        double const d = std::max(1.e-10, std::sin(std::numbers::pi * r) / r);
        double const dm = d * r * r;
        double const w = speed * (1 - .5 * r * r);
        double const j = (2. / 3) * w * r * r;
        total += dm;
        mean += dm * j;
        out << 129 - i << ' ' << r << ' ' << d << ' ' << 1.e15 * d * d << ' ' << dm << ' '
            << (useJ ? j * solarRadius * std::sqrt(Hunit) : w * std::sqrt(Hunit) / solarRadius)
            << '\n';
    }
    mean /= total;
    return out.str();
}

TEST(Scf, MesaRotationSingle) {
    double mean;
    MesaFile file(spinningProfile(.31, mean));
    scf::Parameters p;
    p.tolerance = 1.e-7;
    p.star[0] = {.mesaProfile = file.path, .mesaRotation = true};
    auto const model = scf::solve(32, 1, 1, p, field);
    checkBalance(model, p);
    auto const& a = model.star[0];
    ASSERT_TRUE(a.flow);
    EXPECT_NEAR(a.referenceSpin, mean * std::sqrt(p.size), 1.e-13);
    EXPECT_NEAR(a.spin / a.referenceSpin, 1, 4 * p.tolerance);
    double const wi = model.velocity(.05, 0)[1] / .05;
    double const wo = model.velocity(.28, 0)[1] / .28;
    EXPECT_GT(wi, 1.1 * wo);
    EXPECT_GT(wo, 0.);
    EXPECT_EQ(model.velocity(.05, 0, .1), model.velocity(.05, 0));
    // d(centrifugal integral)/ds = v_phi^2/s.
    for (double s : {.023, .082, .173, .269}) {
        double const v = model.velocity(s, 0)[1];
        double const derivative =
            (model.level(s + 1.e-6, 0, 0) - model.level(s - 1.e-6, 0, 0)) / 2.e-6;
        EXPECT_NEAR(derivative, v * v / s, 1.e-8);
    }
    p.axisRatio = .92;
    EXPECT_THROW(scf::solve(32, 1, 1, p, field), std::invalid_argument);
}

TEST(Scf, MesaRotationDetached) {
    std::array<double, 2> mean{};
    MesaFile left(spinningProfile(.16, mean[0]));
    MesaFile right(spinningProfile(.24, mean[1], true), "_secondary");
    scf::Parameters p;
    p.binary = true;
    p.size = .35;
    p.star[0] = {.fill = .9, .mesaProfile = left.path, .mesaRotation = true};
    p.star[1] = {.fill = .9, .mesaProfile = right.path, .mesaRotation = true};
    auto const m = scf::solve(64, 1, 1, p, field);
    checkBalance(m, p);
    ASSERT_FALSE(m.reflectedX);
    for (int s = 0; s < 2; ++s) {
        auto const& a = m.star[s];
        ASSERT_TRUE(a.flow);
        EXPECT_NEAR(a.referenceSpin, mean[s] * .5 * std::sqrt(.5 * .38 * p.size), 1.e-13);
        EXPECT_NEAR(a.spin / a.referenceSpin, 1., .03);
        EXPECT_LE(a.forceError, p.flowTolerance);
        EXPECT_LE(a.fluxError, p.flowTolerance);
        auto const v = m.velocity(a.center + .03, .04, .02);
        auto const w = m.velocity(a.center + .03, .04, -.02);
        EXPECT_DOUBLE_EQ(v[0], w[0]);
        EXPECT_DOUBLE_EQ(v[1], w[1]);
        EXPECT_DOUBLE_EQ(v[2], -w[2]);
    }
    EXPECT_GT(m.star[1].spin, 1.4 * m.star[0].spin);
    // Independent check of weak continuity on the returned density,
    // using a translation and the quadrupole potential x*y.
    std::array<double, 2> translation{}, shear{}, spin{};
    auto const x = [&](int i) { return (i + .5 - m.width / 2) * m.spacing; };
    std::size_t cell = 0;
    for (int i = 0; i < m.width; ++i) {
        int const s = m.component(i);
        double const dx = x(i) - m.star[s].center;
        for (int j = 0; j < m.width; ++j)
            for (int k = 0; k < m.width; ++k) {
                double const rho = m.density[cell++];
                if (!rho)
                    continue;
                double const dm = rho * m.spacing * m.spacing * m.spacing;
                auto const v = m.velocity(x(i), x(j), x(k));
                double const ux = v[0] + m.omega * x(j), uy = v[1] - m.omega * (x(i) - m.axis);
                translation[s] += dm * uy;
                shear[s] += dm * (x(j) * ux + dx * uy);
                spin[s] += dm * (dx * (uy + m.omega * dx) - x(j) * v[0]);
            }
    }
    for (int s = 0; s < 2; ++s) {
        EXPECT_NEAR(translation[s], 0., p.tolerance);
        EXPECT_NEAR(shear[s], 0., p.tolerance * p.size);
        EXPECT_NEAR(spin[s], m.star[s].spin, 1.e-10);
    }
    p.flowTolerance = 1.e-6;
    EXPECT_THROW(scf::solve(64, 1, 1, p, field), std::runtime_error);
    p.contact = .1;
    EXPECT_THROW(scf::solve(32, 1, 1, p, field), std::invalid_argument);
}

TEST(Scf, MesaRotationParticle) {
    MesaFile f(loadedEnvelope(true, false, true));
    scf::Parameters p;
    p.star[0] = {
        .mesaProfile = f.path, .mesaCoreRadius = .5, .mesaParticle = true, .mesaRotation = true};
    auto const m = scf::solve(32, 1, 1, p, field);
    checkBalance(m, p);
    auto const& a = m.star[0];
    ASSERT_GT(a.particle.mass, 0.);
    double sum = 0, weight = 0;
    for (int i = 1; i <= 64; ++i) {
        double const r = i / 64.;
        double const dm = r * std::sin(kR * (1 - r));
        sum -= dm * .6 * r * r * .04 * (1 - .25 * r * r);
        weight += dm;
    }
    EXPECT_LT(a.unresolvedSpin, 0.);
    EXPECT_LT(a.spin, 0.);
    EXPECT_NEAR(a.spin / a.referenceSpin, 1., 4 * p.tolerance);
    EXPECT_NEAR(a.referenceSpin + a.unresolvedSpin, std::sqrt(p.size) * sum / weight, 1.e-13);
}

TEST(Scf, MesaRotationInvalid) {
    scf::Parameters p;
    p.star[0].mesaRotation = true;
    EXPECT_THROW(scf::solve(32, 1, 1, p, field), std::invalid_argument);
    MesaFile f(analyticProfile(2));
    p.star[0].mesaProfile = f.path;
    EXPECT_THROW(scf::Structure::make(p.star[0], 1, 1), std::invalid_argument);
    for (auto const& rows : {"1 1 1 1 0\n2 .5 2 4 0\n", "1 1 1 1 1\n2 .5 2 4 -1\n"}) {
        MesaFile invalid(std::string("zone radius rho pressure omega\n") + rows, "_invalid");
        p.star[0].mesaProfile = invalid.path;
        p.star[0].mesaMass = 1;
        EXPECT_THROW(scf::Structure::make(p.star[0], 1, 1), std::invalid_argument);
    }
}

TEST(Scf, MesaParticleFitAndBalance) {
    MesaFile f(loadedEnvelope());
    scf::Parameters p;
    auto& star = p.star[0];
    star = {.mesaProfile = f.path, .mesaCoreRadius = .5, .mesaParticle = true};
    auto const m = scf::solve(32, 1, 1, p, field);
    checkBalance(m, p);
    auto const& a = m.star[0];
    EXPECT_GT(a.particle.mass, 0.);
    EXPECT_NEAR(a.particle.softening, .25 * p.size, 1.e-14);
    EXPECT_LT(a.particle.mass, a.coreMass);
    EXPECT_LT(m.binding, m.virial);
    EXPECT_EQ(a.particle.x, 0);
    EXPECT_EQ(a.particle.acceleration, 0);

    // Independent midpoint integration out to r=1/2 in stellar units.
    // The exterior solution fixes both H and the enclosed mass there.
    auto const e = scf::Structure::make(star, 1., 1.);
    double const H0 = 1 / (e.mesaEnthalpyScale() * Hunit);
    double const D0 = 1 / (e.mesaDensityScale() * Dunit);
    double gas = 0, h = H0;
    constexpr double dr = .5 / 8192;
    scf::Particle const pt{.mass = a.particle.mass, .softening = .25};
    for (int i = 0; i < 8192; ++i) {
        double const r = (i + .5) * dr;
        double const dm = 4 * std::numbers::pi * r * r * dr * D0 * e.density(h / H0);
        double const dh = (gas + .5 * dm + pt.enclosedMass(r)) * dr / (r * r);
        gas += 4 * std::numbers::pi * r * r * dr * D0 * e.density((h - .5 * dh) / H0);
        h -= dh;
    }
    double const he = std::sin(.5 * kR) / (.5 * kR);
    EXPECT_NEAR(h, he, 2.e-6);
    EXPECT_NEAR(gas + pt.mass, .5 * (he + std::cos(.5 * kR)), 2.e-6);
    EXPECT_NEAR(e.interfaceH * H0, he, 1.e-9);

    p.axisRatio = .9;
    star.mesaMass = 1;
    auto const rot = scf::solve(32, 1, 1, p, field);
    checkBalance(rot, p);
    EXPECT_GT(rot.omega, 0);
    EXPECT_DOUBLE_EQ(rot.star[0].particle.mass, pt.mass);
}

TEST(Scf, MesaParticleBinaries) {
    MesaFile f(loadedEnvelope(false, true));
    scf::Parameters p;
    p.binary = true;
    p.massRatio = .8;
    p.star[1] = {.mesaProfile = f.path, .mesaCoreRadius = .5, .mesaParticle = true};
    auto const mixed = scf::solve(64, 1, 1, p, field);
    checkBalance(mixed, p, field, .035);
    EXPECT_EQ(mixed.star[0].particle.mass, 0);
    EXPECT_GT(mixed.star[1].particle.mass, 0);
    p.star[0] = p.star[1];
    auto const detached = scf::solve(64, 1, 1, p, field);
    checkBalance(detached, p, field, .035);
    EXPECT_NEAR(detached.star[1].particle.mass / detached.star[0].particle.mass, .8, 1.e-12);
    p.massRatio = 1;
    p.contact = .25;
    auto const twins = scf::solve(64, 1, 1, p, field);
    checkBalance(twins, p, field, .035);
    EXPECT_DOUBLE_EQ(twins.star[0].particle.x, -twins.star[1].particle.x);
    EXPECT_DOUBLE_EQ(twins.star[0].particle.acceleration, -twins.star[1].particle.acceleration);
    p.freeMassRatio = true;
    auto const free = scf::solve(64, 1, 1, p, field, &twins);
    checkBalance(free, p, field, .035);
    EXPECT_NEAR(free.star[1].mass / free.star[0].mass, 1., 1.e-4);
}

TEST(Scf, RejectsInvalidMesaParticle) {
    MesaFile f(loadedEnvelope(false));
    scf::Parameters p;
    auto& s = p.star[0];
    s.mesaParticle = true;
    EXPECT_THROW(scf::solve(32, 1, 1, p), std::invalid_argument);
    s.mesaProfile = f.path;
    EXPECT_THROW(scf::solve(32, 1, 1, p), std::invalid_argument);
    s.mesaCoreRadius = .5;
    EXPECT_THROW(scf::solve(32, 1, 1, p), std::invalid_argument);
    s.mesaMass = .001;
    EXPECT_THROW(scf::Structure::make(s, 1., 1.), std::invalid_argument);
    s.mesaMass = 1;
    EXPECT_NO_THROW(scf::Structure::make(s, 1., 1.));
    p.binary = true;
    p.contact = .1;
    p.star[1] = s;
    p.star[1].mesaParticle = false;
    p.star[1].mesaMass = 0;
    EXPECT_THROW(scf::solve(32, 1, 1, p), std::invalid_argument);
}

TEST(Scf, MesaStructuralEos) {
    scf::Structure eos;
    {
        MesaFile file("1 2 3 4\nzone pressure radius rho\n"
                      "1 4D+00 0 4\n2 2 0.5 2\n3 1 1 1\n");
        // P=rho, H=log(rho). Exercise the exact gamma=1 limit, a
        // finite surface pressure and the reverse input order.
        eos = scf::Structure::make({.mesaProfile = file.path}, std::log(4.), 4.);
    }
    for (double d : {1.01, 1.9, 2., 2.7, 4.}) {
        EXPECT_NEAR(eos.density(std::log(d)), d, 1.e-13);
        EXPECT_NEAR(eos.enthalpy(d), std::log(d), 1.e-13);
        EXPECT_NEAR(eos.pressure(d), d - 1., 1.e-13);
    }
    EXPECT_EQ(eos.density(0), 0);
    EXPECT_EQ(eos.pressure(0), 0);
    EXPECT_THROW(eos.pressure(.99), std::domain_error);
    EXPECT_THROW(eos.enthalpy(.99), std::domain_error);
    EXPECT_NEAR(eos.mesaDensityScale(), 1., 1.e-14);
    EXPECT_NEAR(eos.mesaEnthalpyScale(), 1., 1.e-14);
}

TEST(Scf, MesaShallowSegments) {
    for (double gamma : {.87, 1. - 1.e-9, 1. + 1.e-9}) {
        MesaFile f(analyticProfile(gamma));
        auto const e = scf::Structure::make({.mesaProfile = f.path}, 2., 1.);
        for (double h : {.1, 1., 1.8}) {
            double const d = e.density(h);
            EXPECT_NEAR(e.enthalpy(d), h, 1.e-12);
            double const dl = 1.e-6;
            double const dp = e.pressure(e.density(h + dl)) - e.pressure(e.density(h - dl));
            EXPECT_NEAR(dp / (2 * dl), d, 1.e-7 * d);
        }
        if (gamma < .9) {
            EXPECT_THROW(e.density(20), std::runtime_error);
        }
    }
}

TEST(Scf, MesaLegacyAndGasCore) {
    std::string const header(13, '\n');
    MesaFile f(header + "1 9 -2 -4 2 0\n2 8 -1 -2 1 0\n3 7 0 0 0 0\n");
    auto const e = scf::Structure::make({.mesaProfile = f.path}, 1.98, 1.);
    // P=rho^2. Check interior points on both segments.
    for (double d : {.05, .1, .7, 1.}) {
        EXPECT_NEAR(e.density(2 * (d - .01)), d, 3.e-14);
        EXPECT_NEAR(e.pressure(d), d * d - .0001, 3.e-14);
        EXPECT_NEAR(e.enthalpy(d), 2 * (d - .01), 3.e-14);
    }
    auto const c = scf::Structure::make({.mesaProfile = f.path, .mesaCoreRadius = .1}, 1.98, 2.);
    EXPECT_NEAR(c.interfaceH, .18, 3.e-14);
    EXPECT_EQ(c.coreIndex, 3);
    EXPECT_DOUBLE_EQ(c.coreDensity, c.envelopeDensity);
    EXPECT_NEAR(c.density(c.interfaceH), c.coreDensity, 1.e-13);
    EXPECT_NEAR(c.pressure(c.coreDensity), c.coreH * c.coreDensity / 4, 1.e-13);
    EXPECT_NEAR(c.density(1.98), 2., 1.e-12);
    for (double h : {.05, .15, .21, .9, 1.97}) {
        double const dl = 1.e-6;
        double const dp = c.pressure(c.density(h + dl)) - c.pressure(c.density(h - dl));
        EXPECT_NEAR(dp / (2 * dl), c.density(h), 2.e-9);
        EXPECT_NEAR(c.enthalpy(c.density(h)), h, 1.e-12);
    }
}

TEST(Scf, MesaSphericalAndRotating) {
    MesaFile f(analyticProfile(2));
    scf::Parameters p;
    p.tolerance = 1.e-7;
    p.star[0].index = 1;
    auto const exact = scf::solve(32, 1, 1, p, field);
    p.star[0] = {.mesaProfile = f.path};
    auto const m = scf::solve(32, 1, 1, p, field);
    checkBalance(m, p);
    double error = 0;
    for (std::size_t i = 0; i < m.density.size(); ++i)
        error += std::abs(m.density[i] - exact.density[i]);
    EXPECT_LT(error * std::pow(m.spacing, 3), .001);
    p.star[0].mesaCoreRadius = .35;
    p.axisRatio = .9;
    p.tolerance = 1.e-5;
    auto const rotating = scf::solve(32, 1, 1, p, field);
    checkBalance(rotating, p);
    EXPECT_GT(rotating.omega, 0);
    EXPECT_GT(rotating.star[0].coreMass, 0);
}

TEST(Scf, MesaBinaries) {
    MesaFile f(analyticProfile(5. / 3.));
    scf::Parameters p;
    p.binary = true;
    p.massRatio = .8;
    p.star[1].mesaProfile = f.path;
    auto const mixed = scf::solve(32, 1, 1, p, field);
    checkBalance(mixed, p);
    EXPECT_FALSE(mixed.star[0].eos.mesa);
    EXPECT_TRUE(mixed.star[1].eos.mesa);
    p.star[0].mesaProfile = f.path;
    p.star[1].fill = 1.;
    checkBalance(scf::solve(32, 1, 1, p, field), p);
    p.star[1].fill = .95;
    p.contact = .25;
    p.massRatio = 1;
    for (bool freeQ : {false, true}) {
        p.freeMassRatio = freeQ;
        auto const m = scf::solve(32, 1, 1, p, field);
        checkBalance(m, p);
        EXPECT_EQ(m.star[0].eos.mesa, m.star[1].eos.mesa);
        EXPECT_EQ(m.star[0].eos.mesaH, m.star[1].eos.mesaH);
    }
}

TEST(Scf, RejectsInvalidMesa) {
    auto const bad = [](std::string const& body) {
        MesaFile f("zone rho pressure radius\n" + body);
        EXPECT_THROW(scf::Structure::make({.mesaProfile = f.path}, 1., 1.), std::invalid_argument);
    };
    bad("1 1 1 3\n");
    bad("1 1 1 3\n2 2 2\n");
    bad("1 1 1 3\n2 1 2 2\n");
    bad("1 1 1 3\n2 2 1 2\n");
    bad("1 1 1 3\n2 2 2 3\n");
    bad("1 1 1 3\n2 NaN 2 2\n");
    bad("1 1 1 3\n2 2 -1 2\n");
    bad("1 1 1 3\n2 2 2x 2\n");
    scf::Star s;
    s.mesaCoreRadius = .5;
    EXPECT_THROW(scf::Structure::make(s, 1., 1.), std::invalid_argument);
    MesaFile file(analyticProfile(2));
    s.mesaProfile = file.path;
    s.coreIndex = 3;
    EXPECT_THROW(scf::Structure::make(s, 1., 1.), std::invalid_argument);
    scf::Parameters p;
    p.binary = true;
    p.contact = .25;
    p.star[0].mesaProfile = file.path;
    EXPECT_THROW(scf::solve(32, 1, 1, p, field), std::invalid_argument);
    p.star[1].mesaProfile = file.path;
    p.star[1].mesaCoreRadius = .5;
    EXPECT_THROW(scf::solve(32, 1, 1, p, field), std::invalid_argument);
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
        auto const two =
            scf::Structure::make({.index = 3, .coreIndex = 1, .densityJump = 2}, 2 * h, amplitude);
        EXPECT_EQ(two.envelopeDensity, h);
        EXPECT_EQ(two.coreDensity, 2 * h);
        EXPECT_NEAR(two.pressure(two.coreDensity) / (h * h), .25, 1.e-13);
        EXPECT_NEAR(two.pressure(two.envelopeDensity) / (h * h), .25, 1.e-13);
    }
}

TEST(Scf, CoreRatiosRetainTheirScaleUntilTheFinalProduct) {
    auto const e = scf::Structure::make(
        {.index = 1, .coreIndex = 1, .interface = 0x1p-900, .densityJump = 0x1p200}, 0x1p400,
        0x1p-400);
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
    double previous = 1, previousMean = 1;
    for (int n : {16, 32, 64}) {
        auto const m = scf::solve(n, 1, 1, p, field);
        checkBalance(m, p);
        EXPECT_EQ(m.omega, 0);
        double const k = 0.5 / m.star[0].eos.amplitude;
        EXPECT_NEAR(k, 2 * radius * radius / pi, 4.e-4);
        double error = 0, meanError = 0;
        auto const r2 = [&](double i) { return std::pow((i + 0.5 - n / 2) * m.spacing, 2); };
        std::size_t cell = 0;
        for (int i = 0; i < n; ++i)
            for (int j = 0; j < n; ++j)
                for (int l = 0; l < n; ++l) {
                    double const u = pi * std::sqrt(r2(i) + r2(j) + r2(l)) / radius;
                    double const exact = u < pi ? rho0 * std::sin(u) / u : 0;
                    // Compare cell means with an independent tensor Gauss rule.
                    constexpr double a = .3872983346207417;
                    double avg = 0;
                    for (double x : {-a, 0., a})
                        for (double y : {-a, 0., a})
                            for (double z : {-a, 0., a}) {
                                double const w =
                                    pi * std::sqrt(r2(i + x) + r2(j + y) + r2(l + z)) / radius;
                                if (w < pi)
                                    avg += rho0 * std::sin(w) / w * (x ? 5 : 8) * (y ? 5 : 8) *
                                        (z ? 5 : 8) / 5832.;
                            }
                    meanError += std::abs(m.density[cell] - avg);
                    error += std::abs(m.density[cell++] - exact);
                }
        error *= std::pow(m.spacing, 3);
        meanError *= std::pow(m.spacing, 3);
        EXPECT_LT(meanError, previousMean / 2);
        if (n >= 32) {
            EXPECT_LT(meanError, .003);
        }
        previousMean = meanError;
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
    p.contact = 1;
    p.freeMassRatio = true;
    p.tolerance = 1.e-7;
    for (auto& star : p.star)
        star.index = 0.3;
    constexpr gravity::Options g{.order = 4, .degree = 4};
    auto const initial = scf::solve(32, 1, 1, p, g);
    p.freeMassRatio = false;
    p.massRatio = .92268514137861;
    p.tolerance = 1.e-5;
    auto const m = scf::solve(32, 1, 1, p, g, &initial);
    checkBalance(m, p, g, .02);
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

TEST(Scf, IntegratedEnthalpy) {
    using scf::detail::average;
    using scf::detail::Gradient;
    auto const expect = [](double actual, double ref) {
        EXPECT_NEAR(actual, ref, 2.e-9 * std::max(1., std::abs(ref)));
    };
    for (double p : {.3, 1.3, 1., 1.5, 2.5}) {
        expect(average(2, {0, 0, 0}, p), std::pow(2., p));
        expect(average(-1, {1, 1, 0}, p), 0);
        expect(average(.5, {1, 0, 0}, p), 1 / (p + 1));
        expect(average(0, {0, -1, 0}, p), std::pow(.5, p + 1) / (p + 1));
        expect(average(-.5, {1, 1, 1}, p), 1 / ((p + 1) * (p + 2) * (p + 3)));
        expect(average(-.75, {1, -1, 0}, p), std::pow(.25, p + 2) / ((p + 1) * (p + 2)));
        expect(average(0, {1, 1e-11, 1e-12}, p), std::pow(.5, p + 1) / (p + 1));
        for (Gradient const& g : {Gradient{.9, -.37, .22}, Gradient{-.61, .22, 0},
                 Gradient{1., 1e-7, -.00001}, Gradient{.01, .007, .003}}) {
            for (int j = -100; j <= 100; ++j) {
                double const h = j * .009;
                double const ref = average(h, g, p);
                expect(average(h, {-g[2], g[0], g[1]}, p), ref);
                double fine = 0;
                for (int k = 0; k < 8; ++k) {
                    double center = h;
                    for (int l = 0; l < 3; ++l)
                        center += g[l] * ((k >> l) & 1 ? .25 : -.25);
                    fine += average(center, {.5 * g[0], .5 * g[1], .5 * g[2]}, p) / 8;
                }
                expect(fine, ref);
            }
        }
    }
}

TEST(Scf, FractionalSaddleMassAndFirstMoment) {
    using scf::detail::Geometry;
    using scf::detail::Measure;
    using Pair = std::array<double, 2>;
    constexpr double q = .98;
    auto const check = [](double actual, double expected) {
        EXPECT_NEAR(actual, expected, 5.e-14);
    };
    for (int n : {32, 64, 128, 256})
        for (int j = -100; j <= 100; ++j) {
            double const cut = j * .0037;
            double const h = 1. / n;
            Measure slab, exact, projected;
            for (int i = 0; i < n; ++i) {
                double const x = (i + .5) * h - .5;
                Geometry const w(x, h, cut);
                slab.add(h, w);
                exact.add(h * (1. + .7 * x), w);
            }
            check(slab.sum[0], cut + .5);
            check(slab.sum[1], .5 - cut);
            check(slab.moment[0], .5 * (cut * cut - .25));
            check(slab.moment[1], .5 * (.25 - cut * cut));
            check(slab.separation(), .5);
            Pair const m{1. / (1 + q), q / (1 + q)};
            auto const scale = exact.scales(m, 1.);
            double all = 0;
            for (int i = 0; i < n; ++i) {
                double const x = (i + .5) * h - .5;
                Geometry const w(x, h, cut);
                double const d = h * (1. + .7 * x) * (scale[0] * w.left + scale[1] * w.right);
                all += d * x;
                projected.add(d, w);
            }
            check(projected.sum[0], m[0]);
            check(projected.sum[1], m[1]);
            check(projected.moment[0] + projected.moment[1], all);
        }
}

TEST(Scf, FreeRatioCriticalAndContinuation) {
    scf::Parameters p;
    p.binary = true;
    p.freeMassRatio = true;
    p.massRatio = .98;
    p.contact = 1;
    p.tolerance = 1.e-7;
    for (auto& star : p.star)
        star.index = .3;
    constexpr gravity::Options g{.order = 4, .degree = 4};
    auto const a = scf::solve(32, 1, 1, p, g);
    checkBalance(a, p, g, .02);
    EXPECT_NEAR(a.star[1].mass / a.star[0].mass, .92268514, 3.e-4);
    EXPECT_FALSE(a.reflectedX);
    EXPECT_DOUBLE_EQ(a.star[0].constant, std::min(a.l2.potential, a.l3.potential));
    auto const b = scf::solve(64, 1, 1, p, g, &a);
    checkBalance(b, p, g);
    EXPECT_NEAR(b.star[1].mass / b.star[0].mass, .98495724, 3.e-4);
    EXPECT_LT(b.virialError, a.virialError);
    auto const c = scf::solve(32, 1, 1, p, g, &a);
    EXPECT_NEAR(c.star[1].mass / c.star[0].mass, a.star[1].mass / a.star[0].mass, 5.e-5);
    EXPECT_THROW(scf::solve(16, 1, 1, p, g, &a), std::invalid_argument);
}

TEST(Scf, SingleRotationAndStructure) {
    for (bool composite : {false, true})
        for (double ratio : {1., .85}) {
            scf::Parameters p;
            p.axisRatio = ratio;
            if (composite)
                p.star[0].coreIndex = 3;
            auto const m = scf::solve(32, 1, 1, p, field);
            checkBalance(m, p);
            EXPECT_EQ(m.omega > 0, ratio < 1);
            EXPECT_FALSE(m.averages.empty());
        }
}

TEST(Scf, UnequalDetachedAndSemiDetached) {
    for (bool composite : {false, true})
        for (double fill : {.95, 1.}) {
            scf::Parameters p;
            p.binary = true;
            p.massRatio = .8;
            p.star[1].fill = fill;
            if (composite)
                for (auto& s : p.star)
                    s.coreIndex = 3;
            auto const m = scf::solve(32, 1, 1, p, field);
            checkBalance(m, p);
            if (fill == 1) {
                EXPECT_DOUBLE_EQ(m.star[1].constant, m.l1.potential);
            }
        }
}

TEST(Scf, FreeRatioContactControls) {
    for (bool composite : {false, true}) {
        scf::Parameters p;
        p.binary = true;
        p.contact = .25;
        p.freeMassRatio = true;
        if (composite)
            for (auto& s : p.star)
                s.coreIndex = 3;
        auto const m = scf::solve(32, 1, 1, p, field);
        checkBalance(m, p);
        EXPECT_NEAR(m.star[1].mass / m.star[0].mass, 1., 1.e-4);
        EXPECT_FALSE(m.reflectedX);
    }
}

TEST(Scf, InvalidFreeRatio) {
    scf::Parameters p;
    p.freeMassRatio = true;
    EXPECT_THROW(scf::solve(32, 1, 1, p), std::invalid_argument);
    p.binary = true;
    EXPECT_THROW(scf::solve(32, 1, 1, p), std::invalid_argument);
    p.contact = 1.01;
    EXPECT_THROW(scf::solve(32, 1, 1, p), std::invalid_argument);
    p.contact = .25;
    p.maxIterations = 1;
    EXPECT_THROW(scf::solve(32, 1, 1, p), std::runtime_error);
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
