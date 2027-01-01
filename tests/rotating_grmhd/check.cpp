#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <limits>
#include <stdexcept>

#include <gtest/gtest.h>

#include "rotating_grmhd_data.hpp"
#include "rotating_grmhd_surface.hpp"

namespace {

using V = grmhd::Vector;
using tov::MagneticSample;
using tov::MagneticStar;
constexpr valencia::Eos poly{2}, bsk{1.75, true};
constexpr double spin = .01509, current = .08;

double volume(MagneticSample const &s) {
    return std::exp(-3 * s.geometry[fo_ccz4::logPhi]);
}

// Two tangential discontinuities, including the periodic seam. Constant
// pressure and |B|, v = B_normal = 0 are a weak stationary solution.
TEST(RotatingGRMHD, CurrentSheets) {
    auto const geometry = fo_ccz4::minkowski();
    struct Sheets {
        std::array<grmhd::Conserved, 2> u;
        auto const &trace(std::size_t cell, int) const {
            return u[cell];
        }
    } sheets;
    for (int i = 0; i < 2; ++i) {
        sheets.u[i] = grmhd::fromPrimitive(geometry,
            {1., {}, .1, {0., i == 0 ? .125 : -.125, 0.}, 0.}, poly);
    }
    for (bool const fixed : {true, false}) {
        grmhd::Parameters const p{.gamma = poly.gamma, .fixedMetric = fixed};
        grmhd::Dg<1, 2> grid(2, p, {.length = 1, .periodic = true});
        int node = 0;
        auto init = [&] {
            node = 0;
            grid.initialize([&](auto const &) {
                return grmhd::State{geometry, sheets.trace(node++ / 2, 0)};
            });
        };
        init();
        double const dt = grid.stableStep(.1);
        if (!fixed) {
            EXPECT_THROW(grid.stepBalanced(dt, sheets), std::invalid_argument);
            continue;
        }
        grid.stepBalanced(dt, sheets);
        node = 0;
        grid.forEachNode([&](auto const &, grmhd::State const &u, double) {
            EXPECT_EQ(u.fluid, sheets.trace(node / 2, 0));
            ++node;
        });
        EXPECT_EQ(node, 4);
        // The same field jump must dissipate under the unbalanced HLL flux.
        grid.step(dt);
        grid.forEachNode([&](auto const &, grmhd::State const &u, double) {
            EXPECT_LT(std::abs(u.fluid[grmhd::magnetic + 1]), .125);
        });
        init();
        grid.stepBalanced(dt, sheets, [](auto, int, int, auto const &, auto &rate) {
            rate.fluid[grmhd::tau] += .01;
        });
        grid.forEachNode([&](auto const &, grmhd::State const &u, double) {
            EXPECT_NEAR(u.fluid[grmhd::tau] - sheets.u[0][grmhd::tau], .01 * dt, 1e-15);
        });
    }
}

TEST(RotatingGRMHD, MixedSurface) {
    grmhd::Parameters const p{.gamma = 2, .fixedMetric = true,
        .atmosphere = {1.e-6, 1.e-9, 1.01, 1}};
    std::array<grmhd::State, 8> element;
    for (int i = 0; i < 8; ++i) {
        auto &v = element[i];
        v.geometry = fo_ccz4::minkowski();
        v.geometry[fo_ccz4::logPhi] = -.02 * i;
        v.fluid = grmhd::fromPrimitive(v.geometry,
            {.01, {0, .1, 0}, .001, {.0002, 0, .0001}, .0003}, poly);
    }
    auto const before = element;
    tov::SurfaceExchange exchange;
    // Upper x nodes are exterior, lower x nodes have unequal masses.
    ASSERT_TRUE(tov::surface_detail::redistribute(element, 240, p, 2, 1, exchange));
    grmhd::Conserved delta{};
    double torque = 0;
    for (int i = 0; i < 8; ++i) {
        auto const &v = element[i];
        auto const &old = before[i].fluid;
        EXPECT_TRUE(valencia::admissible(v.geometry, v.fluid, poly));
        for (int k = 0; k < grmhd::magnetic; ++k) {
            delta[k] += v.fluid[k] - old[k];
        }
        for (int k = grmhd::magnetic; k <= grmhd::cleaning; ++k) {
            EXPECT_EQ(v.fluid[k], old[k]);
        }
        torque += 2 * ((i / 4) * (v.fluid[1] - old[1]) - (i / 2 % 2) * (v.fluid[0] - old[0]));
        if (i >= 4) {
            EXPECT_EQ(v.fluid[1], 0);
        } else {
            EXPECT_GT(v.fluid[grmhd::mass], old[grmhd::mass]);
        }
    }
    for (double const v : delta) EXPECT_NEAR(v, 0., 1.e-16);
    EXPECT_LT(torque, 0.);
    EXPECT_NEAR(exchange.transferJ, torque, 1.e-16);

    // The last recipient would have insufficient energy. Reject the
    // entire transaction and leave both conserved states and budget alone.
    element[7].fluid[grmhd::tau] = -1.;
    auto const bad = element;
    double const saved = exchange.transferJ;
    EXPECT_FALSE(tov::surface_detail::redistribute(element, 240, p, 2, 1, exchange));
    for (int i = 0; i < 8; ++i) EXPECT_EQ(element[i].fluid, bad[i].fluid);
    EXPECT_EQ(exchange.transferJ, saved);
}

TEST(RotatingGRMHD, PrescribedExteriorBudget) {
    tov::SurfaceExchange exchange;
    grmhd::Parameters const p{.gamma = 2, .fixedMetric = true,
        .atmosphere = {1.e-6, 1.e-9, 1.01, 1}};
    tov::StellarSystem::Parameters settings{p, &exchange};
    using Grid = fo_ccz4::Dg<3, 2, tov::StellarSystem>;
    Grid grid(1, settings, {.length = 2., .periodic = false});
    grmhd::State initial{fo_ccz4::minkowski(), {}};
    initial.fluid[grmhd::magnetic] = 1.e-4;
    ASSERT_TRUE(valencia::applyAtmosphere(initial.geometry, initial.fluid, poly, p.atmosphere));
    auto reference = [&](auto const &) { return initial; };
    grid.initialize(reference);
    double const dt = grid.stableStep(.1);
    grid.stepBalanced(dt, reference, [](auto, int, int, auto const &, auto &rate) {
        rate.fluid[grmhd::mass] += 1.e-6;
        rate.fluid[grmhd::tau] += 1.e-7;
    });
    grid.forEachNode([&](auto const &, grmhd::State const &u, double) {
        EXPECT_EQ(u.fluid, initial.fluid);
    });
    EXPECT_NEAR(exchange.exteriorMass, -8.e-6 * dt, 1.e-19);
    EXPECT_NEAR(exchange.exteriorTau, -8.e-7 * dt, 1.e-19);
    EXPECT_EQ(grid.statistics().massChange, 0.);
    EXPECT_EQ(exchange.rejected, 0u);
    settings.fixedMetric = false;
    EXPECT_THROW(settings.validate(), std::invalid_argument);
}

TEST(RotatingGRMHD, Seed) {
    tov::RotatingStar const plain(spin, poly, 96, 5);
    double const R = plain.equilibrium().pole, mu = .02;
    tov::DipoleSeed const seed(plain, mu);
    auto const center = seed.sample({});
    EXPECT_NEAR(volume(center) * center.magnetic[2], 5 * mu / (R * R * R), 1e-17);
    for (double const k : {1 - 1e-8, 1., 1 + 1e-8, 3.}) {
        double const r = R * k;
        auto const a = seed.sample({0, 0, r}), b = seed.sample({r, 0, 0});
        EXPECT_NEAR(volume(a) * a.magnetic[2] * r * r * r, 2 * mu, 2e-8);
        EXPECT_NEAR(volume(b) * b.magnetic[2] * r * r * r, -mu, 2e-8);
        EXPECT_EQ(b.geometry, plain.sample({r, 0, 0}).geometry);
    }
    auto const p = plain.sample({1, 2, 3});
    auto const z = tov::DipoleSeed(plain, 0).sample({1, 2, 3});
    EXPECT_EQ(z.magnetic, V{});
    EXPECT_EQ(z.velocity, p.velocity);
    EXPECT_EQ(z.rho, p.rho);
    EXPECT_EQ(z.geometry, p.geometry);
}

TEST(RotatingGRMHD, LimitsAndRecovery) {
    for (auto const eos : {poly, bsk}) {
        tov::RotatingStar const plain(spin, eos, 128, 6);
        MagneticStar const zero(spin, 0, eos, 128, 6);
        EXPECT_NEAR(zero.equilibrium().mass, plain.equilibrium().mass, 1e-12);
        EXPECT_NEAR(zero.equilibrium().angularMomentum, plain.equilibrium().angularMomentum, 1e-12);
        EXPECT_EQ(zero.equilibrium().centralField, 0);
        MagneticStar const star(spin, current, eos, 128, 6);
        auto const &q = star.equilibrium();
        EXPECT_LE(q.residual, 2e-11);
        EXPECT_GT(q.centralField, q.polarField);
        EXPECT_GT(q.polarField, 0);
        EXPECT_GT(q.equator, q.pole);
        EXPECT_GT(q.baryonMass, q.mass);
        EXPECT_GT(q.mass, zero.equilibrium().mass);
        EXPECT_GT(q.angularMomentum, 0);
        EXPECT_NEAR(star.sample({}).rho, plain.sample({}).rho, 2e-16);
        valencia::Atmosphere const floor{1e-9, 1e-16, 1.01, 1};
        for (auto const x : {V{}, V{2, 1, 3}, V{0, 0, 3}, V{0, 0, 15}, V{15, 2, -1}}) {
            auto const a = star.sample(x);
            auto const u = tov::magneticState(a, eos, floor);
            grmhd::Point const gas(u.geometry, u.fluid, eos);
            auto const &v = gas.primitive;
            EXPECT_EQ(v.cleaning, 0);
            if (a.rho > 0) {
                EXPECT_NEAR(v.rho, a.rho, 1e-12);
                EXPECT_NEAR(v.pressure, a.pressure, 1e-13);
                EXPECT_NEAR(a.at + spin * (x[0] * x[0] + x[1] * x[1]) * a.potential,
                    star.sample({}).at, 1e-16);
            } else {
                EXPECT_GE(v.rho, .99999 * floor.density);
                EXPECT_EQ(v.velocity, V{});
            }
            for (int k = 0; k < 3; ++k) {
                EXPECT_NEAR(v.magnetic[k], a.magnetic[k], 1e-16);
                EXPECT_NEAR(v.velocity[k], a.velocity[k], 1e-11);
            }
        }
        auto const far = star.sample({0, 0, 5000});
        EXPECT_NEAR(.5 * far.magnetic[2] * 5000. * 5000 * 5000 / q.moment, 1, .02);
        double const bz = star.sample({0, 0, 1e7}).magnetic[2];
        EXPECT_NEAR(.5e21 * bz / q.moment, 1, 5e-6);
        EXPECT_THROW(tov::magneticState(far, eos, {}), std::invalid_argument);
        grmhd::Parameters const params{.gamma = eos.gamma, .fixedMetric = true,
            .atmosphere = floor, .hybrid = eos.hybrid};
        grmhd::Dg<3, 3> grid(4, params, {.length = 24, .periodic = false});
        tov::initializeMagnetic(grid, star, 4, 24, params);
        double maxDiv = 0, maxB = 0;
        constexpr int offset = fo_ccz4::State{}.size() + grmhd::magnetic;
        std::array<double, 16> normal{};
        std::array<bool, 16> seen{};
        int count = 0;
        grid.forEachNodeWithGradient<offset>([&](auto const &x, auto const &u,
            double, auto const &, double div) {
            maxDiv = std::max(maxDiv, std::abs(div));
            maxB = std::max(maxB, std::abs(u.fluid[grmhd::magnetic + 2]));
            // Compare the two traces at each face center in the z=18 plane.
            if (x[2] == 18 && std::fmod(x[0], 6.) == 3 && std::fmod(x[1], 6.) == 3) {
                int const i = 4 * int(x[0] / 6) + int(x[1] / 6);
                double const bz = u.fluid[grmhd::magnetic + 2];
                if (seen[i]) {
                    EXPECT_NEAR(normal[i], bz, 1e-15);
                    ++count;
                }
                normal[i] = bz;
                seen[i] = true;
            }
        });
        EXPECT_EQ(count, 16);
        EXPECT_GT(maxB, .0001);
        EXPECT_LT(maxDiv, 5e-16);
    }
    EXPECT_THROW(MagneticStar(0, std::numeric_limits<double>::quiet_NaN()), std::invalid_argument);
}

// Maxwell in conservative Cartesian form at y=0, x>0. H_i=N B_i-(beta x E)_i.
struct Fields {
    double Ex, Ez, Bx, Bz, Hx, Hz;
    explicit Fields(MagneticSample const &s) {
        auto const &g = s.geometry;
        double const q = volume(s), shift = g[fo_ccz4::beta + 1];
        double const scale = std::exp(g[fo_ccz4::logAlpha] - 2 * g[fo_ccz4::logPhi])
            * g[fo_ccz4::metric(2, 2)];
        Ex = q * s.electric[0];
        Ez = q * s.electric[2];
        Bx = q * s.magnetic[0];
        Bz = q * s.magnetic[2];
        Hx = scale * s.magnetic[0] - shift * Ez;
        Hz = scale * s.magnetic[2] + shift * Ex;
    }
};

struct Errors {
    double H{}, M{}, euler{}, div{}, ampere{}, vac{};
};

Errors residual(valencia::Eos eos, int n, int modes, double dx) {
    MagneticStar const star(spin, current, eos, n, modes);
    Errors err;
    for (V const x : {V{1.5, 0, 2}, V{3.5, 0, 1}, V{12, 0, 4}, V{3, 0, 14}}) {
        auto const center = star.sample(x);
        Fields const c(center);
        auto at = [&](int k, double h) {
            V p = x;
            p[k] += h;
            return star.sample(p);
        };
        Fields const xp(at(0, dx)), xm(at(0, -dx)), zp(at(2, dx)), zm(at(2, -dx));
        double const div = (xp.Bx - xm.Bx + zp.Bz - zm.Bz) / (2 * dx) + c.Bx / x[0];
        err.div = std::max(err.div, std::abs(div));
        double const gt = (xp.Ex - xm.Ex + zp.Ez - zm.Ez) / (2 * dx) + c.Ex / x[0];
        double const gp = (zp.Hx - zm.Hx - xp.Hz + xm.Hz) / (2 * dx * x[0]);
        if (center.rho == 0) {
            err.vac = std::max({err.vac, std::abs(gt), std::abs(gp)});
            continue;
        }
        auto const &g = center.geometry;
        double const expected = std::exp(g[fo_ccz4::logAlpha]) * volume(center)
            * (center.energy + center.pressure) * current;
        err.ampere = std::max(err.ampere, std::abs(gp - spin * gt - expected));
        auto gas = [&](MagneticSample const &s) {
            auto const u = tov::magneticState(s, eos, {});
            return grmhd::Point(u.geometry, u.fluid, eos);
        };
        auto const v = gas(center);
        fo_ccz4::Gradient dg{};
        grmhd::Conserved divergence{};
        for (int k = 0; k < 3; ++k) {
            auto const p = at(k, dx), m = at(k, -dx);
            for (std::size_t i = 0; i < g.size(); ++i) {
                dg[k][i] = (p.geometry[i] - m.geometry[i]) / (2 * dx);
            }
            auto flux = [&](MagneticSample const &s) {
                auto const u = tov::magneticState(s, eos, {});
                return grmhd::Point(u.geometry, u.fluid, eos).flux(u.geometry, u.fluid, k);
            };
            auto const plus = flux(p), minus = flux(m);
            for (int i = 0; i < 3; ++i) {
                divergence[i] += (plus[i] - minus[i]) / (2 * dx);
            }
        }
        auto const constraint = grmhd::constraints(g, dg, v);
        auto const source = grmhd::sources(g, v, 1);
        err.H = std::max(err.H, std::abs(constraint.hamiltonian));
        for (int i = 0; i < 3; ++i) {
            err.M = std::max(err.M, std::abs(constraint.momentum[i]));
            err.euler = std::max(err.euler, std::abs(divergence[i] - source[i]));
        }
    }
    std::printf("hybrid=%d n=%d modes=%d h=%.4g H=%.8g M=%.8g Euler=%.8g "
        "divB=%.8g current=%.8g vacuum=%.8g\n", eos.hybrid, n, modes, dx, err.H,
        err.M, err.euler, err.div, err.ampere, err.vac);
    return err;
}

TEST(RotatingGRMHD, UnsubtractedResiduals) {
    for (auto const eos : {poly, bsk}) {
        auto const a = residual(eos, 96, 5, .1);
        auto const b = residual(eos, 384, 12, .025);
        EXPECT_LT(b.H, .5 * a.H);
        EXPECT_LT(b.M, .5 * a.M);
        EXPECT_LT(b.euler, .5 * a.euler);
        EXPECT_LT(b.div, .5 * a.div);
        EXPECT_LT(b.ampere, .5 * a.ampere);
        EXPECT_LT(b.vac, .5 * a.vac);
        // Bound absolute errors too, so a bad coarse grid cannot mask a regression.
        EXPECT_LT(b.H, 3e-6);
        EXPECT_LT(b.M, 4e-7);
        EXPECT_LT(b.euler, 1e-8);
        EXPECT_LT(b.div, 2e-8);
        EXPECT_LT(b.ampere, 2.5e-8);
        EXPECT_LT(b.vac, 2e-10);
    }
}

TEST(RotatingGRMHD, BocquetPol2) {
    // Bocquet et al. Table 1, second Pol2 row. Convert K and magnetic
    // units as specified in the documentation. Fit only B_c at 256/10.
    MagneticStar const star(0, .27870201, poly, std::expm1(.483) / 200, 256, 10);
    auto const &q = star.equilibrium();
    EXPECT_EQ(q.angularMomentum, 0);
    EXPECT_EQ(star.sample({3, 0, 4}).electric, V{});
    EXPECT_EQ(star.sample({13, 0, 4}).electric, V{});
    EXPECT_NEAR(q.centralField, .00872996, 3e-6);
    EXPECT_NEAR(q.polarField, .00143190, 1.5e-5);
    EXPECT_NEAR(q.mass, 1.64956, .002);
    EXPECT_NEAR(q.baryonMass, 1.80716, .002);
    EXPECT_NEAR(q.circumferentialRadius, 7.69874, .01);
    EXPECT_NEAR(q.moment, .199845, .003);
    EXPECT_LT(q.pole / q.equator, .96);
}

TEST(RotatingGRMHD, RapidPol2) {
    // Bocquet et al. Table 2, third Pol2 row. The current is interpolated
    // from the central fields of two trial models at f=0.30 and 0.36.
    MagneticStar const star(.036961366, .30507, poly, std::expm1(.400) / 200, 256, 10);
    auto const &q = star.equilibrium();
    EXPECT_LE(q.residual, 2e-11);
    EXPECT_NEAR(q.centralField, .00967686, 5e-5);
    EXPECT_NEAR(q.polarField, .00260975, 6e-5);
    EXPECT_NEAR(q.moment, .397691, .007);
    EXPECT_NEAR(q.mass, 1.94920, .01);
    EXPECT_NEAR(q.baryonMass, 2.13065, .012);
    EXPECT_NEAR(q.angularMomentum / (q.mass * q.mass), .589, .005);
    EXPECT_NEAR(q.circumferentialRadius, 10.28605, .08);
    EXPECT_LT(q.pole / q.equator, .65);
}

TEST(RotatingGRMHD, SurfaceAndCharge) {
    MagneticStar const star(spin, current, poly, 256, 10);
    MagneticStar const reversed(-spin, current, poly, 256, 10);
    auto const &q = star.equilibrium();
    auto const &reverse = reversed.equilibrium();
    EXPECT_NEAR(q.mass, reverse.mass, 1e-12);
    EXPECT_NEAR(q.angularMomentum, -reverse.angularMomentum, 1e-12);
    EXPECT_NEAR(q.moment, reverse.moment, 1e-12);
    auto const inside = star.sample({q.equator * (1 - 1e-7), 0, 0});
    auto const outside = star.sample({q.equator * (1 + 1e-7), 0, 0});
    EXPECT_GT(inside.rho, 0);
    EXPECT_EQ(outside.rho, 0);
    EXPECT_NEAR(inside.at, outside.at, 1e-7);
    EXPECT_NEAR(inside.magnetic[2], outside.magnetic[2], 1e-9);
    EXPECT_NEAR(inside.electric[0], -reversed.sample({q.equator * (1 - 1e-7), 0, 0}).electric[0],
        1e-13);
    // A noncollocation latitude with nonzero normal and tangential B.
    auto point = [&](double r) { return star.sample({.6 * r, 0, .8 * r}); };
    double lo = 0, hi = 1.1 * q.equator;
    for (int i = 0; i < 40; ++i) {
        double const r = .5 * (lo + hi);
        (point(r).rho > 0 ? lo : hi) = r;
    }
    auto const a = point(lo - 1e-6), b = point(hi + 1e-6);
    EXPECT_GT(a.rho, 0);
    EXPECT_EQ(b.rho, 0);
    EXPECT_GT(.6 * a.magnetic[0] + .8 * a.magnetic[2], 1e-5);
    EXPECT_NEAR(a.at, b.at, 1e-7);
    for (int k : {0, 2}) {
        EXPECT_NEAR(a.magnetic[k], b.magnetic[k], 1e-9);
    }
    // Surface integral of E^i sqrt(gamma) on an exterior coordinate sphere.
    double flux = 0;
    constexpr int intervals = 32;
    constexpr double r = 40;
    for (int i = 0; i <= intervals; ++i) {
        double const z = double(i) / intervals, s = std::sqrt(1 - z * z);
        auto const a = star.sample({r * s, 0, r * z});
        int const weight = (i == 0 || i == intervals) ? 1 : (i % 2 ? 4 : 2);
        flux += weight * volume(a) * (s * a.electric[0] + z * a.electric[2]);
    }
    EXPECT_NEAR(flux * r * r / (3 * intervals), 0, 1e-5);
}

} // namespace
