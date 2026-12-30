#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <stdexcept>

#include <gtest/gtest.h>

#include "rotating_star.hpp"
#include "valencia_coupled.hpp"

namespace {

using Position = std::array<double, 3>;
using tov::RotatingStar;
constexpr valencia::Eos poly{tov::gamma}, bsk{1.75, true};

TEST(RotatingStar, SphericalLimit) {
    for (auto const eos : {poly, bsk}) {
        tov::Profile const exact(eos);
        RotatingStar const star(0, eos, 384, 4);
        auto const &q = star.equilibrium();
        EXPECT_GT(q.iterations, 0);
        EXPECT_LE(q.residual, 2e-11);
        EXPECT_NEAR(q.mass, exact.mass(), 0.001);
        EXPECT_NEAR(q.circumferentialRadius, exact.arealRadius(), 0.005);
        EXPECT_NEAR(q.equator, exact.radius(), 0.005);
        EXPECT_NEAR(q.equator, q.pole, 1e-10);
        EXPECT_EQ(q.angularMomentum, 0);
        for (auto const x : {Position{}, Position{1, 2, -3}, Position{10, -5, 7}}) {
            auto const a = exact.sample(x);
            auto const u = star.sample(x);
            EXPECT_NEAR(u.rho, a.rho, 5e-7);
            EXPECT_NEAR(u.pressure, a.pressure, 2e-7);
            EXPECT_EQ(u.velocity, Position{});
            for (std::size_t i = 0; i < u.geometry.size(); ++i) {
                EXPECT_NEAR(u.geometry[i], a.geometry[i], 1e-4) << i;
            }
        }
    }
}

// Komar surface fluxes evaluated from Cartesian FO-CCZ4 fields on
// a vacuum sphere, independently of the matter volume quadrature.
// See Gourgoulhon, arXiv:1003.5015, Secs. 4.1 and 4.4.
void checkExterior(RotatingStar const &star) {
    using namespace fo_ccz4;
    constexpr double r = 15;
    constexpr int intervals = 64;
    double mass = 0, spin = 0;
    for (int i = 0; i <= intervals; ++i) {
        double const mu = double(i) / intervals;
        double const sine = std::sqrt(1 - mu * mu);
        auto const a = star.sample({r * sine, 0, r * mu});
        ASSERT_EQ(a.rho, 0);
        auto const &g = a.geometry;
        double const scale = std::exp(-2 * g[logPhi]);
        double const azimuth = std::sqrt(scale * g[metric(1, 1)]);
        double const kry = scale * (sine * g[at(0, 1)] + mu * g[at(1, 2)]);
        double const lapseR = std::exp(g[logAlpha]) * (sine * g[A] + mu * g[A + 2]);
        double const w = i == 0 || i == intervals ? 1 : (i % 2 ? 4 : 2);
        double const area = w * r * r * azimuth / (3 * intervals);
        mass += area * (lapseR - g[beta + 1] * kry);
        spin += 0.5 * area * r * sine * kry;
    }
    EXPECT_NEAR(mass, star.equilibrium().mass, .001);
    EXPECT_NEAR(spin, star.equilibrium().angularMomentum, .001);
    // beta^y = -omega x on the equator, with omega ~ 2J/r^3.
    for (double const x : {2000., 10000., 1e7}) {
        auto const g = star.sample({x, 0, 0}).geometry;
        EXPECT_NEAR(-0.5 * x * x * g[beta + 1] / spin, 1., .015);
    }
}

TEST(RotatingStar, PublishedUniformSequence) {
    // Spin and coordinate radii from Stergioulas, Apostolatos & Font
    // (2004), Table 1. Cross-check M and circumferential Re against
    // Iosif, Table 2, at the same nominal axis ratios. See the BU2
    // spin rounding and coordinate-radius comparison in the docs.
    struct Model {
        double omega, mass, Re, re, ratio, reTolerance;
    };
    for (auto const model : {Model{.01509, 1.46626, 10.1049, 8.58, .9, .025},
             Model{.02084, 1.54353, 10.7760, 9.13, .8, .012},
             Model{.02452, 1.62754, 11.6926, 9.95, .7, .012}}) {
        SCOPED_TRACE(model.omega);
        RotatingStar const star(model.omega);
        auto const &q = star.equilibrium();
        EXPECT_NEAR(q.mass, model.mass, .0006);
        EXPECT_NEAR(q.circumferentialRadius, model.Re, .005);
        EXPECT_NEAR(q.equator, model.re, model.reTolerance);
        EXPECT_NEAR(q.pole / q.equator, model.ratio, .001);
        EXPECT_GT(q.angularMomentum, 0);
        checkExterior(star);
        EXPECT_GT(star.sample({.99 * q.equator, 0, 0}).rho, 0);
        EXPECT_EQ(star.sample({0, 0, 1.01 * q.pole}).rho, 0);
        EXPECT_EQ(star.sample({100, 0, 0}).rho, 0);
    }
}

TEST(RotatingStar, NozawaN10sr) {
    // Nozawa et al. (1998), Table 2. The central energy density times
    // K is 0.4. Length and angular momentum units are sqrt(K) and K.
    double const rho = (std::sqrt(2.6) - 1) / (2 * tov::kappa);
    RotatingStar const star(.0126, poly, rho, 384, 10);
    auto const &q = star.equilibrium();
    EXPECT_NEAR(q.mass, 1.655, .006);
    EXPECT_NEAR(q.circumferentialRadius, 7.82, .01);
    EXPECT_NEAR(q.pole / q.equator, .972, .001);
    EXPECT_NEAR(q.angularMomentum, .4245, .004);
    checkExterior(star);
}

TEST(RotatingStar, ColdFluidAndDragging) {
    constexpr double omega = -.015;
    RotatingStar const star(omega, bsk);
    auto const &q = star.equilibrium();
    EXPECT_LT(q.angularMomentum, 0);
    checkExterior(star);
    EXPECT_GT(q.equator, q.pole);
    EXPECT_NEAR(star.sample({}).rho, valencia::bsk24CentralDensity, 1e-16);
    for (double const x : {1., 3., 5.}) {
        auto const a = star.sample({x, 0, 0});
        auto const &g = a.geometry;
        double const w = -g[fo_ccz4::beta + 1] / x;
        EXPECT_GT(w / omega, 0);
        EXPECT_LT(w / omega, 1);
        EXPECT_NEAR(std::exp(g[fo_ccz4::logAlpha]) * a.velocity[1] / x + w, omega, 1e-15);
        auto const cold = valencia::cold(a.rho);
        EXPECT_EQ(a.pressure, cold.pressure);
        EXPECT_EQ(a.energy, a.rho * (1 + cold.epsilon));
        auto const u = valencia::fromPrimitive(g, {a.rho, a.velocity, a.pressure}, bsk);
        valencia::Point const gas(g, u, bsk);
        EXPECT_NEAR(gas.primitive.rho, a.rho, 1e-13);
    }
    EXPECT_NE(star.sample({12, 0, 0}).geometry[fo_ccz4::at(0, 1)], 0);
    auto const axis = star.sample({0, 0, 3});
    EXPECT_EQ(axis.velocity, Position{});
    EXPECT_NEAR(axis.geometry[fo_ccz4::metric(0, 0)], 1, 1.e-14);
    EXPECT_NEAR(axis.geometry[fo_ccz4::B(0, 1)], -axis.geometry[fo_ccz4::B(1, 0)], 1.e-16);
    EXPECT_THROW(star.sample({0, NAN, 0}), std::invalid_argument);
}

struct Errors {
    double h{}, m{}, euler{};
};

Errors errors(RotatingStar const &star, double h, valencia::Eos eos = poly) {
    auto state = [&](Position const &x) {
        auto const a = star.sample(x);
        return valencia::State{a.geometry, valencia::fromPrimitive(a.geometry,
            {a.rho, a.velocity, a.pressure}, eos)};
    };
    Errors err;
    for (auto const &x : {Position{1.2, -2.8, .7}, Position{5, 4, 1}, Position{-10, 3, 4}}) {
        auto const u = state(x);
        auto const &g = u.geometry;
        valencia::Point const gas(g, u.fluid, eos);
        fo_ccz4::Gradient dg{};
        valencia::Conserved div{};
        for (int k = 0; k < 3; ++k) {
            auto shifted = x;
            shifted[k] += h;
            auto const p = state(shifted);
            shifted[k] -= 2 * h;
            auto const m = state(shifted);
            for (std::size_t i = 0; i < g.size(); ++i) {
                dg[k][i] = (p.geometry[i] - m.geometry[i]) / (2 * h);
            }
            auto flux = [&](valencia::State const &q) {
                valencia::Point const v(q.geometry, q.fluid, eos);
                return v.flux(q.geometry, q.fluid, k);
            };
            auto const fp = flux(p), fm = flux(m);
            for (std::size_t i = 0; i < div.size(); ++i) {
                div[i] += (fp[i] - fm[i]) / (2 * h);
            }
        }
        // Stationarity requires L_beta gamma = 2 alpha K. Test this
        // with coordinate derivatives before any balanced update.
        using namespace fo_ccz4;
        for (int i = 0; i < 3; ++i) {
            for (int j = i; j < 3; ++j) {
                int const ij = metric(i, j);
                double lie = 0;
                for (int k = 0; k < 3; ++k) {
                    lie += g[beta + k] * (dg[k][ij] - 2 * g[ij] * dg[k][logPhi])
                        + g[metric(k, j)] * dg[i][beta + k] + g[metric(i, k)] * dg[j][beta + k];
                }
                EXPECT_NEAR(lie, 2 * gas.lapse * (g[at(i, j)] + g[ij] * g[K] / 3), .001 * h * h);
            }
        }
        auto const c = valencia::constraints(g, dg, gas);
        err.h = std::max(err.h, std::abs(c.hamiltonian));
        for (double const v : c.momentum) {
            err.m = std::max(err.m, std::abs(v));
        }
        auto const src = valencia::sources(g, gas);
        for (std::size_t i = 0; i < div.size(); ++i) {
            err.euler = std::max(err.euler, std::abs(div[i] - src[i]));
        }
    }
    return err;
}

TEST(RotatingStar, ConstraintsAndStationaryEuler) {
    auto const coarse = errors(RotatingStar(.02084, poly, 96, 5), .08);
    auto const fine = errors(RotatingStar(.02084, poly, 384, 12), .02);
    EXPECT_LT(fine.h, 2e-5);
    EXPECT_LT(fine.m, 3e-6);
    EXPECT_LT(fine.euler, 1e-8);
    EXPECT_LT(fine.h, .3 * coarse.h);
    EXPECT_LT(fine.m, .3 * coarse.m);
    EXPECT_LT(fine.euler, .3 * coarse.euler);
}

TEST(RotatingStar, ColdConstraintsAndStationaryEuler) {
    // The crust is less smooth than the polytrope. Check both the
    // absolute defect and the reduction over two radial refinements.
    auto const coarse = errors(RotatingStar(.02084, bsk, 96, 5), .08, bsk);
    auto const fine = errors(RotatingStar(.02084, bsk, 384, 12), .02, bsk);
    EXPECT_LT(fine.h, 3e-4);
    EXPECT_LT(fine.m, 3e-5);
    EXPECT_LT(fine.euler, 1e-8);
    EXPECT_LT(fine.h, .3 * coarse.h);
    EXPECT_LT(fine.m, .3 * coarse.m);
    EXPECT_LT(fine.euler, .3 * coarse.euler);
}

TEST(RotatingStar, UnphysicalConfigurations) {
    EXPECT_THROW(RotatingStar(NAN), std::invalid_argument);
    EXPECT_THROW(RotatingStar(.01, poly, 4, 6), std::invalid_argument);
    EXPECT_THROW(RotatingStar(.01, poly, 160, 0), std::invalid_argument);
    EXPECT_THROW(RotatingStar(.05, poly, 96, 5), std::domain_error);
}

} // namespace
