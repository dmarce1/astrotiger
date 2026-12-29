#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <initializer_list>
#include <numbers>
#include <stdexcept>

#include <gtest/gtest.h>

#include "grmhd_coupled.hpp"
#include "tov.hpp"

namespace {

using Position = std::array<double, 3>;

TEST(Tov, CanonicalPolytrope) {
    tov::Profile const star;
    // Einstein Toolkit TOVSolver N=1 model, G=c=M_sun=1.
    EXPECT_NEAR(star.mass(), 1.400, 0.001);
    EXPECT_NEAR(star.arealRadius(), 9.586, 0.003);
    EXPECT_NEAR(star.radius(), 8.126, 0.004);
    auto const center = star.sample({});
    EXPECT_NEAR(center.rho, tov::centralDensity, 1e-17);
    EXPECT_NEAR(center.pressure, 1.6384e-4, 1e-17);
    EXPECT_THROW(star.sample({NAN, 0, 0}), std::invalid_argument);
    for (int i = 0; i < 3; ++i) {
        EXPECT_EQ(center.geometry[fo_ccz4::A + i], 0);
        EXPECT_EQ(center.geometry[fo_ccz4::P + i], 0);
    }
    double const alpha = std::sqrt(1 - 2 * star.mass() / star.arealRadius());
    double previous = center.rho;
    for (int i = 1; i <= 100; ++i) {
        double const r = star.radius() * (i / 100.);
        auto const sample = star.sample({r, 0, 0});
        EXPECT_LT(sample.rho, previous);
        previous = sample.rho;
        EXPECT_NEAR(sample.pressure, 100 * sample.rho * sample.rho, 2e-18);
        EXPECT_NEAR(std::exp(sample.geometry[fo_ccz4::logAlpha])
                * (1 + 2 * tov::kappa * sample.rho), alpha, 5e-15);
    }
}

TEST(Tov, SmoothSchwarzschildMatch) {
    tov::Profile const star;
    double const r = star.radius();
    auto const inner = star.sample({std::nextafter(r, 0.), 0, 0});
    auto const surface = star.sample({r, 0, 0});
    EXPECT_EQ(surface.rho, 0);
    EXPECT_EQ(surface.pressure, 0);
    for (std::size_t i = 0; i < inner.geometry.size(); ++i) {
        EXPECT_NEAR(inner.geometry[i], surface.geometry[i], 3e-13) << i;
    }
    EXPECT_NEAR(r * std::exp(-surface.geometry[fo_ccz4::logPhi]), star.arealRadius(), 1e-13);
    auto const outer = star.sample({2 * r, 0, 0});
    double const z = star.mass() / (4 * r);
    EXPECT_NEAR(std::exp(outer.geometry[fo_ccz4::logAlpha]), (1 - z) / (1 + z), 2e-15);
    EXPECT_NEAR(std::exp(outer.geometry[fo_ccz4::logPhi]), 1 / ((1 + z) * (1 + z)), 2e-15);
}

TEST(Tov, HydrostaticBalanceAndEinsteinConstraints) {
    tov::Profile const star;
    for (auto const &x : {Position{}, Position{1.2, -2.8, 0.7}, Position{5, 4, 1},
             Position{-10, 3, 4}}) {
        auto const u = star.sample(x);
        double const energy = u.rho + u.pressure;
        fo_ccz4::Gradient gradient{};
        Position fluxDivergence{};
        constexpr double h = 1.e-3;
        for (int k = 0; k < 3; ++k) {
            auto shifted = x;
            shifted[k] += h;
            auto const plus = star.sample(shifted);
            shifted[k] -= 2 * h;
            auto const minus = star.sample(shifted);
            for (std::size_t i = 0; i < u.geometry.size(); ++i) {
                gradient[k][i] = (plus.geometry[i] - minus.geometry[i]) / (2 * h);
            }
            // The only nonzero matter flux is the diagonal pressure term.
            auto pressureFlux = [](tov::Sample const &s) {
                auto const &g = s.geometry;
                return s.pressure * std::exp(g[fo_ccz4::logAlpha] - 3 * g[fo_ccz4::logPhi]);
            };
            fluxDivergence[k] = (pressureFlux(plus) - pressureFlux(minus)) / (2 * h);
            EXPECT_NEAR(gradient[k][fo_ccz4::logAlpha], u.geometry[fo_ccz4::A + k], 1e-8);
            EXPECT_NEAR(gradient[k][fo_ccz4::logPhi], u.geometry[fo_ccz4::P + k], 1e-8);
            EXPECT_NEAR((plus.pressure - minus.pressure) / (2 * h),
                -(energy + u.pressure) * u.geometry[fo_ccz4::A + k], 1e-10);
        }
        auto const residual = fo_ccz4::constraints(u.geometry, gradient);
        EXPECT_NEAR(residual.hamiltonian, 16 * std::numbers::pi * energy, 3e-7);
        for (double m : residual.momentum) {
            EXPECT_NEAR(m, 0, 1e-14);
        }

        // On the static solution the fluid sources must balance the
        // pressure gradient and the matter terms must cancel the vacuum RHS.
        auto const &g = u.geometry;
        valencia::State const hd{g, valencia::fromPrimitive(g, {u.rho, {}, u.pressure}, tov::gamma)};
        std::array<valencia::Conserved, 3> flux;
        auto const rate = valencia::Coupled::rhs<3>(hd, gradient, {.gamma = tov::gamma}, flux);
        for (int i = 0; i < 3; ++i) {
            EXPECT_NEAR(rate.fluid[i], fluxDivergence[i], 1e-10);
        }
        for (double value : rate.geometry) {
            EXPECT_NEAR(value, 0., 3e-7);
        }
    }
}

TEST(Tov, PoloidalSeedMatchesPressureConfinedCurl) {
    for (auto const eos : {valencia::Eos{tov::gamma}, valencia::Eos{1.75, true}}) {
        tov::Profile const star(eos);
        tov::PoloidalSeed const seed(star);
        auto const core = star.sample({});
        double const phi = std::exp(core.geometry[fo_ccz4::logPhi]);
        auto const center = seed.field({}, core);
        EXPECT_EQ(center[0], 0.);
        EXPECT_EQ(center[1], 0.);
        EXPECT_NEAR(center[2] / phi, 1.e-4, 1.e-18);
        Position const edge{0.97 * star.radius(), 0, 0};
        auto const outer = star.sample(edge);
        ASSERT_LT(outer.pressure, 0.04 * core.pressure);
        EXPECT_EQ(seed.field(edge, outer), Position{});

        // Locate the taper in each stellar model along an off-axis ray.
        auto atPressure = [&](double fraction) {
            auto point = [](double r) { return Position{2 * r / 3, -2 * r / 3, r / 3}; };
            double low = 0, high = star.radius();
            for (int i = 0; i < 52; ++i) {
                double const mid = (low + high) / 2;
                if (star.sample(point(mid)).pressure > fraction * core.pressure) {
                    low = mid;
                } else {
                    high = mid;
                }
            }
            return point((low + high) / 2);
        };

        // Differentiate the potential independently of the hydrostatic gradient.
        auto potential = [&](Position const &x) {
            double const q = std::max(0., star.sample(x).pressure / core.pressure - 0.04);
            double const t = q / 0.04;
            // Equivalent ratio of smooth bumps, independent of the stable
            // logistic form and analytic derivative used in the initializer.
            auto bump = [](double u) { return u > 0 ? std::exp(-1 / u) : 0.; };
            double const w = bump(t) / (bump(t) + bump(1 - t));
            double const f = 0.5e-4 * std::pow(q / (0.96 * phi), 2) * w;
            return Position{-x[1] * f, x[0] * f, 0};
        };
        for (auto const &x : {Position{1.2, -1.8, 0.7}, Position{-1.1, 0.5, -1.9},
                 atPressure(0.04), atPressure(0.05), atPressure(0.06), atPressure(0.07),
                 atPressure(0.08)}) {
            constexpr double h = 1.e-5;
            std::array<Position, 3> gradient{};
            for (int i = 0; i < 3; ++i) {
                auto offset = x;
                offset[i] += h;
                auto const plus = potential(offset);
                offset[i] -= 2 * h;
                auto const minus = potential(offset);
                for (int j = 0; j < 3; ++j) {
                    gradient[i][j] = (plus[j] - minus[j]) / (2 * h);
                }
            }
            auto const s = star.sample(x);
            auto const b = seed.field(x, s);
            double const sqrtDet = std::exp(-3 * s.geometry[fo_ccz4::logPhi]);
            for (int i = 0; i < 3; ++i) {
                int const j = (i + 1) % 3, k = (i + 2) % 3;
                EXPECT_NEAR(sqrtDet * b[i], gradient[j][k] - gradient[k][j], 1.e-11);
            }
        }

        // At both joins compare the one-sided spatial derivatives of B.
        // The old quadratic cutoff had a nonzero interior slope at 4%.
        for (double const fraction : {0.04, 0.08}) {
            auto const x = atPressure(fraction);
            auto shifted = [&](double dx) {
                auto y = x;
                y[0] += dx;
                return seed.field(y, star.sample(y));
            };
            constexpr double h = 1.e-5;
            auto const left = shifted(-h), middle = shifted(0), right = shifted(h);
            for (int i = 0; i < 3; ++i) {
                EXPECT_NEAR((middle[i] - left[i]) / h, (right[i] - middle[i]) / h, 1.e-9);
                if (fraction == 0.04) {
                    EXPECT_NEAR(left[i], 0., 1.e-18);
                    EXPECT_NEAR(right[i], 0., 1.e-18);
                }
            }
        }
    }
}

TEST(Tov, MagneticStressPerturbsGeometry) {
    auto const u = tov::Profile{}.sample({});
    auto const &g = u.geometry;
    // Hold geometry and gas fixed to isolate the contribution of the field.
    // B^z = phi B^hat{z} and E_EM = S_EM = B^2 / 2 at rest.
    auto rhs = [&](double bz) {
        grmhd::Primitive const v{u.rho, {}, u.pressure,
            {0, 0, bz * std::exp(g[fo_ccz4::logPhi])}, 0};
        grmhd::State const state{g, grmhd::fromPrimitive(g, v, tov::gamma)};
        std::array<grmhd::Conserved, 3> flux;
        return grmhd::Coupled::rhs<3>(state, {}, {.gamma = tov::gamma}, flux).geometry;
    };
    constexpr double b = 1.e-4;
    auto const plain = rhs(0), field = rhs(b);
    double const change = -4 * std::numbers::pi * std::exp(g[fo_ccz4::logAlpha]) * b * b;
    EXPECT_NEAR(field[fo_ccz4::K] - plain[fo_ccz4::K], change, 1e-15);
    EXPECT_NEAR(field[fo_ccz4::theta] - plain[fo_ccz4::theta], change, 1e-15);
    EXPECT_NEAR(field[fo_ccz4::at(2, 2)] - field[fo_ccz4::at(0, 0)], -2 * change, 1e-15);
}

} // namespace
