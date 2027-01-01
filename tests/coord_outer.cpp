#include <algorithm>
#include <cmath>
#include <limits>
#include <numbers>
#include <stdexcept>

#include <gtest/gtest.h>

#include "coord/geometry.hpp"
#include "coord/outer.hpp"
#include "dg/dg_matrices.hpp"

namespace {

using coord::outer::FiniteShell;
using coord::outer::OutgoingLayer;
using coord::outer::Vacuum;
using Rule = dg_detail::Rule<20, Quadrature::gaussLegendre>;
constexpr double eps = std::numeric_limits<double>::epsilon();

TEST(CoordOuter, FiniteGrading) {
    FiniteShell const shell(2, 32);
    FiniteShell const extended(2, 512);
    EXPECT_EQ(shell.sample(0).radius, 2);
    EXPECT_EQ(shell.sample(1).radius, 32);
    double const ratio = std::exp2(0.25);
    double previous = 2;
    for (int i = 1; i <= 16; ++i) {
        auto const p = shell.sample(i / 16.);
        EXPECT_NEAR(p.radius / previous, ratio, 8 * eps);
        EXPECT_NEAR(p.drDxi / p.radius, 4 * std::numbers::ln2, 8 * eps);
        // Extending at fixed logarithmic resolution keeps every old face.
        EXPECT_NEAR(extended.sample(i / 32.).radius, p.radius, 8 * eps * p.radius);
        previous = p.radius;
    }

    // Volume per solid angle and travel time for a constant physical speed.
    double volume = 0, time = 0;
    for (unsigned j = 0; j < Rule::nodes.size(); ++j) {
        auto const p = shell.sample(0.5 * (1 + double(Rule::nodes[j])));
        double const dr = 0.5 * double(Rule::weights[j]) * p.drDxi;
        volume += p.radius * p.radius * dr;
        time += dr / 3;
    }
    EXPECT_NEAR(volume, 10920, 64 * eps * 10920);
    EXPECT_NEAR(time, 10, 32 * eps * 10);
}

TEST(CoordOuter, FiniteInterfaces) {
    using Root = coord::Root<3>;
    FiniteShell const shell(2, 35);
    for (int wedge = 1; wedge <= 6; ++wedge) {
        auto inside = Root::ball(wedge, 0.5, 2);
        double lo = 2;
        for (int i = 1; i <= 8; ++i) {
            double const hi = shell.sample(i / 8.).radius;
            auto const outside = Root::shell(6 * i + wedge, lo, hi, wedge);
            for (double u : {-1., 0., 0.25, 1.}) {
                for (double v : {-1., -0.75, 0., 1.}) {
                    auto const a = coord::facePoint(inside, {}, 1, {u, v});
                    auto const b = coord::facePoint(outside, {}, 0, {u, v});
                    double const area = lo * lo / std::pow(1 + u * u + v * v, 1.5);
                    EXPECT_NEAR(a.measure(), area, 32 * eps * area);
                    for (int k = 0; k < 3; ++k) {
                        EXPECT_NEAR(a.x[k], b.x[k], 16 * eps * lo);
                        EXPECT_NEAR(a.area[k], -b.area[k], 32 * eps * area);
                        EXPECT_NEAR(a.area[k], area * a.x[k] / lo, 32 * eps * area);
                    }
                }
            }
            inside = outside;
            lo = hi;
        }
    }
}

TEST(CoordOuter, VacuumLimits) {
    Vacuum const exterior(2, 1.5);
    for (double s : {0., 0x1p-50, 0.125, 0.5, 1.}) {
        auto const monopole = exterior.mode(0, -0.5, s);
        EXPECT_EQ(monopole.potential, -s / 2);
        EXPECT_EQ(monopole.radialDerivative, s * s / 4);
        EXPECT_EQ(monopole.fluxPerSolidAngle, 1);
        auto const quadrupole = exterior.mode(2, -1. / 32, s);
        EXPECT_EQ(quadrupole.potential, -s * s * s / 32);
        EXPECT_EQ(quadrupole.radialDerivative, 3 * s * s * s * s / 64);
        EXPECT_EQ(quadrupole.fluxPerSolidAngle, 3 * s * s / 16);
    }
    // A general coefficient at a different radius, with opposite potential sign.
    auto const mode = Vacuum(5, 0).mode(3, 2.5, 1);
    EXPECT_EQ(mode.potential, 2.5);
    EXPECT_EQ(mode.radialDerivative, -2);
    EXPECT_EQ(mode.fluxPerSolidAngle, -50);
}

TEST(CoordOuter, CompactRadialEquation) {
    Vacuum const exterior(2, 1);
    for (unsigned ell = 0; ell <= 3; ++ell) {
        for (int n : {16, 32, 64, 128}) {
            double const h = 1. / n;
            auto const phi = [&](double s) { return exterior.mode(ell, 1, s).potential; };
            double worst = 0;
            for (int i = 1; i < n; ++i) {
                double const s = i * h;
                double const d2 = (phi(s + h) - 2 * phi(s) + phi(s - h)) / (h * h);
                double const residual = s * s * d2 - ell * (ell + 1) * phi(s);
                ASSERT_TRUE(std::isfinite(residual));
                worst = std::max(worst, std::abs(residual));
            }
            // The centered stencil is exact through cubic. For s^4 its error is 2 h^2.
            double const expected = ell == 3 ? 2 * h * h * (1 - h) * (1 - h) : 0.;
            EXPECT_NEAR(worst, expected, 16 * eps / (h * h));
        }
    }
}

// Unit spherical mass of radius 1 centered at (1/2,0,0). mu is x/r.
struct Direct {
    double potential;
    double radialDerivative;
};

Direct direct(double r, double mu) {
    double const d2 = r * r - r * mu + 0.25;
    double const d = std::sqrt(d2);
    return {-1 / d, (r - 0.5 * mu) / (d * d2)};
}

TEST(CoordOuter, MatchIndependentInteriorTraces) {
    Vacuum const exterior(2, 1.5);
    // Project the physical potential and -g.n separately on unnormalized P_ell.
    for (unsigned ell = 0; ell <= 6; ++ell) {
        double potential = 0, normal = 0;
        for (unsigned j = 0; j < Rule::nodes.size(); ++j) {
            double const mu = double(Rule::nodes[j]);
            auto const f = direct(2, mu);
            double const w = (ell + 0.5) * double(Rule::weights[j] * dg_detail::legendre(ell, mu));
            potential += w * f.potential;
            normal += w * f.radialDerivative;
        }
        auto const trace = exterior.mode(ell, potential, 1);
        EXPECT_NEAR(trace.potential, -0.5 * std::pow(0.25, ell), 32 * eps);
        EXPECT_NEAR(trace.radialDerivative, normal, 64 * eps);
        EXPECT_NEAR(trace.fluxPerSolidAngle, 4 * normal, 256 * eps);
    }
}

TEST(CoordOuter, GradientFluxThroughMatchingSphere) {
    // Integrate the Cartesian gradient of -1/|x-d| with the actual interior area vectors.
    double flux = 0;
    for (int wedge = 1; wedge <= 6; ++wedge) {
        auto const root = coord::Root<3>::ball(wedge, 0.5, 2);
        for (unsigned i = 0; i < Rule::nodes.size(); ++i) {
            for (unsigned j = 0; j < Rule::nodes.size(); ++j) {
                auto const face =
                    coord::facePoint(root, {}, 1, {double(Rule::nodes[i]), double(Rule::nodes[j])});
                auto dx = face.x;
                dx[0] -= 0.5;
                double dot = 0, d2 = 0;
                for (int k = 0; k < 3; ++k) {
                    dot += dx[k] * face.area[k];
                    d2 += dx[k] * dx[k];
                }
                flux += double(Rule::weights[i] * Rule::weights[j]) * dot / (d2 * std::sqrt(d2));
            }
        }
    }
    double const sphere = 4 * std::numbers::pi;
    EXPECT_NEAR(flux, sphere, 512 * eps * sphere);
    auto const atInfinity = Vacuum(2, 1.5).mode(0, -0.5, 0);
    EXPECT_NEAR(flux / sphere, atInfinity.fluxPerSolidAngle, 512 * eps);
}

TEST(CoordOuter, AngularTruncation) {
    Vacuum const exterior(2, 1.5);
    for (double r : {2., 4., 8.}) {
        double const z = 0.5 / r;
        for (unsigned degree : {2u, 6u, 12u, 24u}) {
            // |P_ell| <= 1 gives sharp tail bounds in the direction of the offset.
            double const tail = std::pow(z, degree + 1) / ((1 - z) * r);
            double const normalTail = tail * (degree + 2 + z / (1 - z)) / r;
            for (int j = -8; j <= 8; ++j) {
                double const mu = j / 8.;
                double potential = 0, normal = 0;
                double coefficient = -0.5;
                for (unsigned ell = 0; ell <= degree; ++ell) {
                    auto const field = exterior.mode(ell, coefficient, 2 / r);
                    double const p = double(dg_detail::legendre(ell, mu));
                    potential += p * field.potential;
                    normal += p * field.radialDerivative;
                    coefficient *= 0.25;
                }
                auto const f = direct(r, mu);
                EXPECT_LE(std::abs(potential - f.potential), tail + 32 * eps / r);
                EXPECT_LE(std::abs(normal - f.radialDerivative), normalTail + 64 * eps / (r * r));
                if (mu == 1) {
                    EXPECT_NEAR(potential - f.potential, tail, 32 * eps / r);
                    EXPECT_NEAR(f.radialDerivative - normal, normalTail, 64 * eps / (r * r));
                }
            }
        }
    }
}

TEST(CoordOuter, OutgoingCharacteristics) {
    OutgoingLayer const layer(2, 3, 2);
    EXPECT_EQ(layer.sample(0).heightSlope, 0);
    for (double r : {2., 3., 5., 9., 17., 65.}) {
        double const xi = (r - 2) / (r + 1);
        double const drDxi = (r + 1) * (r + 1) / 3;
        auto const p = layer.sample(xi);
        EXPECT_NEAR(r * p.inverseRadius, 1, 16 * eps);
        EXPECT_NEAR(p.physicalTimeSpeed * drDxi, 2, 32 * eps);
        EXPECT_NEAR(p.heightSlope, (1 - 3 / drDxi) / 2, 4 * eps);
        EXPECT_NEAR(p.retardedTimeSpeed, 2. / 3, eps);
        double const height = (r - 2) * (r - 2) / (2 * (r + 1));
        EXPECT_NEAR(p.delay + height, (r - 2) / 2, 4 * eps * r);
    }
    auto const nearEnd = layer.sample(std::nextafter(1., 0.));
    EXPECT_GT(nearEnd.inverseRadius, 0);
    EXPECT_GT(nearEnd.physicalTimeSpeed, 0);
    auto const end = layer.sample(1);
    EXPECT_EQ(end.inverseRadius, 0);
    EXPECT_EQ(end.heightSlope, 0.5);
    EXPECT_EQ(end.physicalTimeSpeed, 0);
    EXPECT_EQ(end.retardedTimeSpeed, 2. / 3);
    EXPECT_EQ(end.delay, 1.5);
}

TEST(CoordOuter, RegularLuminosity) {
    // At R = 2 emit q = r^2 E = (1-u^2)^2 for |u| < 1, centered at t = 1.
    OutgoingLayer const layer(2, 3, 2);
    constexpr double halfWidth = 0.25;
    for (double xi : {0., 0.25, 0.75, 1.}) {
        auto const ray = layer.sample(xi);
        double const peak = 1 + 1.5 * xi;
        auto const q = [&](double tau) {
            double const u = (tau - ray.delay - 1) / halfWidth;
            double const shape = std::max(0., 1 - u * u);
            return shape * shape;
        };
        EXPECT_EQ(q(peak), 1);
        EXPECT_EQ(q(peak - halfWidth), 0);
        EXPECT_EQ(q(peak + halfWidth), 0);
        double energy = 0;
        for (unsigned j = 0; j < Rule::nodes.size(); ++j) {
            double const tau = peak + halfWidth * double(Rule::nodes[j]);
            energy += halfWidth * double(Rule::weights[j]) * 8 * std::numbers::pi * q(tau);
        }
        EXPECT_NEAR(energy, 32 * std::numbers::pi / 15, 128 * eps);
    }
}

TEST(CoordOuter, InvalidConfiguration) {
    double const nan = std::numeric_limits<double>::quiet_NaN();
    double const inf = std::numeric_limits<double>::infinity();
    for (double bad : {-1., 0., nan, inf}) {
        EXPECT_THROW(FiniteShell(bad, 2), std::invalid_argument);
        EXPECT_THROW(FiniteShell(1, bad), std::invalid_argument);
        EXPECT_THROW(Vacuum(bad, 0), std::invalid_argument);
        EXPECT_THROW(OutgoingLayer(bad, 1, 1), std::invalid_argument);
        EXPECT_THROW(OutgoingLayer(2, bad, 1), std::invalid_argument);
        EXPECT_THROW(OutgoingLayer(2, 1, bad), std::invalid_argument);
    }
    EXPECT_THROW(FiniteShell(2, 1), std::invalid_argument);
    EXPECT_THROW(FiniteShell(1, 1 + eps), std::invalid_argument);
    for (double bound : {-1., 2., 3., nan, inf}) {
        EXPECT_THROW(Vacuum(2, bound), std::invalid_argument);
    }
}

#ifndef NDEBUG
TEST(CoordOuter, DebugArguments) {
    EXPECT_DEATH_IF_SUPPORTED(FiniteShell(1, 2).sample(-eps), "");
    EXPECT_DEATH_IF_SUPPORTED(Vacuum(2, 1).mode(0, -1, 1 + eps), "");
    EXPECT_DEATH_IF_SUPPORTED(OutgoingLayer(2, 1, 1).sample(1 + eps), "");
}
#endif

}    // namespace
