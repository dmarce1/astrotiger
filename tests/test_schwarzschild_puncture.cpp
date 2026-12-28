#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include <gtest/gtest.h>

#include "fo_ccz4_subcell.hpp"
#include "schwarzschild_puncture.hpp"

namespace fo_ccz4::puncture {
namespace {

TEST(Puncture, IsotropicThroatWithoutRegularization) {
    auto const u = initial({0.3, -0.4, 0});
    EXPECT_NEAR(std::exp(u[logPhi]), 0.25, 1.e-15);
    EXPECT_NEAR(std::exp(u[logAlpha]), 0.25, 1.e-15);
    EXPECT_NEAR(u[A], 1.2, 2.e-15);
    EXPECT_NEAR(u[P + 1], -1.6, 2.e-15);
    EXPECT_DOUBLE_EQ(u[A + 2], 0.);
    for (int d = 0; d < 3; ++d) {
        EXPECT_DOUBLE_EQ(u[metric(d, d)], 1.);
        EXPECT_DOUBLE_EQ(u[A + d], u[P + d]);
        EXPECT_DOUBLE_EQ(u[beta + d], 0.);
        EXPECT_DOUBLE_EQ(u[driver + d], 0.);
    }
    EXPECT_DOUBLE_EQ(u[K], 0.);
    EXPECT_DOUBLE_EQ(u[theta], 0.);
    EXPECT_THROW(initial({0, 0, 0}), std::domain_error);
}

TEST(Puncture, VacuumConstraintsAndLiveGauge) {
    auto const p = gauge();
    EXPECT_FALSE(p.harmonic);
    EXPECT_FALSE(p.frozenShift);
    EXPECT_TRUE(p.advectShift);
    EXPECT_DOUBLE_EQ(p.f, 0.75);

    // At x=1/2 the log-lapse and log-phi radial derivative is 2
    // with second derivative -6. Tangential Hessian entries are 4.
    auto u = initial({0.5, 0, 0});
    Gradient du{};
    for (int d = 0; d < 3; ++d) {
        du[d][logPhi] = du[d][logAlpha] = u[P + d];
        du[d][P + d] = du[d][A + d] = d == 0 ? -6. : 4.;
    }
    auto const c = constraints(u, du);
    EXPECT_NEAR(c.hamiltonian, 0., 2.e-14);
    for (double m : c.momentum) {
        EXPECT_NEAR(m, 0., 2.e-14);
    }
    // K_t = -D^i D_i alpha = -1/32 on the initial throat.
    auto const rate = rhs(u, du, p);
    EXPECT_NEAR(rate[K], -1. / 32, 2.e-14);
    EXPECT_NEAR(rate[at(0, 0)], -1. / 12, 2.e-14);
    EXPECT_NEAR(rate[at(1, 1)], 1. / 24, 2.e-14);
    EXPECT_NEAR(rate[logAlpha], 0., 2.e-14);
    EXPECT_NEAR(rate[beta], 0., 2.e-14);
    u[K] = 0.125;
    u[driver + 1] = 0.4;
    u[beta] = 0.05;
    u[B(0, 1)] = -0.2;
    auto const moving = rhs(u, du, p);
    EXPECT_NEAR(moving[logAlpha], 0.05 * 2 - 2 * 0.125, 2.e-14);
    EXPECT_NEAR(moving[beta + 1], 0.75 * 0.4 - 0.05 * 0.2, 2.e-14);
}

TEST(Puncture, SubcellWenoBiasAndOrder) {
    auto const linear = subcell::weno(-3., -1., 1., 3., 5., 2.);
    EXPECT_DOUBLE_EQ(linear.minus, 4.);
    EXPECT_DOUBLE_EQ(linear.plus, 4.);
    auto const left = subcell::weno(0., 0., 0., 1., 1., 1.);
    auto const right = subcell::weno(1., 1., 0., 0., 0., 1.);
    EXPECT_NEAR(left.minus, 0., 1.e-10);
    EXPECT_NEAR(right.plus, 0., 1.e-10);
    auto error = [](double h) {
        auto const d = subcell::weno(std::exp(-2 * h), std::exp(-h), 1.,
            std::exp(h), std::exp(2 * h), 1 / h);
        return std::abs(d.minus - 1) + std::abs(d.plus - 1);
    };
    EXPECT_LT(error(0.01), error(0.02) / 7);
}

template <std::size_t From, std::size_t To>
void checkFaces(std::array<double, From> const &source, std::array<double, To> const &target) {
    using namespace subcell;
    std::vector<State> u(From * From * From), ghost(2 * To * To), scratch(2 * fd * fd);
    auto exact = [](Position x) {
        return (2 + x[0] * x[0]) * (3 - x[1]) * (1 + x[2] * x[2] * x[2]);
    };
    std::size_t at = 0;
    for (double x : source) {
        for (double y : source) {
            for (double z : source) {
                u[at++].back() = exact({x, y, z});
            }
        }
    }
    for (int d = 0; d < 3; ++d) {
        for (int side : {-1, 1}) {
            transfer(ghost.data(), scratch.data(), u.data(), d, side, source, target);
            std::size_t q = 0;
            for (int layer = 0; layer < (To == fd ? 2 : 1); ++layer) {
                Position x{};
                x[d] = side > 0 ? target[layer] : target[To - 1 - layer];
                for (double i : target) {
                    for (double j : target) {
                        x[(d + 1) % 3] = i;
                        x[(d + 2) % 3] = j;
                        EXPECT_NEAR(ghost[q++].back(), exact(x), 3.e-12);
                    }
                }
            }
        }
    }
}

TEST(Puncture, CubicTransferBothWaysOnAllFaces) {
    double const a = 0.5 / std::sqrt(5.);
    std::array<double, 4> const nodes{0., 0.5 - a, 0.5 + a, 1.};
    checkFaces(nodes, subcell::centers);
    checkFaces(subcell::centers, nodes);
}

TEST(Puncture, MixedMeshEvolvesWithoutExcision) {
    std::ostringstream out;
    auto const r = evolve(4, 0.1, 12., 0.25, &out, 1);
    EXPECT_EQ(r.limitedElements, 8u);
    EXPECT_EQ(r.nodes, 208u * 64 + 8u * 343);
    EXPECT_GE(r.steps, 2u);
    EXPECT_DOUBLE_EQ(r.time, 0.1);
    double const q = 1. / 14 / 2;
    double const rMin = std::sqrt(3.) * 6 * q * (0.25 + 0.75 * q * q);
    EXPECT_NEAR(r.initial.minLapse, std::pow(1 + 0.5 / rMin, -2), 2.e-14);
    EXPECT_DOUBLE_EQ(r.initial.maxK, 0.);
    EXPECT_DOUBLE_EQ(r.initial.maxShift, 0.);
    EXPECT_DOUBLE_EQ(r.initial.momentum, 0.);
    auto const &f = r.final;
    EXPECT_GT(f.minLapse, 0.);
    EXPECT_LT(f.minLapse, 0.25);
    EXPECT_GT(f.minLapse, r.initial.minLapse + 1.e-8);
    EXPECT_GT(f.minPhi, 0.);
    EXPECT_GT(f.maxK, 1.e-5);
    EXPECT_GT(f.maxShift, 1.e-9);
    EXPECT_LT(f.maxTheta, 0.005);
    EXPECT_LT(f.hamiltonian, 0.01);
    EXPECT_LT(f.momentum, 0.001);
    std::istringstream rows(out.str());
    std::string row;
    std::size_t lines = 0;
    while (std::getline(rows, row)) {
        ++lines;
    }
    EXPECT_EQ(lines, r.steps + 2);
}

TEST(Puncture, GridTracksAnAsymmetricShiftWithoutImposingReflections) {
    auto const centered = evolve(4, 0.5);
    auto const perturbed = evolve(4, 0.5, 12., 0.25, nullptr, 0, 1.e-5);
    EXPECT_LT(centered.maxDisplacement, 1.e-13);
    EXPECT_GT(perturbed.initial.maxTheta, 1.e-6);
    EXPECT_GT(perturbed.maxDisplacement, 1.e-10);
    EXPECT_LT(perturbed.maxDisplacement, 1.e-4);
    EXPECT_NEAR(perturbed.final.hamiltonian, centered.final.hamiltonian, 1.e-7);
    EXPECT_THROW(evolve(4, 0.1, 12., 0.25, nullptr, 0,
                     std::numeric_limits<double>::quiet_NaN()),
        std::invalid_argument);
}

TEST(Puncture, InitialCurvatureRateAcrossTheMixedMesh) {
    // Initially K_t = -Delta_gamma(alpha) = -1/(2 r^4 psi^8).
    // On the mapped 4-cell grid (1,1,3) is closest to the maximum
    // at the throat in |log(2 r)|, numbering the positive subcells from 0.
    auto x = [](int i) {
        double const q = (i + 0.5) / 14;
        return 6 * q * (0.25 + 0.75 * q * q);
    };
    double const r = std::hypot(x(1), x(1), x(3));
    double const expected = 0.5 / (std::pow(r, 4) * std::pow(1 + 0.5 / r, 8));
    double const dt = 1.e-5;
    auto const step = evolve(4, dt);
    ASSERT_EQ(step.steps, 1u);
    EXPECT_NEAR(step.final.maxK / dt, expected, 1.e-6);
    // The analytic initial gradients have zero time derivatives.
    // Neither artificial viscosity nor damping should force them.
    EXPECT_NEAR(step.final.reduction, step.initial.reduction, 1.e-11);
    EXPECT_NEAR(step.final.hamiltonian, step.initial.hamiltonian, 1.e-11);
    EXPECT_LT(step.final.maxTheta, 1.e-12);
}

TEST(Puncture, ShortTimeConstraintsImproveWithResolution) {
    // Compare at the same physical time using the same initial-throat
    // mask and box. Do not assume smooth convergence at a puncture.
    auto run = [](int n) { return evolve(n, 0.01, 12., 0.25, nullptr, 0, 0., Symmetry::cubic); };
    auto const coarse = run(4);
    auto const fine = run(8);
    EXPECT_EQ(fine.nodes, 8 * coarse.nodes);
    EXPECT_LT(fine.initial.hamiltonian, 0.75 * coarse.initial.hamiltonian);
    EXPECT_LT(fine.final.hamiltonian, 0.75 * coarse.final.hamiltonian);
    EXPECT_LT(fine.final.maxTheta, 0.6 * coarse.final.maxTheta);
    EXPECT_LT(fine.final.reduction, 0.75 * coarse.final.reduction);

    EXPECT_LT(coarse.final.momentum, 1.e-5);
    EXPECT_LT(fine.final.momentum, 0.4 * coarse.final.momentum);
    auto const finer = run(12);
    EXPECT_LT(finer.final.momentum, 0.6 * fine.final.momentum);
    EXPECT_LT(finer.final.hamiltonian, 0.75 * fine.final.hamiltonian);
    EXPECT_LT(finer.final.reduction, 0.75 * fine.final.reduction);
}

TEST(Puncture, CubicSymmetryMatchesUnrestrictedEvolution) {
    auto run = [](Symmetry symmetry) { return evolve(4, 0.1, 12., 0.85, nullptr, 0, 0., symmetry); };
    auto const full = run(Symmetry::none);
    auto const reduced = run(Symmetry::cubic);
    ASSERT_EQ(full.nodes, reduced.nodes);
    ASSERT_EQ(full.steps, reduced.steps);
    ASSERT_EQ(full.limitedElements, reduced.limitedElements);
    auto const &a = full.final;
    auto const &b = reduced.final;
    EXPECT_NEAR(a.hamiltonian, b.hamiltonian, 1.e-14);
    EXPECT_NEAR(a.momentum, b.momentum, 1.e-14);
    EXPECT_NEAR(a.reduction, b.reduction, 1.e-14);
    EXPECT_NEAR(a.maxTheta, b.maxTheta, 1.e-14);
    EXPECT_NEAR(a.maxK, b.maxK, 1.e-14);
    EXPECT_NEAR(a.maxShift, b.maxShift, 1.e-14);
    EXPECT_NEAR(a.minLapse, b.minLapse, 1.e-14);
    EXPECT_NEAR(a.minPhi, b.minPhi, 1.e-14);
    EXPECT_THROW(evolve(4, 0.1, 12., 0.85, nullptr, 0, 1.e-5, Symmetry::cubic), std::invalid_argument);
}

TEST(Puncture, RejectInvalidGeometryAndTime) {
    EXPECT_THROW(evolve(1024, 0.1), std::invalid_argument);
    EXPECT_THROW(evolve(2, 0.1), std::invalid_argument);
    EXPECT_THROW(evolve(6, 0.1), std::invalid_argument);
    EXPECT_THROW(evolve(4, 0.), std::invalid_argument);
    EXPECT_THROW(evolve(4, std::numeric_limits<double>::infinity()), std::invalid_argument);
    EXPECT_THROW(evolve(4, 0.1, -1), std::invalid_argument);
    EXPECT_THROW(evolve(4, 0.1, 12., 0.), std::invalid_argument);
}

} // namespace
} // namespace fo_ccz4::puncture
