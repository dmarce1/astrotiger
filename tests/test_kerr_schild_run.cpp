#include <algorithm>
#include <array>
#include <cmath>
#include <stdexcept>

#include <gtest/gtest.h>

#include "fo_ccz4_dg.hpp"
#include "kerr_schild.hpp"

namespace fo_ccz4::kerr_schild {
namespace {

TEST(KerrSchild, SimplifiedDriverIncludesGammaAdvectionInPathProduct) {
    auto const data = sample({1.5, 2., 1.}, 0.9);
    auto const &u = data.state;
    auto const p = gauge();
    auto const base = stationaryRhs(u, {}, data.slicing);
    for (int d = 0; d < 3; ++d) {
        Gradient du{};
        auto &jump = du[d];
        jump[gammaHat + d] = 1.;
        jump[B(d, d)] = 0.25;
        jump[driver + d] = 0.4;
        auto const rate = stationaryRhs(u, du, data.slicing);
        auto const path = normalProduct(u, jump, d, p);
        for (std::size_t i = 0; i < u.size(); ++i) {
            EXPECT_NEAR(rate[i] - base[i], -path[i], 2e-14) << i;
        }
        EXPECT_DOUBLE_EQ(rate[beta + d], 0.);
        EXPECT_DOUBLE_EQ(rate[driver + d], rate[gammaHat + d]);
        EXPECT_DOUBLE_EQ(rate[B(d, d)], p.f * 0.4);
    }
}

TEST(KerrSchild, RusanovDiffusesTheLocalFieldsOnlyWhenRequested) {
    auto const p = gauge();
    auto const left = sample({1., 1., 1.}, 0.9).state;
    auto const right = sample({1.5, 1., 1.}, 0.9).state;
    auto const hllem = fluctuations(left, right, 0, p);
    auto const all = fluctuations(left, right, 0, p, Viscosity::rusanov);
    double const speed = std::max(maxSpeed(left, 0, p), maxSpeed(right, 0, p));
    for (int i = 0; i < firstPde; ++i) {
        EXPECT_EQ(hllem.left[i], 0.);
        EXPECT_EQ(hllem.right[i], 0.);
        EXPECT_NEAR(all.right[i], speed * (right[i] - left[i]) / 2, 1e-14);
        EXPECT_EQ(all.left[i], -all.right[i]);
    }
    for (std::size_t i = firstPde; i < left.size(); ++i) {
        EXPECT_EQ(hllem.left[i], all.left[i]);
        EXPECT_EQ(hllem.right[i], all.right[i]);
    }
}

struct BoundaryProbe : Vacuum {
    static constexpr int firstFaceField = 0;

    static Fluctuations fluctuations(State const &l, State const &r, int d, Parameters const &p) {
        return fo_ccz4::fluctuations(l, r, d, p, Viscosity::rusanov);
    }

    static State exterior(Vector const &x, Parameters const &) {
        auto u = minkowski();
        u[K] = x[0] + 2 * x[1] + 3 * x[2] + 1;
        u[logAlpha] = -u[K] / 10; // exterior speed < 1
        return u;
    }
};

TEST(KerrSchild, ExactExteriorTraceEntersAllSixFaces) {
    // A uniform interior has zero predictor rate. The only K increment
    // comes from the unit-speed dissipative part of the boundary flux.
    Dg<3, 3, BoundaryProbe> grid(1, {}, {2, false});
    grid.initialize([](Vector const &) { return minkowski(); });
    constexpr double dt = 0.001;
    grid.step(dt);
    grid.forEachNode([&](Vector const &x, State const &u, double) {
        int count = 0;
        for (double v : x) {
            count += v == 0 || v == 2;
        }
        double const exteriorK = BoundaryProbe::exterior(x, {})[K];
        EXPECT_NEAR(u[K], count * dt * 1.5 * exteriorK, 1e-14);
        EXPECT_NEAR(u[logAlpha], -count * dt * 0.15 * exteriorK, 1e-14);
    });
}

void checkRefinement(double spin) {
    constexpr double t = 0.06;
    auto const coarse = evolve(spin, 2, 3, t);
    auto const fine = evolve(spin, 4, 3, t);
    EXPECT_GT(fine.steps, 1u);
    EXPECT_NEAR(fine.time, t, 1e-14);
    EXPECT_LT(fine.initial.fields, 1e-13);
    auto const &a = coarse.final;
    auto const &b = fine.final;
    for (auto component : {&Errors::lapse, &Errors::shift, &Errors::conformalFactor,
             &Errors::traceK, &Errors::fields, &Errors::hamiltonian, &Errors::momentum}) {
        // Nonzero truncation error distinguishes evolution from frozen data.
        EXPECT_GT(b.*component, 0.);
        EXPECT_LT(b.*component, 0.65 * (a.*component));
    }
    EXPECT_LT(b.fields, 0.012);
    EXPECT_LT(b.hamiltonian, 0.04);
    EXPECT_LT(b.momentum, 0.06);
}

TEST(KerrSchild, SchwarzschildRefines) {
    checkRefinement(0.);
}

TEST(KerrSchild, KerrRefines) {
    checkRefinement(0.9);
}

TEST(KerrSchild, HigherOrderReducesStationaryDrift) {
    for (double spin : {0., 0.9}) {
        auto const low = evolve(spin, 2, 2, 0.04);
        auto const high = evolve(spin, 2, 4, 0.04);
        EXPECT_LT(high.final.fields, 0.25 * low.final.fields);
        EXPECT_LT(high.final.hamiltonian, 0.25 * low.final.hamiltonian);
        EXPECT_LT(high.final.momentum, 0.25 * low.final.momentum);
    }
}

TEST(KerrSchild, CoarseRusanovStressTestToTenMasses) {
    // An intentionally underresolved grid stresses the local metric fields.
    // Without their Rusanov penalty the metric lost positive definiteness
    // before 10 M. Accuracy is assessed separately by refinement above.
    for (double spin : {0., 0.9}) {
        auto const r = evolve(spin, 2, 2, 10.);
        EXPECT_DOUBLE_EQ(r.time, 10.);
        EXPECT_GT(r.steps, 100u);
        EXPECT_LT(r.final.fields, 1.5);
        EXPECT_LT(r.final.hamiltonian, 1.);
        EXPECT_LT(r.final.momentum, 1.5);
    }
}

TEST(KerrSchild, RejectsInvalidEvolutionSettings) {
    EXPECT_THROW(evolve(0., 0, 3, 0.1), std::invalid_argument);
    EXPECT_THROW(evolve(0., 2, 1, 0.1), std::invalid_argument);
    EXPECT_THROW(evolve(0.9, 2, 5, 0.1), std::invalid_argument);
    EXPECT_THROW(evolve(0.9, 2, 3, -1.), std::invalid_argument);
    EXPECT_THROW(evolve(0., 2, 2, 0.1, 0.), std::invalid_argument);
}

} // namespace
} // namespace fo_ccz4::kerr_schild
