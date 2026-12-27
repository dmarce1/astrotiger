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

struct BoundaryProbe : Vacuum {
    static State exterior(Vector const &x, Parameters const &) {
        auto u = minkowski();
        u[K] = x[0] + 2 * x[1] + 3 * x[2] + 1;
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

TEST(KerrSchild, RejectsInvalidEvolutionSettings) {
    EXPECT_THROW(evolve(0., 0, 3, 0.1), std::invalid_argument);
    EXPECT_THROW(evolve(0., 2, 1, 0.1), std::invalid_argument);
    EXPECT_THROW(evolve(0.9, 2, 5, 0.1), std::invalid_argument);
    EXPECT_THROW(evolve(0.9, 2, 3, -1.), std::invalid_argument);
    EXPECT_THROW(evolve(0., 2, 2, 0.1, 0.), std::invalid_argument);
}

} // namespace
} // namespace fo_ccz4::kerr_schild
