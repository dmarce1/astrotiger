#include <array>
#include <cmath>
#include <cstddef>
#include <experimental/simd>
#include <numbers>
#include <string>

#include <gtest/gtest.h>

#include "dg/dg_matrices.hpp"
#include "hyper_subgrid.hpp"
#include "imex_runge_kutta.hpp"
#include "m4_exchange.hpp"
#include "m4_state.hpp"
#include "m4_transport.hpp"
#include "scattering.hpp"

namespace {

using radiation::M4;
using Slab = M4State<double, 1>;

template <int width, int order>
using Grid = HyperSubgrid<double, 1, width, order, ImexTransport<order>, M4State>;

// An axial fourth-moment perturbation with the lower three moments held isotropic.
Slab perturbation(double e, double delta = 0) {
    Slab u({e, 0, 0, 0, e / 3, 0, 0, e / 3});
    u[16] = e / 5 + delta;
    u[19] = e / 15 - delta / 2;
    u[23] = e / 5 + 3 * delta / 8;
    return u;
}

template <int order>
void checkAxialTransport() {
    using Compact = AxialM4State<double, 1>;
    static_assert(Compact::fieldCount() == 5 && Compact::Closure{}.size() == 1);
    constexpr int index[]{0, 1, 4, 9, 16};
    constexpr int n = 16;
    Grid<n, order> full;
    HyperSubgrid<double, 1, n, order, ImexTransport<order>, AxialM4State> compact;
    auto const initial = [](auto const& x) {
        double const a = std::cos(2 * std::numbers::pi * x[0]);
        auto u = perturbation(1 + .25 * a, .01 * a);
        u[1] = .07;
        u[9] = .02;
        u[12] = .025;
        return u;
    };
    full.initialize(initial);
    compact.initialize([&](auto const& x) {
        auto const u = initial(x);
        return Compact({u[0], u[1], u[4], u[9], u[16]});
    });
    problems::Scattering<order, 1, 4> general;
    problems::Scattering<order, 1, 4, true> axial;
    for (double chi : {0., 5., 64.}) {
        general.advance(full, .002, chi, chi / n);
        axial.advance(compact, .002, chi, chi / n);
        for (int f = 0; f < 5; ++f) {
            for (int m = 0; m < order; ++m) {
                for (int i = 0; i < n; ++i) {
                    EXPECT_NEAR(compact.state()[f][m][i], full.state()[index[f]][m][i], 1.e-12)
                        << order << ' ' << chi << ' ' << f << ' ' << m << ' ' << i;
                }
            }
        }
    }
}

TEST(DgM4, AxialFieldsMatchFullTransportAndScattering) {
    checkAxialTransport<1>();
    checkAxialTransport<2>();
    checkAxialTransport<3>();
    checkAxialTransport<4>();
}

TEST(DgM4, AxialLimiterKeepsCellMeansAndRepairsFourthMoment) {
    HyperSubgrid<double, 1, 16, 3, ImexTransport<3>, AxialM4State> grid;
    grid.initialize([](auto const&) {
        return AxialM4State<double, 1>({1., 0., 1. / 3, 0., .2});
    });
    grid.beginStep();
    auto& u = grid.prepareStage(0);
    u[4][2][0] = .08;
    grid.enforceRealizability();
    EXPECT_NEAR(u[4][0][0], .2, 1.e-15);
    EXPECT_GT(u[4][2][0], .005);
    EXPECT_GE(u[4][0][0] - 2 * u[4][2][0], 1. / 9);
}

TEST(DgM4, CompactFluxMatchesTwoObliqueRaysOnAllAxes) {
    auto const ray = [](double x, double y, double z) {
        double const xx = x * x, yy = y * y;
        return M4{1, x, y, z, xx, x * y, x * z, yy, y * z, xx * x, xx * y, xx * z, x * yy,
            x * y * z, yy * y, yy * z, xx * xx, xx * x * y, xx * x * z, xx * yy, xx * y * z,
            x * yy * y, x * yy * z, yy * yy, yy * y * z};
    };
    auto const a = ray(2. / 3, -1. / 3, 2. / 3);
    auto const b = ray(-2. / 7, 3. / 7, 6. / 7);
    M4State<double, 3> u;
    for (int f = 0; f < 25; ++f) {
        u[f] = a[f] + 0.4 * b[f];
    }
    auto const closure = u.close();
    static_assert(closure.size() == 11 && Slab::Closure{}.size() == 9);
    for (int d = 0; d < 3; ++d) {
        auto const flux = u.flux(d, closure);
        for (int f = 0; f < 25; ++f) {
            EXPECT_NEAR(flux[f], a[1 + d] * a[f] + 0.4 * b[1 + d] * b[f], 2.e-14) << d << ' ' << f;
        }
    }
}

TEST(DgM4, CounterstreamingFluxIsExactAlongEachAxis) {
    // z powers of degree two and above are omitted traces.
    constexpr int axis[][5] = {{0, 1, 4, 9, 16}, {0, 2, 7, 14, 23}, {0, 3, -1, -1, -1}};
    for (int d = 0; d < 3; ++d) {
        M4State<double, 3> u{}, expected{};
        for (int rank = 0; rank <= 4 && axis[d][rank] >= 0; ++rank) {
            int const i = axis[d][rank];
            u[i] = rank % 2 ? 29 : 100;
            expected[i] = rank % 2 ? 100 : 29;
        }
        auto const s = radiation::closeM4(u);
        EXPECT_EQ(s(d, d, d, d, d), 29);
        EXPECT_EQ(radiation::m4Flux(u, s, d), expected);
        EXPECT_EQ(u.flux(d), expected);
    }
}

TEST(DgM4, PackedSlabChecksTheFourthMomentInEveryLane) {
    using V = std::experimental::fixed_size_simd<double, 4>;
    std::array const states{
        perturbation(1), perturbation(1, -0.15), perturbation(0), perturbation(1, 0.18)};
    M4State<V, 1> u;
    for (int f = 0; f < 25; ++f) {
        u[f] = V([&](auto lane) { return states[lane][f]; });
    }
    auto const valid = u.realizable();
    EXPECT_TRUE(valid[0]);
    EXPECT_FALSE(valid[1]);
    EXPECT_TRUE(valid[2]);
    EXPECT_FALSE(valid[3]);
}

TEST(DgM4, LimiterRepairsOnlyTheNonconstantModes) {
    Grid<16, 3> grid;
    grid.initialize([](auto const&) { return perturbation(1); });
    grid.beginStep();
    auto& u = grid.prepareStage(0);
    // The central Bernstein control of P2 is -2, giving Rxxxx = .04
    // below the lower bound Pxx²/E. Preserve cylindrical symmetry.
    u[16][2][0] = .08;
    u[19][2][0] = -.04;
    u[23][2][0] = .03;
    auto const mean = perturbation(1);
    grid.enforceRealizability();
    M4 repaired;
    for (int f = 0; f < 25; ++f) {
        EXPECT_NEAR(u[f][0][0], mean[f], 1.e-15);
        repaired[f] = u[f][0][0] - 2 * u[f][2][0];
    }
    EXPECT_GT(u[16][2][0], .005);
    EXPECT_NEAR(u[19][2][0], -.5 * u[16][2][0], 1.e-15);
    EXPECT_NEAR(u[23][2][0], .375 * u[16][2][0], 1.e-15);
    EXPECT_GE(repaired[16], 1. / 9);
    EXPECT_TRUE(radiation::m4Realizable(repaired, true));
}

TEST(DgM4, ThickFaceAttenuatesOnlyTheIsotropicJump) {
    auto const u = perturbation(1, .03);
    auto const isotropic = perturbation(1);
    auto const closure = u.close();
    auto const plus = u.splitFlux<true>(0, 1, closure, 10);
    auto const minus = u.splitFlux<true>(0, -1, closure, 10);
    for (int f = 0; f < 25; ++f) {
        EXPECT_NEAR(plus[f] - minus[f], u[f] - .99 * isotropic[f], 1.e-15) << f;
    }
}

TEST(DgM4, ImplicitScatteringAndMaterialExchangeRelaxTheIndependentFourthMoment) {
    constexpr double ratio = 4, dt = .25, chi = 4;
    constexpr double z = chi * dt / ratio, gamma = 1 - std::numbers::sqrt2 / 2;
    constexpr double decay = (1 + (2 * gamma - 1) * z) / ((1 + gamma * z) * (1 + gamma * z));
    constexpr double e = .003, delta = .03 * e;
    auto const expected = perturbation(e, decay * delta);
    Grid<4, 2> grid;
    for (bool material : {false, true}) {
        grid.initialize([](auto const&) { return perturbation(e, delta); });
        if (material) {
            problems::M4Exchange<2, 1> exchange;
            exchange.initialize(4, {0, 0, 0, .01});
            exchange.advance(grid, dt, 1, 1, {0, chi, chi}, 5. / 3, ratio);
            EXPECT_NEAR(exchange.gas[3][0][0], .01, 1.e-16);
        } else {
            problems::Scattering<2, 1, 4>{}.advance(grid, dt, chi, 1, ratio);
        }
        for (int f = 0; f < 25; ++f) {
            EXPECT_NEAR(grid.state()[f][0][0], expected[f], 1.e-15) << f << ' ' << material;
            EXPECT_NEAR(grid.state()[f][1][0], 0, 1.e-16) << f;
        }
    }
}

TEST(DgM4, PiecewiseConstantsAgreeWithPeriodicTransportAndScattering) {
    constexpr int n = 8;
    constexpr double dx = 1. / n, ratio = 2, dt = dx, chi = 1;
    std::array<M4, n> initial{}, expected{};
    for (int i = 0; i < n; ++i) {
        initial[i] = perturbation(1 + i / 8., .01 * (i % 3));
    }
    radiation::transportM4(initial, expected, {n, 1, 1}, dx, dt, chi, ratio);
    Grid<n, 1> grid;
    grid.initialize([&](auto const& x) { return Slab(initial[int(x[0] * n)]); });
    problems::Scattering<1, 1, 4>{}.advance(grid, dt, chi, chi * dx, ratio);
    for (int i = 0; i < n; ++i) {
        for (int f = 0; f < 25; ++f) {
            EXPECT_NEAR(grid.state()[f][0][i], expected[i][f], 2.e-14) << f;
        }
    }
}

Slab beams(double x, double t) {
    constexpr double k = 2 * std::numbers::pi;
    double const a = 1 + .1 * std::sin(k * (x - t));
    double const b = .4 + .07 * std::cos(k * (x + t));
    Slab u({a + b, a - b, 0, 0, a + b, 0, 0, 0, 0, a - b});
    u[16] = a + b;
    return u;
}

template <int width, int order>
double beamError() {
    Grid<width, order> grid;
    grid.initialize([](auto const& x) { return beams(x[0], 0); });
    constexpr int steps = order * width / 2;
    constexpr double time = .25, ratio = 2;
    problems::Scattering<order, 1, 4> transport;
    for (int s = 0; s < steps; ++s) {
        transport.advance(grid, time / steps, 0, 0, ratio);
    }
    // Integrate the error in all 25 fields on an independent Gauss rule.
    using Rule = dg_detail::Rule<5, Quadrature::gaussLegendre>;
    auto const& u = grid.state();
    double error2 = 0;
    for (int i = 0; i < width; ++i) {
        for (int q = 0; q < 5; ++q) {
            double const x = Rule::nodes[q];
            std::array const basis{1.0, x, (3 * x * x - 1) / 2, x * (5 * x * x - 3) / 2};
            auto const exact = beams((i + (1 + x) / 2) / width, time / ratio);
            for (int f = 0; f < 25; ++f) {
                double value = 0;
                for (int m = 0; m < order; ++m) {
                    value += u[f][m][i] * basis[m];
                }
                error2 += Rule::weights[q] * (value - exact[f]) * (value - exact[f]);
            }
        }
    }
    return std::sqrt(error2 / (2 * width));
}

template <int order>
void checkRefinement() {
    double const coarse = beamError<16, order>();
    double const fine = beamError<32, order>();
    ASSERT_GT(fine, 0);
    double const rate = std::log2(coarse / fine);
    testing::Test::RecordProperty("beam_l2_order_" + std::to_string(order), std::to_string(rate));
    EXPECT_GT(rate, order - .35) << order << ' ' << coarse << ' ' << fine;
}

TEST(DgM4, CounterstreamingBeamsConvergeAtDesignOrder) {
    checkRefinement<2>();
    checkRefinement<3>();
    checkRefinement<4>();
}

}    // namespace
