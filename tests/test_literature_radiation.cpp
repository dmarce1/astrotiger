#include <array>
#include <cmath>
#include <complex>
#include <limits>
#include <numbers>
#include <stdexcept>

#include <gtest/gtest.h>

#include "constants.hpp"
#include "literature_radiation.hpp"
#include "radiation_plane.hpp"
#include "volume_radiation_dg.hpp"

namespace {
using namespace problems::radtest;

TEST(LiteratureRadiation, ExactSphere) {
    auto const center = sphere(0, 8);
    EXPECT_NEAR(center[0], -std::expm1(-8.), 1e-14);
    EXPECT_NEAR(center[1], 0., 1e-14);
    EXPECT_NEAR(center[2], center[0] / 3, 1e-14);
    auto const surface = sphere(1, 8);
    EXPECT_NEAR(surface[0], .5 * (1 + std::expm1(-16.) / 16), 1e-12);
    EXPECT_NEAR(surface[1], 4 * sphere(2, 8)[1], 1e-9);
    auto const opaque = sphere(1, 7500);
    EXPECT_NEAR(opaque[0], .5 * (1 - 1. / 15000), 1e-15);
    for (int j = 0; j < 5; ++j) {
        EXPECT_NEAR(opaque[j], .5 / (j + 1), 1e-4);
    }
}

TEST(LiteratureRadiation, TubePressureAndFlux) {
    auto const c = getCgsConstants();
    Tube const tube{c.aR, c.kB / 3.899e-24};
    double const e = tube.a * std::pow(tube.t0, 4);
    EXPECT_NEAR(tube.density(e), 1., 1e-14);
    double const small = tube.advance(e, 1e-4);
    EXPECT_NEAR((tube.density(small) - 1) / 1e-4, .005, 1e-8);
    double const end = tube.advance(e, 128);
    EXPECT_GT(end, 0.);
    EXPECT_LT(end, e);
    EXPECT_NEAR(tube.advance(end, -128) / e, 1., 1e-9);
}

TEST(LiteratureRadiation, Dispersion) {
    for (int order = 1; order <= 3; ++order) {
        for (bool thick : {false, true}) {
            Wave w{thick ? 10. : .01, thick ? .1 : .01, 1};
            w.solve(order);
            EXPECT_GT(w.z.real(), 0);
            EXPECT_LT(w.z.imag(), 0);
            EXPECT_LT(std::abs(w.residual(order, w.z, w.energy)), 1e-12);
            auto const source = 4 * w.energy * (w.p / Wave::pressure - 1.) - w.u[0];
            auto const streaming = Wave::C(0, Wave::k) * (w.u[1] - w.z * w.u[0]);
            EXPECT_LT(std::abs(streaming - w.extinction * source), 1e-12);
        }
    }
}

TEST(LiteratureRadiation, CrossingBeamHemispheres) {
    using namespace problems::plane;
    M1 const vacuum{};
    EXPECT_EQ(outgoingY(vacuum, -1), vacuum);
    M1 const bath{12, 0, 0, 0};
    M1 const down{3, 0, -2, 0};
    EXPECT_EQ(outgoingY(bath, -1), down);
    EXPECT_EQ(outgoingY(beam<M1>(1, 0), 1), vacuum);
    auto const ray = beam<M1>(.6, .8);
    M1 const incident = outgoingY(ray, -1);
    EXPECT_LT(incident[0], 1.e-39);
    // Compare with direct angular integration of the boosted isotropic
    // intensity, including both tangential components at the inlet.
    constexpr double bx = .3, by = .4, bz = -.2;
    constexpr double b2 = bx * bx + by * by + bz * bz;
    M1 const u{1, 4 * bx / (3 + b2), 4 * by / (3 + b2), 4 * bz / (3 + b2)};
    auto const f = fluxes(u)[1];
    M1 sum{};
    using Rule = dg_detail::Rule<16, Quadrature::gaussLegendre>;
    for (int sign : {-1, 1}) {
        M1 exact{};
        for (int i = 0; i < 16; ++i) {
            double const y = sign * .5 * (1 + double(Rule::nodes[i]));
            double const r = std::sqrt(1 - y * y);
            for (int j = 0; j < 64; ++j) {
                double const angle = j * std::numbers::pi / 32;
                double const x = r * std::cos(angle), z = r * std::sin(angle);
                double const den = 1 - (x * bx + y * by + z * bz);
                double const intensity = 3 * std::pow(1 - b2, 3) / ((3 + b2) * std::pow(den, 4));
                add(exact, intensity * std::abs(y) * double(Rule::weights[i]) / 256, M1{1, x, y, z});
            }
        }
        auto const out = outgoingY(u, sign);
        add(sum, sign, out);
        for (int i = 0; i < 4; ++i) {
            EXPECT_NEAR(out[i], exact[i], 2.e-13);
        }
    }
    for (int i = 0; i < 4; ++i) {
        EXPECT_NEAR(sum[i], f[i], 2.e-14);
    }
}

TEST(LiteratureRadiation, CrossingBeamUnderflow) {
    using namespace problems::plane;
    auto const check = []<class State>() {
        auto const ray = beam<State>(std::sqrt(.5), std::sqrt(.5));
        constexpr double tiny = std::numeric_limits<double>::min();
        for (double energy : {1.4166933025426111e-313, 1.7137145637609445e-310, tiny, 1.}) {
            State a{};
            add(a, energy, ray);
            State const before = a;
            double const lost = clearUnderflow(a);
            EXPECT_EQ(a[0] + lost, energy);
            if (energy < tiny) {
                EXPECT_EQ(a, State{});
                EXPECT_EQ(fluxes(a)[0], State{});
            } else {
                EXPECT_EQ(a, before);
            }
        }
        State invalid{};
        invalid[1] = 1;
        EXPECT_THROW(clearUnderflow(invalid), std::runtime_error);
    };
    check.operator()<M1>();
    check.operator()<radiation::M2>();
    check.operator()<radiation::M3>();
    check.operator()<radiation::M4>();
}

TEST(LiteratureRadiation, CrossingAndScattering) {
    using namespace problems::plane;
    auto const check = []<class State>() {
        auto const a = beam<State>(.6, .8);
        auto const b = beam<State>(-.6, .8);
        State mix{};
        add(mix, .3, a);
        add(mix, .7, b);
        auto const f = fluxes(mix);
        for (std::size_t i = 0; i < mix.size(); ++i) {
            EXPECT_NEAR(f[0][i], .6 * (.3 * a[i] - .7 * b[i]), 1e-13);
            EXPECT_NEAR(f[1][i], .8 * mix[i], 1e-13);
        }
        scatter(mix, 3.);
        EXPECT_EQ(mix[0], 1.);
        EXPECT_NEAR(mix[2], .2, 1e-14);
        EXPECT_NEAR(mix[4], .34, 1e-14);
        if constexpr (std::tuple_size_v<State> == 25) {
            EXPECT_NEAR(mix[16], .25 * .36 * .36 + .75 / 5, 1e-14);
            EXPECT_NEAR(mix[19], .25 * .36 * .64 + .75 / 15, 1e-14);
        }
    };
    check.operator()<radiation::M2>();
    check.operator()<radiation::M3>();
    check.operator()<radiation::M4>();
    EXPECT_GT(cloud(0, 0), 1e5);
    EXPECT_NEAR(cloud(.5, .3), 1, 1e-12);
    for (int n : {4, 15, 32}) {
        double illuminated = 0;
        for (int i = 0; i < n; ++i) {
            illuminated += aperture((i + .5) / n, 1. / n, .25) / n;
        }
        EXPECT_NEAR(illuminated, .1, 1e-14);
    }
}
}    // namespace

#if OCTOII_M3_LATITUDES == 64
TEST(LiteratureRadiation, ConstantM3RetryMatchesOrdinaryQuadrature) {
    using radiation::M3;
    namespace p2 = problems::volume::p2;
    // Exercise both the near-isotropic certificate and a full entropy fit.
    for (double const skew : {.01, .03845007933160597}) {
        p2::Cell<M3> reference{}, rhs{}, limited{};
        reference[0] = {1, 0, 0, 0, 1. / 3, 0, 0, 1. / 3};
        reference[0][13] = skew;
        p2::Packets<M3> expected{}, actual{};
        std::array<double, 54> trace{};
        ASSERT_FALSE(p2::prepare(reference, expected, rhs, 0, 0., nullptr));
        auto cell = reference;
        cell[4][0] = 1.e6;    // Center energy stays negative through retry 15.
        ASSERT_TRUE(p2::prepare(cell, actual, limited, 0, 0., trace.data()));
        EXPECT_EQ(cell, reference);
        EXPECT_EQ(actual, expected);
        EXPECT_EQ(limited, rhs);
        for (double const energy : trace)
            EXPECT_EQ(energy, reference[0][0]);
        for (int k = 4; k < 10; ++k)
            EXPECT_EQ(limited[k], M3{});
    }
}

TEST(LiteratureRadiation, NarrowM3MeanInQuadraticCell) {
    // Positive gray law on the same 64 x 128 directions, concentrated
    // around (2,-3,6)/7. Integrate both moments and fluxes independently.
    using Rule = dg_detail::Rule<64, Quadrature::gaussLegendre>;
    using radiation::M3;
    namespace p2 = problems::volume::p2;
    std::array<long double, 16> sum{};
    std::array<decltype(sum), 3> flux{};
    for (int i = 0; i < 64; ++i) {
        double const z = Rule::nodes[i], r = std::sqrt(1 - z * z);
        for (int j = 0; j < 128; ++j) {
            double const phi = (j + .5) * std::numbers::pi / 64;
            double const x = r * std::cos(phi), y = r * std::sin(phi);
            long double const a = 1.0001 - (2 * x - 3 * y + 6 * z) / 7;
            long double const w = Rule::weights[i] / (256 * a * a * a * a);
            M3 const m{1, x, y, z, x * x, x * y, x * z, y * y, y * z, x * x * x, x * x * y, x * x * z,
                x * y * y, x * y * z, y * y * y, y * y * z};
            for (int k = 0; k < 16; ++k) {
                sum[k] += w * m[k];
                for (int d = 0; d < 3; ++d)
                    flux[d][k] += w * m[k] * m[d + 1];
            }
        }
    }
    p2::Cell<M3> u{}, rhs{};
    p2::Packets<M3> out{};
    std::array<double, 54> trace{};
    for (int k = 0; k < 16; ++k)
        u[0][k] = sum[k] / sum[0];
    auto const mean = u[0];
    u[4][0] = 1.e6;    // Negative center until all higher modes are removed.
    ASSERT_TRUE(p2::prepare(u, out, rhs, 0, 0., trace.data()));
    EXPECT_EQ(u[0], mean);
    EXPECT_EQ(rhs[0], M3{});
    for (int k = 1; k < 10; ++k)
        EXPECT_EQ(u[k], M3{});
    for (int i = 0; i < 54; ++i) {
        EXPECT_EQ(trace[i], 1.);
        int const d = i / 18, sign = i / 9 % 2 ? 1 : -1;
        for (int k = 0; k < 16; ++k) {
            double const f = flux[d][k] / sum[0];
            EXPECT_NEAR(out[i][k], .5 * (mean[k] + sign * f), 2.e-11);
            EXPECT_NEAR(rhs[1 + d][k], 6 * f, 1.2e-10);
        }
    }
    u[0][1] = 2.;
    EXPECT_THROW(p2::prepare(u, out, rhs, 0, 0., nullptr), std::domain_error);
}

TEST(LiteratureRadiation, DustShellNarrowM3Distribution) {
    // Captured in the 96-shell run. The fourth moment was recomputed
    // independently with 50-digit arithmetic on the 64-point rule.
    double const f = .96885889444420314;
    double const p = .93925091974916408;
    double const q = .91107787355819625;
    radiation::M3 const u{1, f, 0, 0, p, 0, 0, (1 - p) / 2, 0, q, 0, 0, (f - q) / 2};
    double const r = radiation::closeM3Slab(u).r[0];
    EXPECT_NEAR(r, .884249233794802855, 1e-12);
    auto const out = radiation::outgoingM3Slab(1, f, p, q, 1);
    auto const in = radiation::outgoingM3Slab(1, f, p, q, -1);
    std::array<double, 4> const exact{f, p, q, r};
    for (int k = 0; k < 4; ++k) {
        EXPECT_NEAR(out[k] + in[k], exact[k], 1.1e-11);
    }
}
#endif
