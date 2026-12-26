#include <array>
#include <cmath>
#include <complex>
#include <limits>
#include <stdexcept>

#include <gtest/gtest.h>

#include "constants.hpp"
#include "literature_radiation.hpp"
#include "radiation_plane.hpp"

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
    };
    check.operator()<radiation::M2>();
    check.operator()<radiation::M3>();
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

#if ASTROTIGER_M3_LATITUDES == 64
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
