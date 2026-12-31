#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <stdexcept>

#include <gtest/gtest.h>

#include "abel_modern.hpp"

namespace abel::modern {
namespace {

    void checkRate(double value, double expected, double relative = 5.e-12) {
        EXPECT_NEAR(value, expected, relative * expected);
    }

    TEST(AbelRates, AtomicAndMolecularAtTenThousandKelvin) {
        auto const k = rates(1.e4, Densities{});
        auto const& c = k.base.collision;
        // Voronov ionization with the CODATA eV/k_B, and optically thin
        // Verner & Ferland recombination.
        constexpr std::array<double, 6> atomic{7.457197711412741e-16, 4.192322735308633e-13,
            7.876594403362615e-22, 4.595426947329959e-13, 3.125856811760423e-37,
            2.1879891060937634e-12};
        for (std::size_t i = 0; i < atomic.size(); ++i) {
            SCOPED_TRACE(i);
            checkRate(c[i], atomic[i]);
        }
        checkRate(c[8], 2.183735327602184e-16);
        checkRate(c[10], 2.907976800117579e-11, 2.e-10);
        checkRate(c[11], 4.623620401380073e-13);
        checkRate(c[14], 6.707540691304206e-10);
        checkRate(k.threeH, 8.e-33);
        checkRate(k.threeH2, 1.114700077549793e-33);
        checkRate(k.ionizeH, 1.061730569029708e-19);
        checkRate(k.ionizeHe, 3.889297139969314e-19);
    }

    TEST(AbelRates, ColdMoleculesDeuteriumAndOpticallyThinPhoto) {
        PhotoRates photo{};
        photo[0] = 2.5e-13;
        photo[7] = 1.39e-12;
        auto const k = rates(300., Densities{}, photo);
        EXPECT_EQ(k.base.photo, photo);
        checkRate(k.hdDissociation, 1.55e-12);
        auto const& c = k.base.collision;
        checkRate(c[6], 2.45e-16);
        checkRate(c[7], 3.814361621011583e-9);
        checkRate(c[9], 8.93e-10);
        checkRate(c[15], 1.89e-7);
        checkRate(c[17], 1.139078721838982e-8);
        checkRate(rates(10., Densities{}).base.collision[17], 4.48873619191286e-7);
        checkRate(rates(4000., Densities{}).base.collision[17], 2.98352383661325e-9);
        EXPECT_EQ(k.ionizeH, 0.);
        EXPECT_EQ(k.ionizeHe, 0.);
        // Grackle ordering k50 through k56. The forward endothermic D + H+
        // exchange is slower than its reverse by exp(-43 K/T).
        constexpr std::array<double, 7> expected{1.888894133863987e-9, 2.18e-9, 1.5e-9,
            2.22168903373529e-10, 2.92232627138546e-16, 1.40033164398647e-16, 3.814361621011583e-9};
        for (std::size_t i = 0; i < expected.size(); ++i) {
            SCOPED_TRACE(i);
            checkRate(k.deuterium[i], expected[i]);
        }
    }

    TEST(AbelRates, DissociationIncludesTunnelingAndUsesNeutralHydrogen) {
        Densities n{};
        n[He] = 1.e8;
        n[H2] = 1.e8;
        auto const k13 = [&](double density) {
            n[H] = density;
            return rates(3000., n).base.collision[12];
        };
        // Direct and dissociative tunneling terms evaluated separately at 3000 K.
        checkRate(k13(0.), 8.678349940718993e-20 + 1.106055080985552e-19);
        checkRate(k13(1.e4), 5.692283930739624e-17 + 8.885084845481524e-17);
        checkRate(k13(1.e9), 3.331530647753254e-16 + 5.429644945394821e-16);
        double const saturated = k13(1.e9);
        EXPECT_EQ(k13(1.e12), saturated);
    }

    TEST(AbelRates, JoinsAndHighTemperatureFallback) {
        Densities n{};
        n[H] = 1.e4;
        auto const hot = rates(1.e6, n);
        auto const original = abel::rates(1.e6);
        for (std::size_t i = 6; i < hot.base.collision.size(); ++i) {
            EXPECT_EQ(hot.base.collision[i], original.collision[i]);
        }
        for (double const t : {5., 10., 15., 20., 30., 40., 50., 100., 250., 500., 617., 1500.,
                 1800., 2000., 3000., 3300., 4000., 6000., 8000., 10000., 15000., 20000., 30000.,
                 32000., 45000., 60000., 64000., 90000., 1.e5, 2.e5, 9.e5, 1.e6, 1.1e6}) {
            SCOPED_TRACE(t);
            auto const a = rates(t * (1. - 1.e-10), n);
            auto const b = rates(t * (1. + 1.e-10), n);
            auto const continuous = [](double left, double right) {
                EXPECT_NEAR(left, right, 1.e-6 * std::max(left, right) + 1.e-50);
            };
            for (std::size_t i = 0; i < a.base.collision.size(); ++i) {
                SCOPED_TRACE(i);
                continuous(a.base.collision[i], b.base.collision[i]);
            }
            for (std::size_t i = 0; i < a.deuterium.size(); ++i) {
                SCOPED_TRACE(i);
                continuous(a.deuterium[i], b.deuterium[i]);
            }
            continuous(a.ionizeH, b.ionizeH);
            continuous(a.ionizeHe, b.ionizeHe);
        }
    }

    TEST(AbelRates, FiniteAcrossTemperatureRangeAndRejectsInvalidInputs) {
        Densities n{};
        n[H] = 1.e7;
        for (int i = 0; i <= 160; ++i) {
            double const t = std::pow(10., i / 20.);
            SCOPED_TRACE(t);
            auto const k = rates(t, n);
            auto const valid = [](double x) { return x >= 0. && std::isfinite(x); };
            EXPECT_TRUE(std::ranges::all_of(k.base.collision, valid));
            EXPECT_TRUE(std::ranges::all_of(k.deuterium, valid));
            EXPECT_TRUE(valid(k.threeH) && valid(k.threeH2));
            EXPECT_TRUE(valid(k.ionizeH) && valid(k.ionizeHe));
        }
        EXPECT_THROW(rates(0., n), std::invalid_argument);
        EXPECT_THROW(rates(1.e9, n), std::invalid_argument);
        PhotoRates photo{};
        photo[7] = -1.;
        EXPECT_THROW(rates(300., n, photo), std::invalid_argument);
        n[HD] = std::numeric_limits<double>::quiet_NaN();
        EXPECT_THROW(rates(300., n), std::invalid_argument);
        n[HD] = -1.;
        EXPECT_THROW(rates(300., n), std::invalid_argument);
    }
}    // namespace
}    // namespace abel::modern
