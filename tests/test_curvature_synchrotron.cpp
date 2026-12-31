#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <iostream>
#include <limits>
#include <numbers>
#include <numeric>
#include <span>
#include <stdexcept>
#include <vector>

#include <gtest/gtest.h>

#include "physical_constants.hpp"
#include "curvature_synchrotron.hpp"
#include "separate_lepton_transport.hpp"

namespace {

using namespace radiation;
using namespace radiation::emission;

constexpr double infinity = std::numeric_limits<double>::infinity();
constexpr double mean = 8 / (15 * std::numbers::sqrt3);
constexpr std::array full{0., infinity};

Spectrum total(Orbit orbit, double gamma) {
    std::array<Rate, 1> rates;
    return orbit.spectrum(gamma, full, rates);
}

TEST(PulsarEmission, ReferencePowerAndPhotonRate) {
    // Geant4 physics reference, 10 GeV perpendicular to 1 T.
    std::array<Rate, 1> bands;
    auto const s = Orbit::synchrotron(1.e4, 1).spectrum(19569.5, full, bands);
    EXPECT_NEAR(s.critical * PhysicalConstants::electronRestEnergyKeV<double>(), 66.5, .05);
    EXPECT_NEAR((1.e-2 * PhysicalConstants::speedOfLight<double>()) / bands[0].photons, .16183, .00001);
    EXPECT_NEAR(bands[0].power / (bands[0].photons * s.critical), mean, 1.e-15);

    // Independent Gaussian cgs Lienard power and critical frequency.
    constexpr double e = PhysicalConstants::elementaryCharge<double>(), c = PhysicalConstants::speedOfLight<double>(), m = PhysicalConstants::electronMass<double>();
    double const reference =
        2 * std::pow(e, 4) * 1.e8 * std::pow(19569.5, 2) / (3 * m * m * c * c * c);
    EXPECT_NEAR(s.loss * m * c * c / reference, 1., 1.e-7);
    auto const u = Orbit::curvature(1.e8).spectrum(1.e7, full, bands);
    EXPECT_NEAR(u.loss * m * c * c / (2 * e * e * c * 1.e28 / 3.e16), 1., 1.e-7);
    EXPECT_NEAR(u.critical * m * c * c / (1.5 * PhysicalConstants::reducedPlanck<double>() * c * 1.e13), 1., 1.e-8);
    EXPECT_DOUBLE_EQ(u.loss, bands[0].power);
    EXPECT_NEAR(u.loss / (bands[0].photons * u.critical), mean, 1.e-15);
}

// Independent tails by composite Simpson quadrature in log t, with
// std::cyl_bessel_k instead of either production integral.
Rate referenceTail(double x) {
    constexpr int n = 32768;
    double const h = std::log1p(80 / x) / n;
    Rate result;
    for (int i = 0; i <= n; ++i) {
        double const t = x * std::exp(i * h);
        double const w = (i == 0 || i == n ? 1 : i % 2 ? 4 : 2) * h / 3;
        double const f = w * t * (t - x) * std::cyl_bessel_k(5. / 3, t);
        result.photons += f;
        result.power += .5 * (t + x) * f;
    }
    result.power *= 9 * std::numbers::sqrt3 / (8 * std::numbers::pi);
    result.photons *= 3 / (5 * std::numbers::pi);
    return result;
}

TEST(PulsarEmission, BesselEnergyAndNumberAcrossBands) {
    auto const orbit = Orbit::curvature(1.e7);
    auto const s = total(orbit, 1.e6);
    double const rate = s.loss / (s.critical * mean);
    double worst = 0;
    for (double x : {.0001, .1, 1., 1.999, 2., 2.001, 5., 10., 32., 65., 128., 512.}) {
        SCOPED_TRACE(x);
        std::array<Rate, 1> bands;
        auto const r = orbit.spectrum(1.e6, std::array{x * s.critical, infinity}, bands);
        auto const ref = referenceTail(x);
        double const er = bands[0].power / s.loss / ref.power;
        double const nr = bands[0].photons / rate / ref.photons;
        worst = std::max({worst, std::abs(er - 1), std::abs(nr - 1)});
        EXPECT_NEAR(er, 1., 2.e-9);
        EXPECT_NEAR(nr, 1., 2.e-9);
        EXPECT_NEAR((r.below.power + bands[0].power) / s.loss, 1., 2.e-15);
        EXPECT_NEAR((r.below.photons + bands[0].photons) / rate, 1., 2.e-15);
        EXPECT_EQ(r.above.power, 0);
    }
    std::cout << "Largest relative tail discrepancy " << worst << '\n';
}

TEST(PulsarEmission, SoftLimitAndGridAdditivity) {
    auto const orbit = Orbit::synchrotron(1.e5, .2);
    auto const s = total(orbit, 1.e4);
    double const x = 1.e-18;
    std::array<Rate, 3> b;
    auto const r =
        orbit.spectrum(1.e4, std::array{0., x * s.critical, 2. * s.critical, infinity}, b);
    double const a = std::pow(2., 2. / 3) * std::tgamma(2. / 3) * 9 * std::numbers::sqrt3 /
        (8 * std::numbers::pi);
    EXPECT_NEAR(b[0].power / (s.loss * std::pow(x, 4. / 3)), .75 * a, 1.e-11);
    EXPECT_NEAR(b[0].photons * s.critical / (s.loss * std::cbrt(x)), 3 * a, 1.e-11);
    EXPECT_NEAR((b[0].power + b[1].power + b[2].power) / r.loss, 1., 2.e-15);
    EXPECT_EQ(r.below.photons + r.above.photons, 0.);
}

TEST(PulsarEmission, ZeroAndAsymptoticLimits) {
    for (auto orbit :
        {Orbit::curvature(infinity), Orbit::synchrotron(0., .3), Orbit::synchrotron(1.e8, 0.)}) {
        std::array<Rate, 1> b{{{42., 43.}}};
        EXPECT_EQ(orbit.spectrum(1.e6, full, b).loss, 0.);
        EXPECT_EQ(b[0].photons + b[0].power, 0.);
    }
    auto const curv = Orbit::curvature(1.e7), sync = Orbit::synchrotron(1.e4, .002);
    auto const a = total(curv, 1.e5), b = total(sync, 1.e5);
    EXPECT_DOUBLE_EQ(total(Orbit::mixed(1.e7, 1.e4, 0.), 1.e5).loss, a.loss);
    EXPECT_DOUBLE_EQ(total(Orbit::mixed(infinity, 1.e4, .002), 1.e5).loss, b.loss);
    EXPECT_DOUBLE_EQ(total(curv, 2.e5).loss, 16 * a.loss);
    EXPECT_DOUBLE_EQ(total(sync, 2.e5).loss, 4 * b.loss);
    EXPECT_DOUBLE_EQ(total(curv, 2.e5).critical, 8 * a.critical);
    EXPECT_DOUBLE_EQ(total(sync, 2.e5).critical, 4 * b.critical);
}

TEST(PulsarEmission, EqualCurvaturesAverageOneSpectrum) {
    constexpr double gamma = 1.e5, field = 1.e4, pitch = .002;
    double const radius = gamma * PhysicalConstants::electronReducedComptonWavelength<double>() * PhysicalConstants::criticalMagneticField<double>() / (field * pitch);
    auto const s = total(Orbit::synchrotron(field, pitch), gamma);
    // For equal components, <chi^2> = 2 chi_g^2 but <chi> = 4 chi_g/pi.
    double const expected = 4 * s.loss / (std::numbers::pi * mean * s.critical);
    double previous = 1.;
    for (int n : {4, 8, 16, 32, 64, 128}) {
        std::array<Rate, 1> b;
        auto const r = Orbit::mixed(radius, field, pitch, n).spectrum(gamma, full, b);
        EXPECT_NEAR(r.critical / s.critical, 2., 2.e-15);
        EXPECT_NEAR(b[0].power / s.loss, 2., 5.e-15);
        double const error = std::abs(b[0].photons / expected - 1);
        EXPECT_LT(error, previous / 3.9);
        previous = error;
    }
    EXPECT_LT(previous, 7.e-6);
}

TEST(PulsarEmission, RejectUnsupportedGeometry) {
    EXPECT_THROW(Orbit::curvature(0.), std::invalid_argument);
    EXPECT_THROW(Orbit::synchrotron(-1., .5), std::invalid_argument);
    EXPECT_THROW(Orbit::synchrotron(1., 1.1), std::invalid_argument);
    EXPECT_THROW(Orbit::mixed(1.e8, 1.e5, .3), std::invalid_argument);
    EXPECT_THROW(total(Orbit::mixed(1.e5, 1.e4, .002), 1.e5), std::domain_error);
    EXPECT_THROW(total(Orbit::mixed(1.e5, 1.e4, 0.), 1.e5), std::domain_error);
    EXPECT_THROW(total(Orbit::synchrotron(1.e4, .001), 100.), std::domain_error);
    EXPECT_THROW(total(Orbit::synchrotron(1.e13, .1), 1.e4), std::domain_error);
    EXPECT_THROW(total(Orbit::curvature(1.e4), 1.e8), std::domain_error);
    std::array<Rate, 1> b;
    EXPECT_THROW(
        (void) Orbit::curvature(1.e8).spectrum(1.e4, std::array{1., 1.}, b), std::invalid_argument);
}

template <int rank>
void balance(bool reverse) {
    using Source = Cooling<rank>;
    PairModel m{{1., 20., 500., 800., 1000.}};
    m.leptonTransport = true;
    m.leptonOrder = rank;
    auto const orbit = Orbit::synchrotron(1.e5, .2);
    auto const s = total(orbit, 1000.);
    auto const c = getCodeConstants();
    double const e = s.critical * electronMass() * c.c * c.c / c.kB;
    double const rho = .17, mu = .6, unit = rho * pairMassUnit(mu, c) * c.c * c.c;
    std::array<FrequencyGroup, 2> const bands{{{.5 * e, 0, 0}, {2 * e, 0, 0}}};
    Source source(m, bands, .1 * e);
    std::array<typename Source::Moments, 2> photons{};
    std::vector<double> a(m.bins()), b(m.bins());
    for (std::size_t f = 0; f < photons[0].size(); ++f) {
        a[m.index(4, f)] = 2 * leptons::initialMoment(f, .8);
        b[m.index(4, f)] = leptons::initialMoment(f, -.4);
    }
    if (reverse) {
        a.swap(b);
    }
    auto const kinetic = [&]() {
        typename Source::Gas gas{};
        for (auto const &z : {std::span(a), std::span(b)}) {
            auto const u = leptons::stress(z, z.subspan(m.counts()), m, .5 * unit / c.c);
            for (int i = 0; i < 4; ++i) {
                gas[i] += u[i] * (i == 3 ? c.c : 1.);
            }
        }
        return gas;
    };
    auto const initial = kinetic();
    auto gas = initial;
    auto const dt = 200 / s.loss * getUnits().s2code();
    std::array<double, 2> counts{};
    auto const change = source.advance(photons, gas, rho, mu, a, b, orbit, dt, counts);
    auto const final = kinetic();
    auto const charges = leptons::chargeState(m, a, b);
    EXPECT_NEAR(charges.electrons, reverse ? 1. : 2., 1.e-14);
    EXPECT_NEAR(charges.positrons, reverse ? 2. : 1., 1.e-14);
    EXPECT_NEAR(a[4], .5 * charges.electrons, 1.e-14);
    EXPECT_NEAR(b[4], .5 * charges.positrons, 1.e-14);
    EXPECT_EQ(a[0] + b[0] + a[1] + b[1], 0);
    EXPECT_GT(a[2], 0.);
    for (int d = 0; d < 4; ++d) {
        EXPECT_NEAR(gas[d], final[d], 2.e-12 * unit);
    }
    double const escape = change.below.energy + change.above.energy;
    EXPECT_GT(change.below.energy, 0.);
    EXPECT_GT(change.above.energy, 0.);
    EXPECT_NEAR((photons[0][0] + photons[1][0] + escape) / change.energy, 1., 2.e-14);
    EXPECT_NEAR(initial[3] - gas[3], change.energy, 1.e-12 * unit);
    EXPECT_NEAR(
        (counts[0] + counts[1] + change.below.photons + change.above.photons) / change.photons, 1.,
        2.e-14);
    EXPECT_GT(change.impulse[0], 0.);
    for (int d = 0; d < 3; ++d) {
        double const emitted = (photons[0][1 + d] + photons[1][1 + d]) / c.c +
            change.below.momentum[d] + change.above.momentum[d];
        EXPECT_NEAR(initial[d] - gas[d], emitted + change.impulse[d], 2.e-12 * unit);
    }
    for (auto const &u : photons) {
        ASSERT_GT(u[0], 0.);
        for (std::size_t f = 0; f < u.size(); ++f) {
            double const expected =
                (2 * leptons::initialMoment(f, .8) + leptons::initialMoment(f, -.4)) / 3;
            EXPECT_NEAR(u[f] / u[0], expected, 1.e-14);
        }
    }
}

TEST(PulsarEmission, IndependentSignsAllMomentsAndEscape) {
    for (bool reverse : {false, true}) {
        balance<1>(reverse);
        balance<2>(reverse);
        balance<3>(reverse);
        balance<4>(reverse);
    }
}

TEST(PulsarEmission, StiffTransferStopsAtContinuumFloor) {
    PairModel model{{1., 2., 100., 250., 500., 1000.}};
    model.leptonTransport = true;
    std::array<FrequencyGroup, 1> const bands{{{infinity, 0, 0}}};
    Cooling<1> source(model, bands);
    std::vector<double> minus(model.bins()), plus(model.bins());
    minus[5] = 1;
    std::array<Cooling<1>::Moments, 1> photons{};
    Cooling<1>::Gas gas{0., 0., 0., 1.};
    auto const before = minus;
    auto const orbit = Orbit::synchrotron(1.e6, .1);
    auto const advance = [&](Orbit const &path, double dt) {
        return source.advance(photons, gas, 1., .5, minus, plus, path, dt);
    };
    EXPECT_EQ(advance(orbit, 0).energy, 0.);
    EXPECT_EQ(advance(Orbit::curvature(infinity), 1.).energy, 0.);
    EXPECT_THROW(advance(Orbit::synchrotron(1.e13, .1), 1.), std::domain_error);
    EXPECT_THROW(advance(Orbit::synchrotron(1.e4, .01), 1.), std::domain_error);
    EXPECT_THROW(advance(orbit, -1.), std::invalid_argument);
    EXPECT_THROW((void) source.advance(photons, gas, 1., .5, minus, minus, orbit, 1.),
        std::invalid_argument);
    EXPECT_THROW((void) source.advance(
                     photons, gas, 1., .5, minus, plus, orbit, 1., std::span(photons[0]).first(1)),
        std::invalid_argument);
#ifndef NDEBUG
    EXPECT_DEATH_IF_SUPPORTED(
        {
            minus[5] = -1.;
            (void) advance(orbit, 1.);
        },
        "electrons");
#endif
    EXPECT_EQ(before, minus);
    EXPECT_EQ(gas[3], 1.);
    EXPECT_EQ(photons[0][0], 0.);
    auto const r = advance(orbit, 1.e21);
    EXPECT_NEAR(minus[2], 1., 1.e-13);
    EXPECT_EQ(minus[0] + minus[1], 0.);
    EXPECT_EQ(r.below.energy + r.above.energy, 0.);
    EXPECT_NEAR(photons[0][0] / r.energy, 1., 1.e-14);
    EXPECT_NEAR(r.energy / pairMassUnit(.5, getCodeConstants()), 900., 1.e-10);
}

void convergence(Orbit const &orbit, int power) {
    constexpr double initial = 1.e4;
    auto const s = total(orbit, initial);
    double const exact = std::pow(1 + (power - 1) * .1, -1. / (power - 1));
    double const expected =
        initial * (std::pow(exact, -power / 2.) - 1) / (mean * s.critical * (power / 2.));
    double lastEnergy = 1, lastNumber = 1;
    // Repeat the coarsest synchrotron run with a deliberately short grid.
    // At fixed pitch each active particle emits the same number per second.
    struct Resolution {
        int steps;
        bool shortGrid;
    };
    for (auto const [n, shortGrid] : std::array<Resolution, 5>{
             {{16, true}, {16, false}, {32, false}, {64, false}, {128, false}}}) {
        if (shortGrid && power != 2) {
            continue;
        }
        PairModel m{{1.}};
        m.leptonTransport = true;
        for (int i = shortGrid ? 0 : -n / 2; i <= n; ++i) {
            m.gammas.push_back(initial * (.5 + .5 * i / n));
        }
        std::array<FrequencyGroup, 1> const bands{{{infinity, 0, 0}}};
        Cooling<1> source(m, bands);
        std::array<Cooling<1>::Moments, 1> u{};
        std::vector<double> a(m.bins()), b(m.bins());
        a[m.freeBins() - 1] = 1;
        Cooling<1>::Gas gas{0., 0., 0., initial * pairMassUnit(.5, getCodeConstants())};
        double number = 0, floorFraction = 0;
        for (int i = 0; i < n; ++i) {
            auto const dt = .1 * initial / (s.loss * n) * getUnits().s2code();
            auto const result = source.advance(u, gas, 1., .5, a, b, orbit, dt);
            number += result.photons;
            floorFraction += a[1] / n;
        }
        double const value = std::inner_product(m.gammas.begin(), m.gammas.end(), a.begin(), 0.);
        double const energyError = std::abs(value / (initial * exact) - 1);
        double const numberError = std::abs(number / expected - 1);
        std::cout << "Cooling exponent " << power << " steps " << n << " relative errors "
                  << energyError << ' ' << numberError << '\n';
        if (power == 2) {
            std::cout << "Mean occupancy at the cooling floor " << floorFraction << '\n';
            EXPECT_NEAR(number / expected + floorFraction, 1., 1.e-13);
            if (shortGrid) {
                EXPECT_GT(floorFraction, 1.e-11);
                continue;
            }
        }
        EXPECT_LT(energyError, lastEnergy / 1.7);
        // Synchrotron number production is independent of gamma.
        if (power == 4) {
            EXPECT_LT(numberError, lastNumber / 1.7);
        } else {
            EXPECT_LT(numberError, 1.e-11);
        }
        lastEnergy = energyError;
        lastNumber = numberError;
    }
    EXPECT_LT(lastEnergy, 5.e-4);
    EXPECT_LT(lastNumber, 1.e-3);
}

TEST(PulsarEmission, AnalyticCoolingAndPhotonConvergence) {
    convergence(Orbit::curvature(1.e7), 4);
    convergence(Orbit::synchrotron(1.e5, .2), 2);
}

}    // namespace
