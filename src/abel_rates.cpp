#include <algorithm>
#include <array>
#include <cmath>
#include <stdexcept>

#include "physical_constants.hpp"
#include "abel_internal.hpp"

namespace abel::modern {
namespace {
    using detail::polynomial;
    using Collision = std::array<double, 19>;

    // Blend over the adjacent factor of two outside a fit's stated interval, preserving
    // the actual fit through its endpoints and the Abel coefficient farther away.
    double ramp(double t, double lo, double hi) {
        double const a = std::clamp((t - lo) / (hi - lo), 0., 1.);
        return a * a * (3. - 2. * a);
    }
    double window(double t, detail::FitRange range) {
        auto const [lo, hi] = range;
        if (t < lo)
            return ramp(t, lo / 2., lo);
        return t <= hi ? 1. : 1. - ramp(t, hi, 2. * hi);
    }

    // Optically thin atomic rates in cm^3/s, Nyx Table A1 (MNRAS table 54868146).
    void atomic(double t, double root, Collision& k) {
        // Voronov (1997), with threshold energies in eV.
        auto const ionize = [t](double a, double energy, double x, double m, bool extra) {
            double const u = PhysicalConstants::kelvinPerEv<double>() * energy / t;
            return a * (extra ? 1. + std::sqrt(u) : 1.) * std::pow(u, m) * std::exp(-u) / (x + u);
        };
        k[0] = ionize(2.91e-8, 13.6, .232, .39, false);
        k[2] = ionize(1.75e-8, 24.6, .180, .35, false);
        k[4] = ionize(2.05e-9, 54.4, .265, .25, true);

        // Verner & Ferland (1996) case A. Join the two He II fits near 10^6 K
        // and add the Aldrovandi & Pequignot (1973) dielectronic contribution.
        auto const recombine = [t](double a, double b, double t0, double t1) {
            double const r = std::sqrt(t / t0);
            double const s = std::sqrt(t / t1);
            return a / (r * (1. + r) * (1. + s)) * std::pow((1. + r) / (1. + s), b);
        };
        k[1] = recombine(7.982e-11, .748, 3.148, 7.036e5);
        k[5] = recombine(1.891e-10, .7524, 9.370, 2.774e6);
        double const weight = ramp(t, 9.e5, 1.1e6);
        double const low = weight < 1. ? recombine(3.294e-11, .691, 15.54, 3.676e7) : 0.;
        double const high = weight > 0. ? recombine(9.356e-10, .7892, .04266, 4.677e6) : 0.;
        k[3] = std::lerp(low, high, weight) +
            1.9e-3 * (1. + .3 * std::exp(-94000. / t)) * std::exp(-470000. / t) / (t * root);
    }

    // Martin, Schwarz & Mandy (1996), H2 + H. Grackle's k13dd parametrization
    // interpolates the prefactor and activation term at different critical densities.
    // The fitted independent variable is the number density of atomic H in cm^-3.
    double dissociation(double t, double x, double n) {
        double const e1 = std::exp(-t / 1850.);
        double const e2 = std::exp(-t / 440.);
        n = std::min(n, 1.e9);
        auto const channel = [&](std::array<double, 21> const& p) {
            double const high =
                std::fma(p[4], std::log10(1. + p[5] / t), polynomial(x, {p[0], p[1], p[2], p[3]}));
            double const low =
                std::fma(p[10], std::log10(1. + p[11] / t), polynomial(x, {p[7], p[8], p[9]}));
            double const critical = polynomial(x, {p[13], p[14], p[15]}) + p[16] / t;
            double const exponent = std::fma(p[20], e2, std::fma(p[19], e1, p[18]));
            auto const weight = [&](double c) {
                return 1. / (1. + std::pow(n / std::pow(10., c), exponent));
            };
            double const prefactor = std::lerp(high, low, weight(critical));
            double const activation = std::lerp(p[6], p[12], weight(critical + p[17]));
            return std::pow(10., prefactor + activation / t);
        };
        double const direct = channel({-178.4239, -68.42243, 43.20243, -4.633167, 69.70086,
            40870.38, -23705.70, 128.8953, -53.91334, 5.315517, -19.73427, 16780.95, -25786.11,
            14.82123, -4.890915, .474903, -133.8283, -1.164408, .8227443, .5864073, -2.056313});
        double const tunneling = channel({-142.7664, 42.70741, -2.027365, -.2582097, 21.36094,
            27535.31, -21467.79, 60.34928, -27.43096, 2.676150, -11.28215, 14254.55, -23125.20,
            9.305564, -2.464009, .1985955, 743.06, -1.174242, .7502286, .2358848, 2.937507});
        return direct + tunneling;
    }

    void molecular(detail::RateTemperature const& temperature, double nH, Collision& k) {
        double const t = temperature.kelvin;
        double const x = temperature.logKelvin;
        double const u = t / 300.;
        // Faure et al. (2024), Table 1, H4, H6 and H9. H9 assumes ground-state H2+.
        if (double const w = window(t, detail::attachment); w > 0.) {
            k[6] = std::lerp(k[6], 2.45e-16 * std::pow(u, .846), w);
            k[9] = std::lerp(k[9], 8.93e-10, w);
            k[15] = std::lerp(k[15], 1.89e-7 * std::pow(u, -.442), w);
        }
        // H- associative detachment, Kreckel et al. (2010) Table S1.
        if (t < 2.e5) {
            double const numerator = std::pow(t, .098493) + .32852 * std::pow(t, .55610) +
                2.771e-7 * std::pow(t, 2.1826);
            double const denominator = 1. + 6.191e-3 * std::pow(t, 1.0461) +
                8.9712e-11 * std::pow(t, 3.0424) + 3.2576e-14 * std::pow(t, 3.7741);
            k[7] = std::lerp(1.35e-9 * numerator / denominator, k[7],
                ramp(t, detail::associativeDetachmentEnd, 2.e5));
        }
        // H2+ radiative association, Latif et al. as in Glover (2015) II,
        // eq. (8). Use Grackle's cold continuation around 30 K.
        if (t < 64000.) {
            double const fit = std::pow(10., polynomial(x, {-18.20, -3.194, 1.786, -.2072}));
            double const cold = t < 40. ?
                std::lerp(2.10e-20 * std::pow(t / 30., -.15), fit, ramp(t, 20., 40.)) :
                fit;
            k[8] = std::lerp(cold, k[8], ramp(t, detail::radiativeAssociationEnd, 64000.));
        }
        // H2 + H+ charge transfer, Savin et al. (2004) corrected fit.
        // Hold the polynomial at its endpoints in the blending intervals.
        if (double const w = window(t, detail::chargeTransfer); w > 0.) {
            double const y = std::log(std::clamp(t, 100., 30000.));
            double const p = polynomial(y,
                {-3.3232183e-7, 3.3735382e-7, -1.4491368e-7, 3.4172805e-8, -4.7813720e-9,
                    3.9731542e-10, -1.8171411e-11, 3.5311932e-13});
            k[10] = std::lerp(k[10], p * std::exp(-21237.15 / t), w);
        }
        // Electron and neutral H impact dissociation, Grackle k12 (Trevisan &
        // Tennyson 2002) and k13dd (including dissociative tunneling).
        if (double const w = window(t, detail::electronImpact); w > 0.) {
            k[11] = std::lerp(k[11], 4.4886e-9 * std::pow(t, .109127) * std::exp(-101858. / t), w);
        }
        if (double const w = window(t, detail::neutralImpact); w > 0.) {
            k[12] = std::lerp(k[12], dissociation(t, x, nH), w);
        }
        // H- + H detachment, Glover (2015) II eq. (20), log10(T / 1000 K).
        if (double const w = window(t, detail::detachment); w > 0.) {
            double const p = polynomial(
                x - 3., {-10.911243, 2.0648286, -0.40506856, 0.16462528, -0.10911689, 0.022537886});
            k[14] = std::lerp(k[14], std::pow(10., p), w);
        }
        // Retain Abel's k17 and smooth its small mismatch at 1.719 eV.
        double const ev = temperature.ev;
        if (ev > 1.70 && ev < 1.74) {
            k[16] = std::lerp(2.291e-10 * std::pow(ev, -.4),
                8.4258e-10 * std::pow(ev, -1.4) * std::exp(-1.301 / ev), ramp(ev, 1.70, 1.74));
        }
        // H2+ dissociative recombination, Hassaine et al. (2025) eq. (10),
        // Table 2, vibrational ground state with thermal rotational populations.
        if (t < 8000.) {
            double const dr = 1.e-8 *
                (3.94566 * std::pow(u, -.890737) * std::exp(-5.6937 / t) -
                    3.29071 * std::pow(u, -1.36802) * std::exp(-55.7766 / t));
            k[17] = std::lerp(dr, k[17], ramp(t, detail::dissociativeRecombinationEnd, 8000.));
        }
    }

    void deuterium(double t, double x, Rates& result) {
        auto& k = result.deuterium;
        // D/H exchange, Faure et al. (2024) D4, D3, D5 and D6. Continue the
        // cold fits below 10 K. Use Grackle's high-temperature rates above the fits.
        double const w = ramp(t, 1.e4, 2.e4);
        k[1] = 2.18e-9 * std::pow(t / 300., .355);
        k[0] = k[1] * std::exp(-43. / t);
        if (w > 0.) {
            // Savin (2002). Continue the hot power law above 2e5 K to keep k50 positive.
            double const y = std::min(t, 2.e5);
            double const f =
                2.e-10 * std::pow(y, .402) * std::exp(-37.1 / y) - 3.31e-17 * std::pow(y, 1.48);
            double const r =
                2.06e-10 * std::pow(t, .396) * std::exp(-33. / t) + 2.03e-9 * std::pow(t, -.332);
            k[0] = std::lerp(k[0], t == y ? f : f * std::pow(t / y, .402), w);
            k[1] = std::lerp(k[1], r, w);
        }
        k[2] = std::lerp(1.5e-9, 1.609e-9, w);
        k[3] = std::lerp(
            8.57e-10 * std::exp(-405. / t), 1.1e-9 * std::exp(-488. / t), ramp(t, 3000., 6000.));

        // Neutral exchange, Grackle k54 and k55 (Smith et al. 2017, Table 5).
        // Freeze k55 at 100 K below its range to avoid divergence at low T.
        k[4] = 3.17e-10 * std::exp(-5207. / t);
        if (t < 2000.) {
            double const p =
                polynomial(x, {-56.4737, 5.88886, 7.19692, 2.25069, -2.16903, .317887});
            k[4] = std::lerp(std::pow(10., p), k[4], ramp(t, 1800., 2000.));
        }
        double const bounded = std::max(t, 100.);
        k[5] = 5.25e-11 * std::exp((-4430. + 173900. / bounded) / bounded);
        // Grackle k56, negligible isotope effect for associative detachment.
        k[6] = result.base.collision[7];
    }
}    // namespace

Rates rates(double kelvin, Densities const& n, PhotoRates const& photo) {
    for (double const d : n) {
        if (!(d >= 0. && std::isfinite(d))) {
            throw std::invalid_argument("Abel number densities must be finite and nonnegative");
        }
    }
    detail::checkPhoto(photo);
    return ratesForStage(kelvin, n, photo);
}

Rates ratesForStage(double kelvin, Densities const& n, PhotoRates const& photo) {
    Rates result;
    detail::RateTemperature const temperature(kelvin);
    result.base = detail::baseRates(temperature, photo, false);
    double const t = kelvin;
    double const root = temperature.root;
    atomic(t, root, result.base.collision);
    molecular(temperature, n[H], result.base.collision);
    deuterium(t, temperature.logKelvin, result);

    // H and H2 as third body, respectively, in cm^6/s. Grackle k22 (Forrey
    // 2013, extrapolated outside 300-10000 K) and k21 (Cohen & Westberg 1983).
    result.threeH = 6.e-32 / std::sqrt(root) + 2.e-31 / root;
    result.threeH2 = 2.8e-31 * std::pow(t, -.6);
    // Neutral impact ionization of H, Grackle k57/58. Smooth the 3000 K cutoff.
    if (t > 3000.) {
        double const threshold = std::exp(-157800. / t) * ramp(t, 3000., 3300.);
        result.ionizeH = 1.2e-17 * std::pow(t, 1.2) * threshold;
        result.ionizeHe = 1.75e-17 * std::pow(t, 1.3) * threshold;
    }
    // Optically thin HD to H2 rate ratio (Wolcott-Green & Haiman 2011, eq. 7).
    result.hdDissociation = (1.55 / 1.39) * photo[7];
    return result;
}
}    // namespace abel::modern
