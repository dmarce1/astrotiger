// Optically thin molecular cooling for primordial gas, in cgs.
#include <algorithm>
#include <cmath>
#include <cstddef>

#include "abel_modern.hpp"

namespace abel::modern {
namespace {
    // Base-ten polynomial fits, with the constant coefficient first.
    template <std::size_t N>
    double fit(double x, double const (&a)[N]) {
        double y = a[N - 1];
        for (std::size_t i = N - 1; i > 0; --i)
            y = y * x + a[i - 1];
        return std::pow(10., y);
    }

    // Low-density power per H2 molecule (erg/s). Glover & Abel (2008),
    // Table 8, for a 3:1 ortho/para mixture, with the updates in Grackle
    // src/clib/rate_functions.c (GAHI option 1, GAH2, GAHe, GAHp and GAel).
    double hydrogenLow(Densities const& n, double t, double x) {
        double low = n[H2] * fit(x, {-23.962112, 2.09433740, -0.77151436,
            0.43693353, -0.14913216, -0.033638326});
        if (n[He] > 0.)
            low += n[He] * fit(x, {-23.689237, 2.1892372, -0.81520438,
                0.29036281, -0.16596184, 0.19191375});
        // Glover (2015), Eq. A3, 10 to 10^4 K.
        if (n[Hp] > 0.)
            low += n[Hp] * fit(x, {-22.089523, 1.5714711, 0.015391166,
                -0.23619985, -0.51002221, 0.32168730});
        if (t < 100.)
            return low;

        // H collisions use Lique (2015) data from 100 to 5000 K, extended
        // to 10^4 K in Grackle with fixed de-excitation rates above 5000 K.
        if (n[H] > 0.)
            low += n[H] * fit(x, {-24.07950609, 4.54182810, -2.40206896,
                -0.75355292, 4.69258178, -2.79573574, -3.14766075, 2.50751333});
        // Glover (2015), Eqs. A1 and A2.
        if (n[electron] > 0.) {
            double const e = t < 500. ?
                fit(x, {-21.928796, 16.815730, 96.743155, 343.19180, 734.71651,
                    983.67576, 801.81247, 364.14446, 70.609154}) :
                fit(x, {-22.921189, 1.6802758, 0.93310622, 4.0406627, -4.7274036,
                    -8.8077017, 8.9167183, 6.4380698, -6.3701156});
            low += n[electron] * e;
        }
        return low;
    }

    // Interpolate per molecule from the dilute limit to LTE, then multiply
    // by the density of emitters. These fits omit line trapping.
    Lines emission(Densities const& n, double kelvin) {
        double const t = std::clamp(kelvin, 10., 3.e4);
        double const x = std::log10(t / 1000.);
        Lines q{};
        if (n[H2] > 0.) {
            // Grackle H2LTE. Hold all H2 fits at their 10^4 K endpoint.
            double const u = std::min(x, 1.);
            double const low = hydrogenLow(n, t, u);
            double const lte = t < 100. ?
                7.e-27 * t * std::sqrt(t) * std::exp(-512. / t) :
                fit(u, {-20.584225, 5.0194035, -1.5738805, -4.7155769, 2.4714161,
                    5.4710750, -3.9467356, -2.2148338, 1.8161874});
            q.hydrogen = n[H2] * (low / (1. + low / lte));
        }
        if (n[HD] > 0. && n[H] > 0.) {
            // Grackle HDlow uses H collisions (Wrathmall et al. 2007) up
            // to 6000 K. HDlte (Coppola et al. 2011) uses log10(T in K).
            constexpr double logSix = 0.7781512503836436;
            double const low = n[H] * fit(std::min(x, logSix),
                {-23.175780, 1.5035261, 0.40871403, 0.17849311, -0.077291388, 0.10031326});
            double const lte = fit(x + 3.,
                {-55.5725, 56.649, -37.9102, 12.698, -2.02424, 0.122393});
            q.deuterium = n[HD] * (low / (1. + low / lte));
        }
        // Continue below 10 K with the lowest line's Boltzmann factor,
        // normalized at the fit boundary, so emission still falls toward zero.
        if (kelvin < 10.) {
            double const hd = std::exp(128. * (0.1 - 1. / kelvin));
            double const hdSquared = hd * hd;    // E(H2)/k = 512 K = 4 E(HD)/k
            q.hydrogen *= hdSquared * hdSquared;
            q.deuterium *= hd;
        }
        return q;
    }
}    // namespace

Lines lineCooling(Densities const& n, double kelvin, double redshift) {
    // Apply the CMB correction at fixed composition (Smith et al. 2017,
    // Eq. 15). A negative result represents heating by the background.
    double const cmb = 2.73 * (1. + redshift);
    if (kelvin == cmb || (n[H2] == 0. && (n[HD] == 0. || n[H] == 0.)))
        return {};
    Lines const gas = emission(n, kelvin);
    Lines const background = emission(n, cmb);
    return {gas.hydrogen - background.hydrogen, gas.deuterium - background.deuterium};
}

double thermalization(Densities const& n, double kelvin) {
    // Omukai (2000), arXiv Eq. 25. Use number densities directly so the
    // collisional fraction 1/(1 + n_cr/n) remains defined in vacuum.
    double const x = 400. / kelvin;
    double const collisions = 1.6 * n[H] * std::exp(-x * x) +
        1.4 * n[H2] * std::exp(-12000. / (kelvin + 1200.));
    return collisions / (collisions + 1.e6 / std::sqrt(kelvin));
}

}    // namespace abel::modern
