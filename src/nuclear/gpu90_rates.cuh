// The direct, inverse and screened rates of net90, in its one-based indexing.
// Temperatures are in K. As in the Fortran integrator, deff and dl include
// the density factors but no factors from reactant molar fractions.
#pragma once

#include <cmath>

#include <helmholtz/device.hpp>

#include "physical_constants.hpp"
#include "gpu90_data.cuh"

namespace nuclear::gpu90 {
namespace detailRates {

inline constexpr double third = 1. / 3.;
inline constexpr double fiveSixths = 5. / 6.;

HELMHOLTZ_HD inline double square(double x) {
    return x * x;
}

// The FFN capture table stores the two rates, both loss terms and their
// partial derivatives. Interpolate each column using the same log coordinates.
HELMHOLTZ_HD inline int lowerBin(double const* axis, int n, double x) {
    int lo = 1, hi = n;
    while (hi > lo + 1) {
        int const mid = (lo + hi) / 2;
        if (x < axis[mid])
            hi = mid;
        else
            lo = mid;
    }
    return lo;
}

HELMHOLTZ_HD inline void captures(Data const& d, double temp, double rho, double ye, Rates& r) {
    double const x = std::log10(temp), y = std::log10(rho * ye);
    int const t = lowerBin(d.logtemp_rates, 41, x);
    int const n = lowerBin(d.logrhoYe_rates, 51, y);
    double const x1 = d.logtemp_rates[t], x2 = d.logtemp_rates[t + 1];
    double const y1 = d.logrhoYe_rates[n], y2 = d.logrhoYe_rates[n + 1];
    int const row = (t - 1) * 51 + n;
    double values[13];
    for (int j = 1; j <= 12; ++j) {
        values[j] = (d.data_rate[row][j] * (x2 - x) * (y2 - y) +
                        d.data_rate[row + 51][j] * (x - x1) * (y2 - y) +
                        d.data_rate[row + 1][j] * (x2 - x) * (y - y1) +
                        d.data_rate[row + 52][j] * (x - x1) * (y - y1)) /
            ((x2 - x1) * (y2 - y1));
    }
    r.effe = values[1];
    r.deffe = values[2];
    r.deffedYe = values[3] * rho;
    r.Eneutr = values[4];
    r.dEneutr = values[5];
    r.dEneutrdYe = values[6] * rho;
    r.effp = values[7];
    r.deffp = values[8];
    r.deffpdYe = values[9] * rho;
    r.Eaneutr = values[10];
    r.dEaneutr = values[11];
    r.dEaneutrdYe = values[12] * rho;
}

// Thresholds of the piecewise constant nuclear partition functions (in GK).
HELMHOLTZ_HD inline int partitionBin(double t) {
    if (t < .2)
        return t < .15 ? 1 : 2;
    if (t < 1.)
        return 3 + (t >= .3) + (t >= .4) + (t >= .5) + (t >= .6) + (t >= .7) +
            (t >= .8) + (t >= .9);
    if (t < 5.)
        return 9 + int(2. * t);
    return t < 10. ? 14 + int(t) : 24;
}

HELMHOLTZ_HD inline bool photodisintegration(int i) {
    return i <= 137 || i == 159 || i == 160;
}

// RT00 fits. Evaluate the two directions together so each coefficient and
// temperature derivative lives only as long as the current reaction.
HELMHOLTZ_HD inline void fittedRates(Data const& d, double temp, Rates& r) {
    double const t = temp / 1.e9;
    int const k = partitionBin(t);
    double const t13 = std::pow(t, third), t23 = t13 * t13, t53 = std::pow(t, 5. * third);
    double const inv = 1. / t, inv2 = inv * inv, inv13 = 1. / t13, inv23 = inv13 * inv13;
    double const inv43 = inv23 * inv23, logT = std::log(t);
    double const qScale = 11.6045 * inv, dqScale = qScale * inv * 1.e-9;
    double const photoLog = 1.5 * logT, photoSlope = 1.5e-9 * inv;
    for (int i = 8; i <= 161; ++i) {
        auto const& a = d.fit[i];
        // Keep the fit terms in tabulated order. Only the individual
        // multiply-adds in the exponent and its derivative are fused.
        double exponent = std::fma(a[3], inv13, a[2] * inv);
        exponent = std::fma(a[4], t13, exponent);
        exponent = std::fma(a[5], t, exponent);
        exponent = std::fma(a[6], t53, exponent);
        exponent = std::fma(a[7], logT, exponent);
        double powers = std::fma(a[4], inv23, -a[3] * inv43);
        powers = std::fma(5. * a[6], t23, powers);
        double const slope = std::fma(a[7], inv, std::fma(powers, third, -a[2] * inv2) + a[5]) * 1.e-9;
        bool const photo = photodisintegration(i);
        double const part = i >= 160 ? 1. : d.choose[d.target[i]][k] / d.choose[d.final[i]][k];
        double const direct = std::exp(a[1] + exponent);
        double const dDirect = direct * slope;
        double const inverse = part * std::exp(a[8] + exponent - qScale * d.q[i] +
            (photo ? photoLog : 0.));
        double const dInverse = inverse * (slope + dqScale * d.q[i] +
            (photo ? photoSlope : 0.));
        // These fits were tabulated for the opposite direction.
        bool const flip = (i >= 138 && i <= 154) || i == 157 || i == 158;
        r.eff[i] = flip ? inverse : direct;
        r.deff[i] = flip ? dInverse : dDirect;
        r.l[i] = flip ? direct : inverse;
        r.dl[i] = flip ? dDirect : dInverse;
    }
}

// WWFHZ78 special reactions. The reference caps the fit temperature at
// 10 GK, while the reverse alpha rates still depend on the actual temperature.
HELMHOLTZ_HD inline void lightRates(double temp, Rates& r) {
    double const actual = temp * 1.e-9;
    double const t = actual < 10. ? actual : 10.;
    double const t2 = t * t, t3 = t2 * t, t5 = t2 * t3;
    double const t13 = std::pow(t, third), t23 = t13 * t13, t43 = t * t13, t53 = t * t23;
    double const inv = 1. / t, inv13 = 1. / t13, inv23 = 1. / t23;
    double const inv32 = 1. / (t * std::sqrt(t));
    double const actualInv = 1. / actual, actual32 = t * std::sqrt(actual);
    r.l[1] = r.l[2] = r.l[3] = r.l[4] = r.eff[4] = 0.;

    // Triple alpha via Be-8.
    double const be = 7.40e5 * inv32 * std::exp(-1.0663 * inv) +
        4.164e9 * inv23 * std::exp(-13.49 * inv13 - t2 / .009604) *
            (1. + .031 * t13 + 8.009 * t23 + 1.732 * t + 49.883 * t43 + 27.426 * t53);
    double const carbon = 130. * inv32 * std::exp(-3.3364 * inv) +
        2.510e7 * inv23 * std::exp(-23.57 * inv13 - t2 / .055225) *
            (1. + .018 * t13 + 5.249 * t23 + .650 * t + 19.176 * t43 + 6.034 * t53);
    double triple = 2.90e-16 * (be * carbon);
    if (t <= .08)
        triple *= .01 + .2 * (1. + 4. * std::exp(-std::pow(.025 * inv, 3.263))) /
            (1. + 4. * std::exp(-std::pow(t / .025, 9.227)));
    r.eff[5] = triple + .1 * 1.35e-7 * inv32 * std::exp(-24.811 * inv);
    r.l[5] = 2.e20 * std::exp(-84.426375 * inv) * t3 * r.eff[5];

    // C+C, C+O and O+O.
    double const cc = t / (1. + .0396 * t);
    r.eff[1] = 4.27e26 * std::pow(cc, fiveSixths) * inv32 *
        std::exp(-84.165 / std::pow(cc, third) - 2.12e-3 * t3);
    r.eff[2] = 0.;
    if (t >= .5) {
        double const co = t / (1. + .055 * t);
        double const co13 = std::pow(co, third);
        r.eff[2] = 1.72e31 * std::pow(co, fiveSixths) * inv32 * std::exp(-106.594 / co13) /
            (std::exp(-.18 * square(co)) + 1.06e-3 * std::exp(2.562 * square(co13)));
    }
    r.eff[3] = 7.10e36 * inv23 * std::exp(-135.93 * inv13 - .629 * t23 - .445 * t43 + .0103 * t2);

    // Alpha capture on C-12 and O-16.
    r.eff[6] = 1.04e8 / (t2 * square(1. + .0489 * inv23)) *
            std::exp(-32.120 * inv13 - t2 / 12.222016) +
        1.76e8 / (t2 * square(1. + .2654 * inv23)) * std::exp(-32.120 * inv13) +
        1.25e3 * inv32 * std::exp(-27.499 * inv) + 1.43e-2 * t5 * std::exp(-15.541 * inv);
    r.l[6] = r.eff[6] * 5.13e10 * actual32 * std::exp(-83.11501 * actualInv);
    r.eff[7] = 9.37e9 * inv23 * std::exp(-39.757 * inv13 - t2 / 2.515396) +
        62.1 * inv32 * std::exp(-10.297 * inv) + 538. * inv32 * std::exp(-12.226 * inv) +
        13. * t2 * std::exp(-20.093 * inv);
    r.l[7] = r.eff[7] * 5.65e10 * actual32 * std::exp(-54.93807 * actualInv);
}

// net90's deffcalc uses the uncapped temperature and its own fit constants,
// including 84.424035 for the C-12 reverse slope. Keep them distinct from
// lightRates to reproduce the temperature column of the reference Jacobian.
HELMHOLTZ_HD inline void lightDerivatives(double temp, Rates& r) {
    double const t = temp * 1.e-9, t2 = t * t, t3 = t2 * t, t4 = t3 * t, t5 = t4 * t;
    double const t12 = std::sqrt(t), t13 = std::pow(t, third), t23 = t13 * t13;
    double const t32 = t * t12, t43 = t * t13, t53 = t * t23;
    double const inv = 1. / t, inv2 = inv * inv;
    double const inv13 = 1. / t13, inv23 = 1. / t23, inv32 = 1. / t32;
    double const inv43 = 1. / t43, inv52 = 1. / (t * t32), inv53 = 1. / t53;
    r.dl[1] = r.dl[2] = r.dl[3] = r.dl[4] = r.deff[4] = 0.;
    {
        double const b = std::exp(-1.0663 * inv);
        double const c = std::exp(-13.49 * inv13 - t2 * 104.123282);
        double const d = 1. + .031 * t13 + 8.009 * t23 + 1.732 * t + 49.883 * t43 + 27.426 * t53;
        double const e = std::exp(-3.3364 * inv);
        double const f = std::exp(-23.57 * inv13 - 18.10774106 * t2);
        double const g = 1. + .018 * t13 + 5.249 * t23 + .650 * t + 19.176 * t43 + 6.034 * t53;
        double const db = 1.0663 * inv2;
        double const dc = inv43 * 13.49 / 3. - 208.246564 * t;
        double const dd = (inv23 * .031 + inv13 * 16.018 + 5.196 + t13 * 199.532 + t23 * 137.13) / 3.;
        double const de = 3.3364 * inv2;
        double const df = inv43 * 23.57 / 3. - 36.21548212 * t;
        double const dg = (inv23 * .018 + inv13 * 10.498 + 1.950 + t13 * 76.704 + t23 * 30.17) / 3.;
        double const be = 7.4e5 * inv32 * b + 4.164e9 * inv23 * d * c;
        double const carbon = 130. * inv32 * e + 2.510e7 * inv23 * g * f;
        double const dBe = b * (-1.11e6 * inv52 + 7.4e5 * inv32 * db) +
            4.164e9 * c * (-inv53 * d * 2. / 3. + inv23 * dc * d + inv23 * dd);
        double const dCarbon = e * (-195. * inv52 + 130. * inv32 * de) +
            2.510e7 * f * (-2. * inv53 * g / 3. + inv23 * df * g + inv23 * dg);
        r.deff[5] = 2.90e-16 * (dBe * carbon + be * dCarbon) +
            1.35e-8 * std::exp(-24.811 * inv) * (-1.5 * inv52 + inv32 * (24.811 * inv2));
    }
    r.dl[5] = 2.e20 * std::exp(-84.424035 * inv) * t3 *
        (84.424035 * inv2 * r.eff[5] + 3. * inv * r.eff[5] + r.deff[5]);
    {
        double const b = square(1. + .0489 * inv23);
        double const c = -32.120 * inv13 - square(t / 3.496);
        double const d = square(1. + .2654 * inv23);
        double const db = -(2. + .0978 * inv23) * (.0326 * inv53);
        double const dc = 32.120 * inv43 / 3. - 2. * t / square(3.496);
        double const dd = -(2. + .5308 * inv23) * (.5308 * inv53 / 3.);
        r.deff[6] = 1.04e8 * std::exp(c) * inv2 * (-2. * inv + dc - db / b) / b +
            1.76e8 * std::exp(-32.120 * inv13) * inv2 * (-2. * inv + 32.120 * inv43 / 3. - dd / d) / d +
            1.25e3 * std::exp(-27.499 * inv) * (-1.5 * inv52 + 27.499 * inv2 * inv32) +
            1.43e-2 * std::exp(-15.541 * inv) * (5. * t4 + 15.541 * inv2 * t5);
    }
    r.dl[6] = 5.13e10 * std::exp(-83.11501 * inv) *
        (r.deff[6] * t32 + r.eff[6] * 1.5 * t12 + r.eff[6] * t32 * (83.11501 * inv2));
    r.deff[7] = 9.37e9 * std::exp(-39.757 * inv13 - square(t / 1.586)) *
            (-inv53 * 2. / 3. + inv23 * (39.757 * inv43 / 3. - 2. * t / square(1.586))) +
        62.1 * std::exp(-10.297 * inv) * (-1.5 * inv52 + inv32 * (10.297 * inv2)) +
        538. * std::exp(-12.226 * inv) * (-1.5 * inv52 + inv32 * (12.226 * inv2)) +
        13. * std::exp(-20.093 * inv) * (2. * t + t2 * (20.093 * inv2));
    r.dl[7] = 5.65e10 * std::exp(-54.93807 * inv) *
        (r.deff[7] * t32 + 1.5 * r.eff[7] * t12 + r.eff[7] * t32 * (54.93807 * inv2));
    {
        double const a = t / (1. + .0396 * t), a56 = std::pow(a, fiveSixths);
        double const b = -84.165 * std::pow(a, -third) - 2.12e-3 * t3;
        double const da = a * a * inv2;
        double const db = 28.055 * da * std::pow(a, -4. / 3.) - 6.36e-3 * t2;
        r.deff[1] = 4.27e26 * inv32 * std::exp(b) *
            (std::pow(a, -1. / 6.) * da * fiveSixths - 1.5 * a56 * inv + a56 * db);
    }
    r.deff[2] = 0.;
    if (t >= .5) {
        double const a = t / (1. + .055 * t), a56 = std::pow(a, fiveSixths);
        double const b = -106.594 * std::pow(a, -third);
        double const c = std::exp(-.18 * a * a), d = std::exp(2.562 * std::pow(a, 2. / 3.));
        double const val = c + 1.06e-3 * d;
        double const da = a * a * inv2;
        double const db = 106.594 * std::pow(a, -4. / 3.) * da / 3.;
        double const dc = -.36 * a * da, dd = 1.708 * da * std::pow(a, -third);
        double const slope = (dc * c + 1.06e-3 * dd * d) / val;
        r.deff[2] = 1.72e31 * inv32 * (std::pow(a, -1. / 6.) * da * fiveSixths -
            1.5 * a56 * inv + a56 * (db - slope)) * std::exp(b) / val;
    }
    double const exponent = -135.93 * inv13 - .629 * t23 - .445 * t43 + .0103 * t2;
    double const slope = 45.31 * inv43 - .629 * inv13 * 2. / 3. - .445 * t13 * 4. / 3. + .0206 * t;
    r.deff[3] = 7.10e36 * std::exp(exponent) * inv23 * (-inv * 2. / 3. + slope);
    for (int i = 1; i <= 7; ++i) {
        r.deff[i] /= 1.e9;
        r.dl[i] /= 1.e9;
    }
}

// Coulomb corrections depend on charge alone at a given (rho, T, Ye).
// Evaluate each charge once for the proton through zinc. For charge zero
// both the screening potential and the energy correction vanish.
HELMHOLTZ_HD inline void screen(Data const& d, double temp, double rho, double ye,
    Rates& r, double* coulomb) {
    constexpr double pi = PhysicalConstants::pi<double>();
    constexpr double na = PhysicalConstants::avogadro<double>();
    constexpr double kb = PhysicalConstants::boltzmann<double>();
    constexpr double chargeSquared = PhysicalConstants::elementaryChargeSquared<double>();
    double const ne = rho * na * ye;
    double const radius = std::pow(3. / (4. * pi * ne), third);
    double const scale = chargeSquared / (kb * temp * radius);
    double mu[31], energy[31];
    mu[0] = energy[0] = 0.;
    for (int z = 1; z <= 30; ++z) {
        double const gamma = scale * std::pow(double(z), 5. / 3.);
        double const root = std::sqrt(gamma);
        if (gamma <= 1.) {
            double const correction = std::pow(gamma, 1.9885) * .29561;
            mu[z] = -(1. / std::sqrt(3.)) * gamma * root + correction / 1.9885;
            energy[z] = -.5 * std::sqrt(3.) * std::pow(gamma, 1.5) + correction;
        } else {
            double const root4 = std::sqrt(root);
            mu[z] = -.898004 * gamma + 4. * (.96786 * root4 - .220703 / root4) -
                .86097 * std::log(gamma) - 2.520058332;
            energy[z] = -.898004 * gamma + .96786 * std::pow(gamma, .25) + .220703 / root4 - .86097;
        }
    }
    for (int i = 2; i <= 91; ++i)
        coulomb[i] = energy[int(d.z[i])];

    for (int i = 1; i <= 161; ++i) {
        double delta;
        if (i == 1) {
            // For C+C and O+O, screen formation of the excited nucleus
            // before it decays into either of the two exit channels.
            delta = 2. * mu[6] - mu[12];
        } else if (i == 3) {
            delta = 2. * mu[8] - mu[16];
        } else if (i == 4) {
            continue;    // Unused slot.
        } else {
            delta = mu[int(d.z[d.target1[i]])] + mu[int(d.z[d.target2[i]])] -
                (mu[int(d.z[d.final1[i]])] + mu[int(d.z[d.final2[i]])]);
            if (i == 5)
                delta += mu[2];    // Third helium nucleus.
        }

        double const factor = std::exp(delta);
        double forward = r.eff[i] * rho;
        double derivative = r.deff[i] * rho;
        if (i == 5) {
            forward *= rho;
            derivative *= rho;
        }
        r.eff[i] = forward * factor;
        r.deff[i] = derivative * factor - 2. * r.eff[i] * delta / temp;
        if (!photodisintegration(i)) {
            r.l[i] = r.l[i] * rho * factor;
            r.dl[i] = r.dl[i] * rho * factor - 2. * r.l[i] * delta / temp;
        }
    }
}

}    // namespace detailRates

HELMHOLTZ_HD inline void ratesAt(Data const& d, double temp, double rho, double ye,
    Rates& r, double* coulomb) {
    detailRates::lightRates(temp, r);
    detailRates::lightDerivatives(temp, r);
    detailRates::fittedRates(d, temp, r);
    detailRates::captures(d, temp, rho, ye, r);
    detailRates::screen(d, temp, rho, ye, r, coulomb);
}

}    // namespace nuclear::gpu90
