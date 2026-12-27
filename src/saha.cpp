// F. X. Timmes's multistage Saha model coupled to the HELM electron table.
// See https://cococubed.com/code_pages/eos_ionize.shtml (public_ionization.f).
#include <algorithm>
#include <array>
#include <cmath>
#include <numbers>

#include <helmholtz/device.hpp>

#include "saha.hpp"
#include "saha_data.hpp"

namespace stellar_eos {
namespace {

    // Retain the CGS constants used for the ionization thresholds and Coulomb fit.
    constexpr double k = 1.380658e-16, avo = 6.0221367e23, ev = 1.602e-12, qe = 4.8032068e-10;
    constexpr double densityScale = 0.1;
    constexpr double diluteMaxTemperature = 5e7;

    // dEta is the derivative with respect to eta - rho/densityScale.
    // Molecular mass action adds an independent density dependence.
    struct Moment {
        double value = 0, dEta = 0, dLogT = 0, dLogRho = 0;

        void add(double valueIn, double logEta, double logT) {
            value += valueIn;
            dEta += valueIn * logEta;
            dLogT += valueIn * logT;
        }

        void accumulate(Moment const& sum, Moment const& norm, double scale) {
            double const mean = sum.value / norm.value;
            value += scale * mean;
            dEta += scale * ((sum.dEta - mean * norm.dEta) / norm.value);
            dLogT += scale * ((sum.dLogT - mean * norm.dLogT) / norm.value);
        }
    };

    // Dunham expansion of the H2 ground electronic state in cm^-1.
    // Popovas & Jorgensen (2016), Table 2 and eqs. 36-39:
    // https://arxiv.org/pdf/1607.04479#page=15
    constexpr double term(int v, int j, double scale) {
        constexpr double coefficients[7][7] = {
            {0, 60.8994, -0.0464547, 0.000046066, -4.44761e-8, 2.89037e-11, -8.51258e-15},
            {4408.97, -3.22767, 0.00251022, -0.00000285502, 2.15163e-9, -7.60784e-13},
            {-127.648, 0.165697, -0.000458971, 5.036e-7, -2.1465e-10},
            {2.90163, -0.031327, 0.0000661024, -4.15522e-8},
            {-0.302736, 0.00278106, -0.00000345438},
            {0.0175198, -0.000105554},
            {-0.000606749}};
        // Dunham Y_ij scales as reduced mass to the power -(i/2+j).
        // Scale the two arguments once, keeping the H2 fit unchanged.
        double const rotation = j * (j + 1) * scale * scale;
        double value = 0;
        for (int i = 6; i >= 0; --i) {
            double rotational = 0;
            for (int m = 6 - i; m >= 0; --m)
                rotational = rotational * rotation + coefficients[i][m];
            value = value * ((v + 0.5) * scale) + rotational;
        }
        return value;
    }

    constexpr double planck = 6.62607015e-27, hc = planck * 2.99792458e10 / k;
    constexpr double protium = 1.00782503223, deuterium = 2.01410177812;

    // Nuclear spin weights divided by the product of the two free spins.
    // Preserve the H2 energy zero. HD and D2 thresholds are from
    // Puchalski et al. (2019), Table IV, https://arxiv.org/pdf/1909.01985#page=6
    struct Pair {
        double reducedMass, binding;    // u and kelvins
        int even, odd, divisor;
    };
    constexpr Pair hh{protium / 2, 4.478007 * 1.602176634e-12 / k, 1, 3, 4};
    constexpr Pair hd{protium * deuterium / (protium + deuterium), 36405.782477 * hc, 1, 1, 1};
    constexpr Pair dd{deuterium / 2, 36748.362342 * hc, 2, 1, 3};

    // Generate bound, increasing levels only. sqrt is not constexpr in C++23.
    template <Pair const& pair>
    constexpr auto levels = [] {
        constexpr auto enumerate = [](auto add) {
            double scale = 1;
            for (int i = 0; i < 6; ++i)
                scale = 0.5 * (scale + (hh.reducedMass / pair.reducedMass) / scale);
            double const ground = term(0, 0, scale);
            int count = 0;
            for (int v = 0; ; ++v) {
                if (v && term(v, 0, scale) <= term(v - 1, 0, scale))
                    return count;
                double previous = -1;
                for (int j = 0; ; ++j) {
                    double const level = hc * (term(v, j, scale) - ground);
                    if (level >= pair.binding || level <= previous)
                        break;
                    add(count++, level, (2 * j + 1) * (j % 2 ? pair.odd : pair.even));
                    previous = level;
                }
                if (previous < 0)
                    return count;
            }
        };
        constexpr int n = enumerate([](int, double, int) {});
        struct Spectrum {
            std::array<double, n> energy;
            std::array<unsigned char, n> weight;
        } result{};
        enumerate([&](int i, double e, int g) {
            if (g > 255)
                throw "Molecular spin weight overflow";
            result.energy[i] = e;
            result.weight[i] = g;
        });
        return result;
    }();

    // A + B <-> AB. Evaluate each partition sum once per temperature,
    // outside the charge solve. Barklem & Collet (2016), eq. 7.
    struct Molecule {
        double association = 0;    // rho N_A / K, K = n(A) n(B) / n(AB)
        double gap = 0;            // T d ln K / d ln T, in kelvins
        double cv = 0;             // Internal heat capacity / k
    };

    template <Pair const& pair>
    Molecule molecule(double rho, double t) {
        auto const& spectrum = levels<pair>;
        double partition = 0, first = 0, second = 0;
        for (std::size_t i = 0; i < spectrum.energy.size(); ++i) {
            double const level = spectrum.energy[i];
            double const weight = spectrum.weight[i] * std::exp(-level / t);
            partition += weight;
            first += weight * level;
            second += weight * level * level;
        }
        double const excitation = first / partition;
        double const cv = (second / partition - excitation * excitation) / (t * t);
        constexpr double reduced = pair.reducedMass / avo;
        double const scale = 2 * std::numbers::pi * reduced * k * t / (planck * planck);
        double const equilibrium = 4 * scale * std::sqrt(scale) * std::exp(-pair.binding / t) /
            (partition / pair.divisor);
        return {rho * avo / equilibrium, pair.binding - excitation + 1.5 * t, cv};
    }

    struct Hydrogen {
        double h = 0, d = 0;    // Nuclei per unit mass in u, including ions
        Molecule h2, hdGas, d2;

        Hydrogen(SahaMixture const& mix, double rho, double t) {
            if (!mix.sahaH2)
                return;
            for (auto const& n : mix.fixed)
                if (n.charge == 1)
                    (mix.sahaDeuterium && std::round(n.mass) == 2 ? d : h) += n.fraction / n.mass;
            for (auto const& n : mix.local)
                if (n.charge == 1)
                    (mix.sahaDeuterium && n.deuterium ? d : h) += n.number;
            if (h > 0)
                h2 = molecule<hh>(rho, t);
            if (d > 0) {
                d2 = molecule<dd>(rho, t);
                if (h > 0)
                    hdGas = molecule<hd>(rho, t);
            }
        }

        double abundance() const {
            return h + d;
        }
    };

    struct Equilibrium {
        Moment charge, energy;
        Moment h2, hdGas, d2;    // Molecules per unit mass in u
        double freeH = 1, freeD = 1;    // Unbound fractions, including ions
        bool valid = true;
    };

    // Free fractions x,y solve x + aa x^2 + ab xy = y + bb y^2 + ba xy = 1.
    // Eliminate the rarer isotope y by its stable quadratic root. The
    // remaining residual increases monotonically and starts at an upper
    // bound (the single-isotope solution). No subtraction of trace HD.
    bool freeFractions(double aa, double ab, double bb, double ba, double& x, double& y) {
        x = 2 / (1 + std::sqrt(1 + 4 * aa));
        if (ab == 0 && ba == 0) {
            y = 2 / (1 + std::sqrt(1 + 4 * bb));
            return true;
        }
        double low = 0, high = x;
        for (int i = 0; i < 56; ++i) {
            double const linear = 1 + ba * x;
            double const root = std::sqrt(linear * linear + 4 * bb);
            y = 2 / (linear + root);
            double const residual = x * (1 + aa * x + ab * y) - 1;
            if (std::abs(residual) <= 2e-15)
                return true;
            (residual > 0 ? high : low) = x;
            double const slope = 1 + 2 * aa * x + ab * y * (1 - ba * x / root);
            double const next = x - residual / slope;
            x = next > low && next < high ? next : 0.5 * (low + high);
        }
        return false;
    }

    void hydrogenPopulations(Hydrogen const& gas, double t, double abar, double neutralWeight,
        double logEta, double logT, Equilibrium& result) {
        // Both isotopes share the Z=1 atomic ladder. Only neutral atoms bind.
        double const p = 1 / (1 + neutralWeight);
        double const a = neutralWeight * p;
        double const aa = 2 * gas.h2.association * gas.h * a * a;
        double const bb = 2 * gas.d2.association * gas.d * a * a;
        double const ab = gas.hdGas.association * gas.d * a * a;
        double const ba = gas.hdGas.association * gas.h * a * a;
        auto& x = result.freeH;
        auto& y = result.freeD;
        result.valid = gas.h >= gas.d ? freeFractions(aa, ab, bb, ba, x, y) :
                                        freeFractions(bb, ba, aa, ab, y, x);
        if (!result.valid)
            return;

        // Fractions of each isotope bound in like and unlike pairs.
        double const h2 = aa * x * x, d2 = bb * y * y;
        double const hInHD = ab * x * y, dInHD = ba * x * y;

        // Differentiate the two conservation equations in log x and log y.
        // Density and eta both scale all three association coefficients.
        double const det = (1 + h2) * (1 + d2) - hInHD * dInHD;
        auto const response = [&](double h, double mixed, double d) {
            double const u = h2 * h + hInHD * mixed;
            double const v = d2 * d + dInHD * mixed;
            return std::array{(hInHD * v - (1 + d2) * u) / det,
                (dInHD * u - (1 + h2) * v) / det};
        };
        auto const [xr, yr] = response(1, 1, 1);
        double const eta = 2 * p * logEta, thermal = 2 * p * logT;
        double const ht = thermal - gas.h2.gap / t;
        double const mt = thermal - gas.hdGas.gap / t;
        double const dt = thermal - gas.d2.gap / t;
        auto const [xt, yt] = response(ht, mt, dt);
        auto const bound = [&](double number, double dr, double dT) {
            double const density = number * dr;
            return Moment{number, eta * density, number * dT, density};
        };
        result.h2 = bound(0.5 * gas.h * h2, 1 + 2 * xr, ht + 2 * xt);
        result.hdGas = bound(gas.h * hInHD, 1 + xr + yr, mt + xt + yt);
        result.d2 = bound(0.5 * gas.d * d2, 1 + 2 * yr, dt + 2 * yt);

        double const hIons = gas.h * x * p, dIons = gas.d * y * p;
        double const ions = hIons + dIons;
        double const dr = hIons * xr + dIons * yr;
        auto const add = [&](Moment& m, double scale) {
            m.value += scale * ions;
            m.dEta += scale * (eta * dr - ions * a * logEta);
            m.dLogT += scale * (hIons * xt + dIons * yt - ions * a * logT);
            m.dLogRho += scale * dr;
        };
        add(result.charge, abar);
        add(result.energy, avo * ev * atomic::potential[0]);
    }

    Equilibrium populations(SahaMixture const& h, Hydrogen const& h2, double rho, double t,
        double eta) {
        double const offset = eta - rho / densityScale;
        double const beta = ev / (k * t);
        Equilibrium result;
        auto const addElement = [&](int z, double abundance) {
            auto const* chi = atomic::potential + z * (z - 1) / 2;
            auto const* g = atomic::weight + (z - 1) * (z + 2) / 2;
            double const cap = 200.0 / z;
            Moment norm, charge, energy;
            // One downward pass through all Z+1 stages. Differentiate the
            // normalized moments, including the response of the denominator.
            double w = 1, logEta = 0, logT = 0;
            for (int q = z; q > 0; --q) {
                norm.add(w, logEta, logT);
                charge.add(q * w, logEta, logT);
                // Timmes uses q times the individual threshold at stage q.
                energy.add(q * w * chi[q - 1], logEta, logT);
                double const x = chi[q - 1] * beta;
                double const exponent = x + offset;
                if (exponent < -200) {
                    w = 0;
                    break;
                }
                if (exponent > 200) {
                    w *= std::pow(10.0, cap);
                } else {
                    w *= (double(g[q - 1]) / g[q]) * std::exp(std::min(cap, exponent));
                    if (exponent < cap) {
                        logEta += 1;
                        logT -= x;
                    }
                }
            }
            if (z == 1 && h2.abundance() > 0) {
                hydrogenPopulations(h2, t, h.abar, w, logEta, logT, result);
                return;
            }
            norm.add(w, logEta, logT);    // Neutral atoms
            result.charge.accumulate(charge, norm, h.abar * abundance);
            result.energy.accumulate(energy, norm, avo * ev * abundance);
        };
        // Count the shared charge ladder only once, including both isotopes.
        if (h2.abundance() > 0)
            addElement(1, h2.abundance());
        for (auto const& n : h.fixed)
            if (n.charge != 1 || h2.abundance() == 0)
                addElement(n.charge, n.fraction / n.mass);
        for (auto const& n : h.local)
            if (n.number > 0 && (n.charge != 1 || h2.abundance() == 0))
                addElement(n.charge, n.number);
        return result;
    }

    // HELM supplies electron-positron thermodynamics and kinetic eta at the
    // *free* charge. Keep all the ions, irrespective of their ionization state.
    bool thermal(helmholtz::TableView const& table, double rho, double t, double a,
        double z, helmholtz::Result& r) {
        double const ye = (1 / a) * z;
        if (ye >= 1e-16 && rho * ye >= helmholtz::minimum_electron_density) {
            return helmholtz::evaluate(table, {t, rho, a, z}, r, {false}) == helmholtz::Status::success;
        }
        // Nearly neutral, cool gas can be below the table even at ordinary
        // mass density. Use the nondegenerate, pair-free limit only here.
        if (t > diluteMaxTemperature) {
            return false;
        }
        // Anchor the classical scaling at the table edge so eta, P and e
        // are continuous through the change of representation.
        double const edge = a * std::max(1e-16, helmholtz::minimum_electron_density / rho) *
            (1 + 1e-14);
        if (helmholtz::evaluate(table, {t, rho, a, edge}, r, {false}) != helmholtz::Status::success) {
            return false;
        }
        double const ratio = z / edge;
        double const logRatio = std::log(ratio);
        auto& eta = r.electron_chemical_potential;
        eta = {eta.value + logRatio, eta.d_temperature, 1 / rho, 0, 1 / z};
        auto const& el = r.electrons_positrons;
        auto const& ion = r.ions;
        auto const& rad = r.radiation;
        double const p = ratio * el.pressure.value;
        double const e = ratio * el.energy.value;
        r.total.pressure = {rad.pressure.value + ion.pressure.value + p,
            rad.pressure.d_temperature + ion.pressure.d_temperature + ratio * el.pressure.d_temperature,
            ion.pressure.d_density + p / rho, 0, p / z};
        r.total.energy = {rad.energy.value + ion.energy.value + e,
            rad.energy.d_temperature + ion.energy.d_temperature + ratio * el.energy.d_temperature,
            rad.energy.d_density, 0, e / z};
        r.total.entropy.value = rad.entropy.value + ion.entropy.value +
            ratio * el.entropy.value - (p / (rho * t)) * logRatio;
        return true;
    }

    // Solve z = F(eta(z),T,rho) in log charge. F decreases with eta.
    // Newton is especially useful for dilute gas with exponentially small z.
    bool neutral(helmholtz::TableView const& table, SahaMixture const& h, Hydrogen const& h2,
        double rho, double t, double& z, helmholtz::Result& r, Equilibrium& eq) {
        double low = 0, high = h.zbar;
        z = high;
        for (int i = 0; i < 64; ++i) {
            if (!thermal(table, rho, t, h.abar, z, r)) {
                return false;
            }
            auto const& eta = r.electron_chemical_potential;
            eq = populations(h, h2, rho, t, eta.value);
            if (!eq.valid)
                return false;
            auto const& f = eq.charge;
            // In cold degenerate matter eta and rho/densityScale can
            // nearly cancel. Test the inferred error in charge in that case.
            double const derivative = 1 - f.dEta * eta.d_zbar;
            if (std::abs(f.value - z) <= 2e-13 * z * derivative) {
                return true;
            }
            if (f.value < z) {
                high = z;
            } else {
                low = z;
            }
            double const slope = 1 - f.dEta * eta.d_zbar * z / f.value;
            double const next = z * std::exp(std::log(f.value / z) / slope);
            if (next > low && next < high) {
                z = next;
            } else {
                z = low > 0 ? std::sqrt(low) * std::sqrt(high) : 0.5 * high;
            }
        }
        return false;
    }

    // HELM already counts each nucleus as a monatomic particle. Take H2
    // and D2 at rest as the energy zeros. Each free nucleus carries half
    // its homonuclear binding energy, so the HD ground energy is
    // (D_H2 + D_D2)/2 - D_HD. Preserve the isotope exchange heat.
    void molecularCorrection(Hydrogen const& gas, Equilibrium const& eq, double rho, double t,
        double offsetT, double offsetRho, SahaState& s) {
        constexpr double unit = avo * k;
        s.energy.value += 0.5 * unit * (gas.h * hh.binding + gas.d * dd.binding);
        s.entropy -= unit * (gas.h * std::log(eq.freeH) + gas.d * std::log(eq.freeD));
        auto const correct = [&](Molecule const& pair, Moment const& n) {
            double const number = unit * n.value;
            double const nt = unit * (n.dLogT / t + n.dEta * offsetT);
            double const nr = unit * (n.dLogRho / rho + n.dEta * offsetRho);
            s.pressure.value -= number * rho * t;
            s.pressure.dTemperature -= rho * (number + t * nt);
            s.pressure.dDensity -= t * (number + rho * nr);
            s.energy.value -= number * pair.gap;
            s.energy.dTemperature += number * (pair.cv - 1.5) - nt * pair.gap;
            s.energy.dDensity -= nr * pair.gap;
            s.entropy -= number * (1 + pair.gap / t);
        };
        if (gas.h > 0)
            correct(gas.h2, eq.h2);
        if (gas.d > 0) {
            correct(gas.d2, eq.d2);
            if (gas.h > 0)
                correct(gas.hdGas, eq.hdGas);
        }
    }

    // Timmes's coulomb_ion uses the nuclear Zbar and a free-electron sphere.
    // The HELM correction for a fully ionized single mean ion is disabled.
    void coulomb(SahaMixture const& h, double rho, double t, double dzdt, double dzdr,
        SahaState& s) {
        constexpr double a1 = -0.898004, b1 = 0.96786, c1 = 0.220703, d1 = -0.86097, e1 = 2.5269;
        constexpr double a2 = 0.29561, b2 = 1.9885, c2 = 0.288675;
        double const density = rho * avo * s.freeCharge / h.abar;
        double const gamma = std::pow(h.zbar, 5.0 / 3) * (qe * qe / (k * t)) *
            std::cbrt((4 * std::numbers::pi / 3) * density);
        s.coupling = gamma;
        double u, du, entropy;    // Dimensionless u and du/d(log Gamma)
        if (gamma >= 1) {
            double const x = std::sqrt(std::sqrt(gamma));
            u = a1 * gamma + b1 * x + c1 / x + d1;
            du = a1 * gamma + 0.25 * (b1 * x - c1 / x);
            entropy = e1 - 3 * b1 * x + 5 * c1 / x - d1 * (std::log(gamma) - 1);
        } else {
            double const x = c2 * gamma * std::sqrt(gamma);
            double const y = a2 * std::pow(gamma, b2);
            u = y - 3 * x;
            du = b2 * y - 4.5 * x;
            entropy = y * (b2 - 1) / b2 - x;
        }
        double const gas = avo * k / h.abar;
        double const e = gas * t * u;
        double const p = rho * e / 3;
        if (s.pressure.value + p <= 0) {
            return;
        }
        double const et = gas * (u + du * (t * dzdt / (3 * s.freeCharge) - 1));
        double const er = gas * t * du * (1 / rho + dzdr / s.freeCharge) / 3;
        s.pressure.value += p;
        s.pressure.dTemperature += rho * et / 3;
        s.pressure.dDensity += (e + rho * er) / 3;
        s.energy.value += e;
        s.energy.dTemperature += et;
        s.energy.dDensity += er;
        s.entropy += gas * entropy;
    }

}    // namespace

bool evaluateSaha(helmholtz::TableView const& table, SahaMixture const& h, double rho,
    double t, SahaState& s) {
    if ((h.fixed.empty() && h.local.empty()) || !(rho > 0 && t >= helmholtz::minimum_temperature &&
            t <= helmholtz::maximum_temperature && rho * (h.zbar / h.abar) <=
                helmholtz::maximum_electron_density)) {
        return false;
    }
    for (auto const& n : h.local)
        if (n.charge < 1 || n.charge > 30 || !(n.number >= 0))
            return false;
    helmholtz::Result r;
    Equilibrium eq;
    double z;
    Hydrogen const h2(h, rho, t);
    if (!neutral(table, h, h2, rho, t, z, r, eq)) {
        return false;
    }
    auto const& eta = r.electron_chemical_potential;
    auto const& f = eq.charge;
    auto const& u = eq.energy;
    // Implicit differentiation of neutrality, including the pressure-ionization term.
    double const denom = 1 - f.dEta * eta.d_zbar;
    double const etar = eta.d_density - 1 / densityScale;
    double const dzdt = (f.dLogT / t + f.dEta * eta.d_temperature) / denom;
    double const dzdr = (f.dEta * etar + f.dLogRho / rho) / denom;
    auto const total = [=](helmholtz::Quantity const& q) {
        return SahaState::Quantity{q.value, q.d_temperature + q.d_zbar * dzdt,
            q.d_density + q.d_zbar * dzdr};
    };
    s.freeCharge = z;
    // All three fractions use the same denominator, the H + D inventory.
    double const totalH = h2.abundance() > 0 ? h2.abundance() : 1;
    s.h2Fraction = 2 * eq.h2.value / totalH;
    s.hdFraction = 2 * eq.hdGas.value / totalH;
    s.d2Fraction = 2 * eq.d2.value / totalH;
    double const molecules = eq.h2.value + eq.hdGas.value + eq.d2.value;
    s.molecularWeight = h.abar / (1 + z - molecules * h.abar);
    s.eta = eta.value;
    s.ionizationEnergy = u.value;
    s.pressure = total(r.total.pressure);
    s.energy = total(r.total.energy);
    s.energy.value += u.value;
    double const offsetT = eta.d_temperature + eta.d_zbar * dzdt;
    double const offsetRho = etar + eta.d_zbar * dzdr;
    s.energy.dTemperature += u.dLogT / t + u.dEta * offsetT;
    s.energy.dDensity += u.dEta * offsetRho + u.dLogRho / rho;
    s.entropy = r.total.entropy.value + u.value / t;
    if (h2.abundance() > 0)
        molecularCorrection(h2, eq, rho, t, offsetT, offsetRho, s);
    coulomb(h, rho, t, dzdt, dzdr, s);

    auto const& p = s.pressure;
    auto const& e = s.energy;
    // The pressure-ionization model is empirical. Use the characteristic
    // derivative of the actual Euler closure, without a Maxwell substitution.
    s.soundSquared = p.dDensity + (p.value / (rho * rho) - e.dDensity) *
        (p.dTemperature / e.dTemperature);
    return std::isfinite(p.value) && std::isfinite(e.value);
}

bool invertSaha(helmholtz::TableView const& table, SahaMixture const& h, double rho,
    double target, helmholtz::Variable variable, double& t, SahaState& state) {
    bool const energy = variable == helmholtz::Variable::energy;
    if (!(target > 0 && std::isfinite(target) && rho > 0 && std::isfinite(rho)) ||
        (!energy && variable != helmholtz::Variable::pressure)) {
        return false;
    }
    double low = helmholtz::minimum_temperature, high = helmholtz::maximum_temperature;
    if (rho * ((1 / h.abar) * h.zbar) < helmholtz::minimum_electron_density) {
        high = diluteMaxTemperature;
    }
    double const ideal = (energy ? target / 1.5 : target / rho) * h.abar / (avo * k * (1 + h.zbar));
    double const photons = std::sqrt(std::sqrt((energy ? rho * target : 3 * target) / 7.5657e-15));
    t = std::clamp(std::min(ideal, photons), low, high);
    // Newton can alternate between the bracket ends in an ionization
    // transition. Keep its usual budget, then bisect in log temperature.
    // The table spans ten decades, so 56 halvings reach double precision.
    constexpr int newtonLimit = 80;
    constexpr int bisectionLimit = 56;
    for (int i = 0; i < newtonLimit + bisectionLimit; ++i) {
        if (!evaluateSaha(table, h, rho, t, state)) {
            return false;
        }
        auto const& q = energy ? state.energy : state.pressure;
        double const residual = q.value - target;
        // Require a residual even when the bracket closes at a Coulomb switch.
        if (std::abs(residual) <= 2e-12 * target) {
            return state.pressure.value > 0 && state.energy.value > 0 &&
                state.energy.dTemperature > 0 && std::isfinite(state.energy.dTemperature) &&
                state.soundSquared > 0 && std::isfinite(state.soundSquared);
        }
        if (residual > 0) {
            high = t;
        } else {
            low = t;
        }
        if (low == high) {
            return false;
        }
        if (i + 1 < newtonLimit && q.dTemperature > 0) {
            double const next = t - residual / q.dTemperature;
            if (next > low && next < high) {
                t = next;
                continue;
            }
        }
        t = std::sqrt(low * high);
    }
    return false;
}

}    // namespace stellar_eos
