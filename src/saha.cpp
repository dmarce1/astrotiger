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
    constexpr double h2Term(int v, int j) {
        constexpr double coefficients[7][7] = {
            {0, 60.8994, -0.0464547, 0.000046066, -4.44761e-8, 2.89037e-11, -8.51258e-15},
            {4408.97, -3.22767, 0.00251022, -0.00000285502, 2.15163e-9, -7.60784e-13},
            {-127.648, 0.165697, -0.000458971, 5.036e-7, -2.1465e-10},
            {2.90163, -0.031327, 0.0000661024, -4.15522e-8},
            {-0.302736, 0.00278106, -0.00000345438},
            {0.0175198, -0.000105554},
            {-0.000606749}};
        double value = 0;
        for (int i = 6; i >= 0; --i) {
            double rotational = 0;
            for (int m = 6 - i; m >= 0; --m)
                rotational = rotational * (j * (j + 1)) + coefficients[i][m];
            value = value * (v + 0.5) + rotational;
        }
        return value;
    }

    // Generate only bound, increasing levels at compile time. Normalize
    // the para/ortho weights by the spin multiplicity of two H nuclei.
    constexpr double planck = 6.62607015e-27;
    constexpr double dissociation = 4.478007 * 1.602176634e-12 / k;
    constexpr auto h2Levels = [] {
        constexpr auto enumerate = [](auto add) {
            constexpr double hc = planck * 2.99792458e10 / k;
            int count = 0;
            for (int v = 0; ; ++v) {
                double previous = -1;
                for (int j = 0; ; ++j) {
                    double const level = hc * (h2Term(v, j) - h2Term(0, 0));
                    if (level >= dissociation || level <= previous)
                        break;
                    if (j == 0 && v && h2Term(v, 0) <= h2Term(v - 1, 0))
                        return count;
                    add(count++, level, (2 * j + 1) * (j % 2 ? 3 : 1));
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
        } levels{};
        enumerate([&](int i, double e, int g) {
            levels.energy[i] = e;
            levels.weight[i] = g;
        });
        return levels;
    }();

    // H + H <-> H2. Compute the partition function once per temperature,
    // outside the charge solve. Barklem & Collet (2016), eq. 7 and Table 1.
    // Energies are in kelvins above the molecular ground state.
    struct Hydrogen {
        double abundance = 0;    // H nuclei per unit mass in u, including ions
        double association = 0;  // 2 n_H,total / K
        double excitation = 0;   // Mean rotational + vibrational energy / k
        double cv = 0;           // d(excitation)/dT

        Hydrogen(SahaMixture const& h, double rho, double t) {
            if (!h.sahaH2)
                return;
            for (auto const& n : h.fixed)
                if (n.charge == 1)
                    abundance += n.fraction / n.mass;
            for (auto const& n : h.local)
                if (n.charge == 1)
                    abundance += n.number;
            if (abundance == 0)
                return;

            double partition = 0, first = 0, second = 0;
            for (std::size_t i = 0; i < h2Levels.energy.size(); ++i) {
                double const level = h2Levels.energy[i];
                double const weight = 0.25 * h2Levels.weight[i] * std::exp(-level / t);
                partition += weight;
                first += weight * level;
                second += weight * level * level;
            }
            excitation = first / partition;
            cv = (second / partition - excitation * excitation) / (t * t);

            // n_H^2 / n_H2, using the reduced mass m_H/2 and g_H = 2.
            constexpr double mass = 1.00782503223 / avo;
            double const scale = std::numbers::pi * mass * k * t / (planck * planck);
            double const equilibrium = 4 * scale * std::sqrt(scale) * std::exp(-dissociation / t) /
                partition;
            association = 2 * rho * avo * abundance / equilibrium;
        }
    };

    struct Equilibrium {
        Moment charge, energy;
        Moment unbound;    // Fraction of H nuclei outside H2
        double bound = 0;
    };

    void hydrogenPopulations(Hydrogen const& h2, double t, double abar, double neutralWeight,
        double logEta, double logT, Equilibrium& result) {
        // At a given electron chemical potential let a be the neutral fraction
        // of unbound H. Conservation gives 1 = y + B y^2 for the unbound
        // fraction y. Compute the small fraction directly at either limit.
        double const p = 1 / (1 + neutralWeight);
        double const a = neutralWeight * p;
        double const b = h2.association * a * a;
        double const root = std::sqrt(1 + 4 * b);
        double const y = 2 / (1 + root);
        result.bound = 4 * b / ((1 + root) * (1 + root));
        double const slope = -result.bound / root;    // dy/d ln B
        double const kappa = 1.5 + (dissociation - h2.excitation) / t;
        auto& u = result.unbound;
        u = {y, slope * (2 * p * logEta), slope * (2 * p * logT - kappa), slope};

        // Only unbound protons contribute free charge and ionization energy.
        double const ions = h2.abundance * p;
        auto const add = [&](Moment& m, double scale) {
            m.value += scale * y;
            m.dEta += scale * (u.dEta - y * a * logEta);
            m.dLogT += scale * (u.dLogT - y * a * logT);
            m.dLogRho += scale * u.dLogRho;
        };
        add(result.charge, abar * ions);
        add(result.energy, avo * ev * atomic::potential[0] * ions);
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
            if (z == 1 && h2.abundance > 0) {
                hydrogenPopulations(h2, t, h.abar, w, logEta, logT, result);
                return;
            }
            norm.add(w, logEta, logT);    // Neutral atoms
            result.charge.accumulate(charge, norm, h.abar * abundance);
            result.energy.accumulate(energy, norm, avo * ev * abundance);
        };
        // Isotopes of hydrogen share one dissociation equilibrium.
        if (h2.abundance > 0)
            addElement(1, h2.abundance);
        for (auto const& n : h.fixed)
            if (n.charge != 1 || h2.abundance == 0)
                addElement(n.charge, n.fraction / n.mass);
        for (auto const& n : h.local)
            if (n.number > 0 && (n.charge != 1 || h2.abundance == 0))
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

    // HELM already counts each nucleus as a monatomic particle. Replace
    // two of those particles per molecule with one, include internal modes,
    // and measure dissociation energy from the molecular ground state.
    void molecularCorrection(Hydrogen const& h2, Equilibrium const& eq, double rho, double t,
        double offsetT, double offsetRho, SahaState& s) {
        auto const& y = eq.unbound;
        double const b = eq.bound;
        double const yt = y.dLogT / t + y.dEta * offsetT;
        double const yr = y.dLogRho / rho + y.dEta * offsetRho;
        double const gas = 0.5 * h2.abundance * avo * k;
        double const gap = dissociation - h2.excitation + 1.5 * t;

        s.pressure.value -= gas * rho * t * b;
        s.pressure.dTemperature += gas * rho * (t * yt - b);
        s.pressure.dDensity += gas * t * (rho * yr - b);
        s.energy.value += gas * (y.value * dissociation + b * (h2.excitation - 1.5 * t));
        s.energy.dTemperature += gas * (yt * gap + b * (h2.cv - 1.5));
        s.energy.dDensity += gas * yr * gap;
        // Ideal association entropy relative to the atomic Saha convention.
        double const logY = b < 0.5 ? std::log1p(-b) : std::log(y.value);
        s.entropy -= gas * (2 * logY + b * (1 + gap / t));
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
    s.h2Fraction = eq.bound;
    s.molecularWeight = h.abar / (1 + z - 0.5 * eq.bound * h2.abundance * h.abar);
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
    if (h2.abundance > 0)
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
