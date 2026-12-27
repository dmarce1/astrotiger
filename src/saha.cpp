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

    template <std::size_t N, class Weight = double>
    struct Spectrum {
        std::array<double, N> energy;
        std::array<Weight, N> weight;
    };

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
        Spectrum<n, unsigned char> result{};
        enumerate([&](int i, double e, int g) {
            if (g > 255)
                throw "Molecular spin weight overflow";
            result.energy[i] = e;
            result.weight[i] = g;
        });
        return result;
    }();

    // Positive Boltzmann sums fitted in log Q. The energies/k and
    // spin-normalized weights represent groups of levels.
    // H2+: bound states of Zammit et al. (2017), Table 4, 1000..25200 K.
    // Two low-T anchors Q(500)=12.4746814 and Q(700)=17.6101362 from
    // NIST-JANAF H-051 after removing translation at 1 bar.
    // https://doi.org/10.3847/1538-4357/aa9712
    constexpr Spectrum<5> diatomicIon{
        {467.741, 3186.0421, 9016.42963, 18543.8257, 28251.2185},
        {31.104798, 157.585348, 837.088166, 3348.541, 6711.11643}};

    // H3+: log(Qall/8), removing the three proton spins. Mizus et al.
    // (2017) Table 3, 500..5000 K, extended at 150..300 and 7000,10000 K
    // by Miller et al. (2010) Table 1. Max relative error at knots < 0.12%.
    // https://arxiv.org/pdf/1704.04096#page=6
    // https://exomol.com/static/papers/489.pdf#page=6
    constexpr Spectrum<6> triatomicIon{
        {206.03509, 1009.6144, 3476.56988, 9206.61655, 20384.8806, 40500.5227},
        {6.52014944, 41.0181359, 323.253117, 4762.38037, 91104.5462, 1615358.76}};

    // NIST WebBook, atomic H (Lykke et al.), and Beyer et al. Table I.
    // https://nat.vu.nl/~mbeyer/molecularions/uploads/papers/beyer2019a.pdf#page=4
    constexpr double affinity = 6082.99 * hc;
    constexpr double diatomicBinding = 21379.3502496 * hc;
    // Shift the 0 K proton affinity of H2 from the lowest allowed state
    // to ExoMol's J=0 origin. Widicus Weaver et al. (2009), Table 3.
    // https://atct.anl.gov/~ruscic/reprints/Widicus%20Weaver%202009.pdf
    constexpr double protonAffinity = 417780 / 8.314462618 + 64.121 * hc;
    constexpr double proton = 1.00727647;

    // Evaluate each partition sum once per temperature, outside the
    // charge solve. Barklem & Collet (2016), eq. 7.
    struct Molecule {
        double association = 0;    // (rho N_A)^(reactants-1) / K
        double gap = 0;            // T d ln K / d ln T, in kelvins
        double cv = 0;             // Internal heat capacity / k
    };

    struct Internal {
        double sum, excitation, cv;
    };

    Internal internal(auto const& spectrum, double t) {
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
        return {partition, excitation, cv};
    }

    double translation(double mass, double t) {
        double const scale = 2 * std::numbers::pi * (mass / avo) * k * t / (planck * planck);
        return scale * std::sqrt(scale);
    }

    template <Pair const& pair>
    Molecule molecule(double rho, double t) {
        auto const q = internal(levels<pair>, t);
        double const equilibrium = 4 * translation(pair.reducedMass, t) * std::exp(-pair.binding / t) /
            (q.sum / pair.divisor);
        return {rho * avo / equilibrium, pair.binding - q.excitation + 1.5 * t, q.cv};
    }

    // Deuterium ion data. NIST WebBook, atomic D (Lykke et al.), and
    // Korobov et al. Table V minus the atomic D threshold. HD+ uses
    // the lower D + proton asymptote, not a sum over both channels.
    // https://webbook.nist.gov/cgi/cbook.cgi?ID=C16873179&Mask=21
    // https://arxiv.org/pdf/1703.07972#page=4
    constexpr double dAffinity = 6086.2 * hc;
    constexpr double deuteron = 2.01355321;

    // Spin-normalized internal Boltzmann sums including the doublet.
    // Fit log Q, (H-H0)/RT - 5/2 and Cp/R - 5/2 with weights 1, 0.4, 0.12
    // after removing translation, 500..6000 K in steps of 100 K.
    // https://janaf.nist.gov/tables/D-006.html and D-013.html
    constexpr Spectrum<7> hdIon{
        {232.925411, 1339.54019, 3633.47635, 7242.75480, 12859.8621, 21154.1972, 30078.5904},
        {40.2886577, 108.507001, 367.724288, 1117.85086, 3539.13470, 11644.7389, 25848.0925}};
    constexpr Spectrum<7> ddIon{
        {239.519980, 1383.67155, 3594.52520, 7144.89756, 12651.3289, 20793.6506, 29905.9549},
        {30.5071830, 87.4282822, 308.095900, 954.207726, 3015.18487, 9910.95953, 23687.0948}};

    // Use the ratio of rigid-rotor/harmonic-oscillator partition sums
    // to scale the finite H3+ spectrum. Differentiate this same ratio
    // for excitation and Cv. NIST fundamentals in cm^-1, p. 10:
    // https://srd.nist.gov/jpcrdreprint/1.556017.pdf#page=10
    Internal vibrations(std::array<double, 3> const& modes, double t) {
        Internal q{1, 0, 0};
        // The degenerate mode of each of H3+ and D3+ contributes twice.
        // Reuse the Boltzmann factor without regrouping their sums.
        double inverse = 0;
        for (std::size_t i = 0; i < modes.size(); ++i) {
            double const theta = modes[i] * hc, x = theta / t;
            if (i == 0 || modes[i] != modes[i - 1])
                inverse = 1 / std::expm1(x);
            q.sum *= 1 + inverse;
            q.excitation += theta * inverse;
            q.cv += x * x * inverse * (1 + inverse);
        }
        return q;
    }

    constexpr double reduced(double a, double b) {
        return a * b / (a + b);
    }

    Molecule pairIon(Internal q, double n, double t, double mass, double binding) {
        return {n * q.sum * std::exp(binding / t) / (2 * translation(mass, t)),
            binding - q.excitation + 1.5 * t, q.cv};
    }

    Molecule tripleIon(Internal q, double n, double t, double first, double second, double binding) {
        return {n * n * q.sum * std::exp(binding / t) /
                (4 * translation(first, t) * translation(second, t)),
            binding - q.excitation + 3 * t, q.cv};
    }

    struct Hydrogen {
        double h = 0, d = 0;    // Nuclei per unit mass in u, including ions
        Molecule h2, hdGas, d2, h2Plus, h3Plus;
        Molecule hdPlus, d2Plus, h2dPlus, hd2Plus, d3Plus;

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
            if (!mix.sahaHydrogenIons || (h == 0 && (!mix.sahaDeuteriumIons || d == 0)))
                return;

            // A + p <-> Ap+, A + B + p <-> ABp+. The intermediate
            // neutral molecule cancels. g(atom)=2 and g(bare nucleus)=1.
            auto const q3 = internal(triatomicIon, t);
            constexpr double binding = hh.binding + protonAffinity;
            double const n = rho * avo;
            if (h > 0) {
                h2Plus = pairIon(internal(diatomicIon, t), n, t, reduced(protium, proton),
                    diatomicBinding);
                h3Plus = tripleIon(q3, n, t, hh.reducedMass, reduced(2 * protium, proton), binding);
            }
            if (!mix.sahaDeuteriumIons || d == 0)
                return;

            // Isotope shifts relative to the H3+ J=0 origin, with our
            // shared H/D atomic ladder. Ramanlal et al. (2003), Table 1.
            // https://www.aanda.org/articles/aa/pdf/2003/28/aah4446.pdf#page=2
            auto const reference = vibrations({3178.18, 2521.42, 2521.42}, t);
            auto const isotope = [&](double rotor, std::array<double, 3> const& modes) {
                auto const v = vibrations(modes, t);
                return Internal{q3.sum * rotor * (v.sum / reference.sum),
                    q3.excitation + (v.excitation - reference.excitation),
                    q3.cv + (v.cv - reference.cv)};
            };
            // sqrt(det I / det I_H3) for an equilateral rotor with mD/mH=2.
            // The symmetry number falls from six to two for mixed ions.
            d2Plus = pairIon(internal(ddIon, t), n, t, reduced(deuterium, deuteron), 21711.583095 * hc);
            d3Plus = tripleIon(isotope(std::sqrt(8.), {2300.84, 1834.67, 1834.67}), n, t,
                dd.reducedMass, reduced(2 * deuterium, deuteron), binding + 1249.4 * hc);
            if (h > 0) {
                hdPlus = pairIon(internal(hdIon, t), n, t, reduced(deuterium, proton), 21516.069612 * hc);
                h2dPlus = tripleIon(isotope(3 * std::sqrt(1.875), {2992.51, 2205.87, 2335.45}),
                    n, t, hd.reducedMass, reduced(protium + deuterium, proton), binding + 383.6 * hc);
                hd2Plus = tripleIon(isotope(3 * std::sqrt(3.84), {2736.98, 1968.17, 2078.43}),
                    n, t, dd.reducedMass, reduced(2 * deuterium, proton), binding + 800.3 * hc);
            }
        }

        double abundance() const {
            return h + d;
        }
    };

    struct Equilibrium {
        Moment charge, energy;
        Moment h2, hdGas, d2, hMinus, h2Plus, h3Plus;    // Numbers per unit mass in u
        Moment dMinus, hdPlus, d2Plus, h2dPlus, hd2Plus, d3Plus;
        double freeH = 1, freeD = 1;    // Atoms and bare nuclei, excluding anions
        bool valid = true;
    };

    // x + aa x^2 + aaa x^3 + ab xy = y + bb y^2 + ba xy = 1.
    // Eliminate y by its stable quadratic root. The remaining residual
    // increases monotonically. No subtraction of trace HD or free atoms.
    bool freeFractions(double aa, double ab, double bb, double ba, double aaa, double& x, double& y) {
        x = 2 / (1 + std::sqrt(1 + 4 * aa));
        if (aaa == 0 && ab == 0 && ba == 0) {
            y = 2 / (1 + std::sqrt(1 + 4 * bb));
            return true;
        }
        if (aaa > 1)
            x = std::min(x, 1 / std::cbrt(aaa));
        if (aaa > 0 && ab > 0) {
            // y decreases with x. Its lower bound tightens the upper
            // bound on x when almost all trace H is in HD.
            double const b = 1 + ba * x;
            double const ymin = 2 / (b + std::sqrt(b * b + 4 * bb));
            x = std::min(x, 1 / (1 + ab * ymin));
        }
        double low = 0, high = x;
        for (int i = 0; i < 56; ++i) {
            double const linear = 1 + ba * x;
            double const root = std::sqrt(linear * linear + 4 * bb);
            y = 2 / (linear + root);
            double const residual = x * (1 + (aa + aaa * x) * x + ab * y) - 1;
            if (std::abs(residual) <= 2e-15)
                return true;
            (residual > 0 ? high : low) = x;
            double const slope = 1 + (2 * aa + 3 * aaa * x) * x +
                ab * y * (1 - ba * x / root);
            double const next = x - residual / slope;
            x = next > low && next < high ? next : 0.5 * (low + high);
        }
        return false;
    }

    // Inventory of one isotope relative to its total, with free atomic
    // fractions x (this isotope) and y (other). Coefficients include
    // the number of nuclei of this isotope in each species.
    struct Inventory {
        double xx, xxx, xy, xxy, xyy;

        double linear(double y) const {
            return 1 + y * (xy + xyy * y);
        }
        double total(double x, double y) const {
            return x * (linear(y) + x * (xx + xxy * y + xxx * x));
        }
        double diagonal(double x, double y) const {
            return linear(y) + x * (2 * (xx + xxy * y) + 3 * xxx * x);
        }
        double cross(double x, double y) const {
            return x * (xy + xxy * x + 2 * xyy * y);
        }

        // Solve b x + c x^2 + d x^3 = 1 from an upper bound. Positive
        // coefficients make Newton monotone, including the trace limit.
        double root(double y) const {
            double const b = linear(y), c = xx + xxy * y;
            double x = 2 / (b + std::sqrt(b * b + 4 * c));
            if (xxx * x * x * x > 1)
                x = 1 / std::cbrt(xxx);
            for (int i = 0; i < 16; ++i) {
                double const r = x * (b + x * (c + xxx * x)) - 1;
                if (std::abs(r) <= 1.e-15)
                    break;
                x -= r / (b + x * (2 * c + 3 * xxx * x));
            }
            return x;
        }
    };

    bool isotopeFractions(Inventory const& h, Inventory const& d, double& x, double& y) {
        // As x grows the D root falls. The Schur complement of the
        // conservation Jacobian is positive. Bracket the unique root.
        x = h.root(0);
        x = h.root(d.root(x));
        double low = 0, high = x;
        for (int i = 0; i < 56; ++i) {
            y = d.root(x);
            double const r = h.total(x, y) - 1;
            if (std::abs(r) <= 4.e-15)
                return std::abs(d.total(y, x) - 1) <= 4.e-15;
            (r > 0 ? high : low) = x;
            double const slope = h.diagonal(x, y) - h.cross(x, y) * d.cross(y, x) / d.diagonal(y, x);
            double const next = x - r / slope;
            x = next > low && next < high ? next : 0.5 * (low + high);
        }
        return false;
    }

    // Logarithmic responses to the shifted electron potential, log T
    // and log rho. Products in mass action become sums of responses.
    struct Response {
        double eta, temp, rho;
        Response operator+(Response b) const {
            return {eta + b.eta, temp + b.temp, rho + b.rho};
        }
        friend Response operator*(double a, Response b) {
            return {a * b.eta, a * b.temp, a * b.rho};
        }
        Moment population(double number) const {
            return {number, number * eta, number * temp, number * rho};
        }
    };

    struct AtomicStages {
        double atom, ion, negative, scale;
        Response neutral, positive, capture;

        AtomicStages(double a, double p, Response ladder, double offset, double binding, double t) {
            double ratio = 0;
            capture = {};
            if (binding > 0) {
                // Both anions are singlets, g(anion)/g(atom) = 1/2.
                double const exponent = offset + binding / t;
                if (exponent >= -200) {
                    ratio = 0.5 * std::exp(std::min(200., exponent));
                    if (exponent < 200)
                        capture = {1, -binding / t, 0};
                }
            }
            scale = 1 / (1 + a * ratio);
            atom = a * scale;
            ion = p * scale;
            negative = atom * ratio;
            neutral = ion * ladder + (-negative) * capture;
            positive = (-(atom + negative)) * ladder + (-negative) * capture;
        }
    };

    template <bool ions, bool isotopes = false>
    void hydrogenPopulations(Hydrogen const& gas, double t, double abar, double neutralWeight,
        double logEta, double logT, double offset, Equilibrium& result) {
        double const p = 1 / (1 + neutralWeight), a = neutralWeight * p;
        Response const ladder{logEta, logT, 0};
        AtomicStages const h(a, p, ladder, offset, ions ? affinity : 0, t);
        AtomicStages const d(a, p, ladder, offset, isotopes ? dAffinity : 0, t);
        double const aa = 2 * gas.h2.association * gas.h * h.atom * h.atom;
        double const bb = 2 * gas.d2.association * gas.d * d.atom * d.atom;
        double const ab = gas.hdGas.association * gas.d * h.atom * d.atom;
        double const ba = gas.hdGas.association * gas.h * h.atom * d.atom;
        double const pair = ions ? 2 * gas.h2Plus.association * gas.h * h.atom * h.ion : 0;
        double const triple = ions ? 3 * gas.h3Plus.association * gas.h * gas.h * h.atom * h.atom * h.ion : 0;
        Inventory light{aa + pair, triple, ab, 0, 0}, heavy{bb, 0, ba, 0, 0};
        double x, y, ddPair = 0, mixed = 0;
        if constexpr (isotopes) {
            ddPair = 2 * gas.d2Plus.association * gas.d * d.atom * d.ion;
            mixed = gas.hdPlus.association * d.atom * h.ion;
            double const hhd = gas.h2dPlus.association * h.atom * d.atom * h.ion;
            double const hdd = gas.hd2Plus.association * d.atom * d.atom * h.ion;
            light.xy += mixed * gas.d;
            light.xxy = 2 * hhd * gas.h * gas.d;
            light.xyy = hdd * gas.d * gas.d;
            heavy.xx += ddPair;
            heavy.xxx = 3 * gas.d3Plus.association * gas.d * gas.d * d.atom * d.atom * d.ion;
            heavy.xy += mixed * gas.h;
            heavy.xxy = 2 * hdd * gas.h * gas.d;
            heavy.xyy = hhd * gas.h * gas.h;
            result.valid = gas.h >= gas.d ? isotopeFractions(light, heavy, x, y) :
                                           isotopeFractions(heavy, light, y, x);
        } else {
            result.valid = gas.h >= gas.d || triple > 0 ?
                freeFractions(aa + pair, ab, bb, ba, triple, x, y) :
                freeFractions(bb, ba, aa + pair, ab, 0, y, x);
        }
        if (!result.valid)
            return;
        result.freeH = x * h.scale;
        result.freeD = y * d.scale;
        double const h2 = aa * x * x, d2 = bb * y * y;
        double const hInHD = ab * x * y, dInHD = ba * x * y;
        double const h2Plus = pair * x * x, h3Plus = triple * x * x * x;

        // Logarithmic derivatives of each mass-action coefficient.
        auto const rate = [t](Molecule const& m, int loss = 1) {
            return Response{0, -m.gap / t, double(loss)};
        };
        Response const hhRate = 2 * h.neutral + rate(gas.h2);
        Response const ddRate = 2 * d.neutral + rate(gas.d2);
        Response const hdRate = h.neutral + d.neutral + rate(gas.hdGas);
        Response const pairRate = h.neutral + h.positive + rate(gas.h2Plus);
        Response const tripleRate = 2 * h.neutral + h.positive + rate(gas.h3Plus, 2);
        Response u = h2 * hhRate + hInHD * hdRate;
        Response v = d2 * ddRate + dInHD * hdRate;
        if constexpr (ions)
            u = u + h2Plus * pairRate + h3Plus * tripleRate;
        Response ddIonRate{}, hdIonRate{}, hhdRate{}, hddRate{}, dddRate{};
        if constexpr (isotopes) {
            ddIonRate = d.neutral + d.positive + rate(gas.d2Plus);
            hdIonRate = d.neutral + h.positive + rate(gas.hdPlus);
            hhdRate = h.neutral + d.neutral + h.positive + rate(gas.h2dPlus, 2);
            hddRate = 2 * d.neutral + h.positive + rate(gas.hd2Plus, 2);
            dddRate = 2 * d.neutral + d.positive + rate(gas.d3Plus, 2);
            u = u + (mixed * gas.d * x * y) * hdIonRate + (light.xxy * x * x * y) * hhdRate +
                (light.xyy * x * y * y) * hddRate;
            v = v + (ddPair * y * y) * ddIonRate + (heavy.xxx * y * y * y) * dddRate +
                (mixed * gas.h * x * y) * hdIonRate + (heavy.xxy * y * y * x) * hddRate +
                (heavy.xyy * y * x * x) * hhdRate;
        }
        // Differentiate the two inventories in log x and log y.
        double const hx = 1 + h2 + h2Plus + 2 * h3Plus + light.xxy * x * x * y;
        double const dy = 1 + d2 + ddPair * y * y + 2 * heavy.xxx * y * y * y + heavy.xxy * y * y * x;
        double const hy = y * light.cross(x, y), dx = x * heavy.cross(y, x);
        double const det = hx * dy - hy * dx;
        Response const lx = (1 / det) * (hy * v + (-dy) * u);
        Response const ly = (1 / det) * (dx * u + (-hx) * v);
        result.h2 = (hhRate + 2 * lx).population(0.5 * gas.h * h2);
        result.hdGas = (hdRate + lx + ly).population(gas.h * hInHD);
        result.d2 = (ddRate + 2 * ly).population(0.5 * gas.d * d2);
        auto const add = [](Moment& m, Moment const& n, double factor) {
            m.value += factor * n.value;
            m.dEta += factor * n.dEta;
            m.dLogT += factor * n.dLogT;
            m.dLogRho += factor * n.dLogRho;
        };
        Moment charged = (lx + h.positive).population(gas.h * x * h.ion);
        add(charged, (ly + d.positive).population(gas.d * y * d.ion), 1);
        if constexpr (isotopes) {
            result.dMinus = (ly + d.neutral + d.capture).population(gas.d * y * d.negative);
            result.hdPlus = (hdIonRate + lx + ly).population(gas.h * gas.d * mixed * x * y);
            result.d2Plus = (ddIonRate + 2 * ly).population(0.5 * gas.d * ddPair * y * y);
            result.d3Plus = (dddRate + 3 * ly).population(gas.d * heavy.xxx * y * y * y / 3);
            result.h2dPlus = (hhdRate + 2 * lx + ly).population(gas.d * heavy.xyy * y * x * x);
            result.hd2Plus = (hddRate + lx + 2 * ly).population(gas.h * light.xyy * x * y * y);
            add(charged, result.hdPlus, 1);
            add(charged, result.d2Plus, 1);
            add(charged, result.h2dPlus, 1);
            add(charged, result.hd2Plus, 1);
            add(charged, result.d3Plus, 1);
            add(result.energy, result.dMinus, -avo * k * dAffinity);
        }
        if constexpr (ions) {
            result.hMinus = (lx + h.neutral + h.capture).population(gas.h * x * h.negative);
            result.h2Plus = (pairRate + 2 * lx).population(0.5 * gas.h * h2Plus);
            result.h3Plus = (tripleRate + 3 * lx).population(gas.h * h3Plus / 3);
            add(charged, result.h2Plus, 1);
            add(charged, result.h3Plus, 1);
            add(result.energy, result.hMinus, -avo * k * affinity);
        }
        // Each molecular ion has one stripped electron. Subtract its
        // binding energy separately in molecularCorrection.
        add(result.charge, charged, abar);
        add(result.energy, charged, avo * ev * atomic::potential[0]);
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
            double saturated = 0;    // Same cap for every stage of this element.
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
                    if (saturated == 0)
                        saturated = std::pow(10.0, cap);
                    w *= saturated;
                } else {
                    w *= (double(g[q - 1]) / g[q]) * std::exp(std::min(cap, exponent));
                    if (exponent < cap) {
                        logEta += 1;
                        logT -= x;
                    }
                }
            }
            if (z == 1 && h2.abundance() > 0) {
                if (h.sahaDeuteriumIons && h2.d > 0)
                    hydrogenPopulations<true, true>(h2, t, h.abar, w, logEta, logT, offset, result);
                else if (h.sahaHydrogenIons && h2.h > 0)
                    hydrogenPopulations<true>(h2, t, h.abar, w, logEta, logT, offset, result);
                else
                    hydrogenPopulations<false>(h2, t, h.abar, w, logEta, logT, offset, result);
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
            // Solve positive charge = free electrons + H- + D-. The net
            // charge can be negative away from the root, so never log it.
            auto& f = eq.charge;
            auto const& hm = eq.hMinus;
            auto const& dmIon = eq.dMinus;
            Moment const m{hm.value + dmIon.value, hm.dEta + dmIon.dEta,
                hm.dLogT + dmIon.dLogT, hm.dLogRho + dmIon.dLogRho};
            double const negative = z + h.abar * m.value;
            double const dm = h.abar * m.dEta;
            // Scale by the inferred error in z, including the sensitivity
            // to pressure ionization in cold degenerate matter.
            double const derivative = 1 - (f.dEta - dm) * eta.d_zbar;
            if (std::abs(f.value - negative) <= 2e-13 * z * derivative) {
                f.value -= h.abar * m.value;
                f.dEta -= dm;
                f.dLogT -= h.abar * m.dLogT;
                f.dLogRho -= h.abar * m.dLogRho;
                return true;
            }
            if (f.value < negative) {
                high = z;
            } else {
                low = z;
            }
            double const slope = (1 + dm * eta.d_zbar) * (z / negative) -
                f.dEta * eta.d_zbar * z / f.value;
            double const next = z * std::exp(std::log(f.value / negative) / slope);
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
        auto const correct = [&](Molecule const& pair, Moment const& n, int loss = 1) {
            double const number = unit * n.value;
            double const nt = unit * (n.dLogT / t + n.dEta * offsetT);
            double const nr = unit * (n.dLogRho / rho + n.dEta * offsetRho);
            s.pressure.value -= loss * number * rho * t;
            s.pressure.dTemperature -= loss * rho * (number + t * nt);
            s.pressure.dDensity -= loss * t * (number + rho * nr);
            s.energy.value -= number * pair.gap;
            s.energy.dTemperature += number * (pair.cv - 1.5 * loss) - nt * pair.gap;
            s.energy.dDensity -= nr * pair.gap;
            s.entropy -= number * (loss + pair.gap / t);
        };
        if (gas.h > 0)
            correct(gas.h2, eq.h2);
        if (gas.h2Plus.association > 0) {
            correct(gas.h2Plus, eq.h2Plus);
            correct(gas.h3Plus, eq.h3Plus, 2);
        }
        if (gas.d > 0) {
            correct(gas.d2, eq.d2);
            if (gas.d2Plus.association > 0) {
                correct(gas.d2Plus, eq.d2Plus);
                correct(gas.d3Plus, eq.d3Plus, 2);
                if (gas.h > 0) {
                    correct(gas.hdPlus, eq.hdPlus);
                    correct(gas.h2dPlus, eq.h2dPlus, 2);
                    correct(gas.hd2Plus, eq.hd2Plus, 2);
                }
            }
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
    if (h.sahaDeuteriumIons && !(h.sahaH2 && h.sahaDeuterium && h.sahaHydrogenIons))
        return false;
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
    // All fractions use the same denominator, the H + D inventory.
    double const totalH = h2.abundance() > 0 ? h2.abundance() : 1;
    s.h2Fraction = 2 * eq.h2.value / totalH;
    s.hdFraction = 2 * eq.hdGas.value / totalH;
    s.d2Fraction = 2 * eq.d2.value / totalH;
    s.hMinusFraction = eq.hMinus.value / totalH;
    s.h2PlusFraction = 2 * eq.h2Plus.value / totalH;
    s.h3PlusFraction = 3 * eq.h3Plus.value / totalH;
    s.dMinusFraction = eq.dMinus.value / totalH;
    s.hdPlusFraction = 2 * eq.hdPlus.value / totalH;
    s.d2PlusFraction = 2 * eq.d2Plus.value / totalH;
    s.h2dPlusFraction = 3 * eq.h2dPlus.value / totalH;
    s.hd2PlusFraction = 3 * eq.hd2Plus.value / totalH;
    s.d3PlusFraction = 3 * eq.d3Plus.value / totalH;
    double const loss = eq.h2.value + eq.hdGas.value + eq.d2.value + eq.h2Plus.value +
        eq.hdPlus.value + eq.d2Plus.value +
        2 * (eq.h3Plus.value + eq.h2dPlus.value + eq.hd2Plus.value + eq.d3Plus.value);
    s.molecularWeight = h.abar / (1 + z - loss * h.abar);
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
