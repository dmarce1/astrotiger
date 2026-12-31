// Molecular spectra and mass action at fixed density and temperature.
#pragma once

#include <array>
#include <cmath>
#include <numbers>

#include "physical_constants.hpp"
#include "saha.hpp"

namespace stellar_eos {
namespace {

    // Shared with the atomic Saha ladder, in CGS.
    constexpr double k = PhysicalConstants::boltzmann<double>(), avo = PhysicalConstants::avogadro<double>();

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

    constexpr double planck = PhysicalConstants::planck<double>();
    constexpr double hc = PhysicalConstants::wavenumberToKelvin<double>();
    constexpr double protium = PhysicalConstants::hydrogenRelativeMass<double>();
    constexpr double deuterium = PhysicalConstants::deuteriumRelativeMass<double>();
    constexpr double electronRelativeMass = static_cast<double>(
        PhysicalConstants::electronMass() / PhysicalConstants::atomicMass());

    // Nuclear spin weights divided by the product of the two free spins.
    // Preserve the H2 energy zero. HD and D2 thresholds are from
    // Puchalski et al. (2019), Table IV, https://arxiv.org/pdf/1909.01985#page=6
    struct Pair {
        double reducedMass, binding;    // u and kelvins
        int even, odd, divisor;
    };
    constexpr Pair hh{protium / 2, 4.478007 * PhysicalConstants::electronVolt<double>() / k, 1, 3, 4};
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
    constexpr double protonAffinity = 417780 / static_cast<double>(1.e-7L * PhysicalConstants::gasConstant()) + 64.121 * hc;
    constexpr double proton = PhysicalConstants::protonRelativeMass<double>();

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
    constexpr double deuteron = PhysicalConstants::deuteronRelativeMass<double>();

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
    template <std::size_t N = 3>
    Internal vibrations(std::array<double, N> const& modes, double t) {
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

    // Spin-normalized rotor and vibrational isotope ratio. Take both
    // temperature derivatives from the same partition function.
    Internal rescale(Internal parent, Internal reference, Internal isotope, double rotor) {
        return {parent.sum * rotor * (isotope.sum / reference.sum),
            parent.excitation + (isotope.excitation - reference.excitation),
            parent.cv + (isotope.cv - reference.cv)};
    }

    constexpr double reduced(double a, double b) {
        return a * b / (a + b);
    }

    Molecule associationPair(Internal q, double n, double t, double mass, double binding,
        double atomWeight = 2) {
        return {n * q.sum * std::exp(binding / t) / (atomWeight * translation(mass, t)),
            binding - q.excitation + 1.5 * t, q.cv};
    }

    Molecule associationTriple(Internal q, double n, double t, double first, double second, double binding,
        double atomWeight = 4) {
        return {n * n * q.sum * std::exp(binding / t) /
                (atomWeight * translation(first, t) * translation(second, t)),
            binding - q.excitation + 3 * t, q.cv};
    }

    // Engel et al. (2005), eq. 4 and Table 5. Fit log Q to direct
    // sums from 600 to 9000 K. Spin weights cancel against free nuclei.
    // https://arxiv.org/pdf/astro-ph/0411267#page=5
    constexpr Spectrum<5> hehIon{
        {327.470045, 1929.43211, 5628.56492, 12202.4965, 20667.1607},
        {18.6507811, 52.4808742, 214.614929, 884.352912, 2430.49557}};
    constexpr Spectrum<5> hedIon{
        {427.29457, 2608.45328, 6864.71949, 13899.4803, 21724.3519},
        {39.464247, 139.344046, 588.233192, 2213.14639, 4878.25864}};

    // Spin-free 7LiX ground-state sums (X = H,D). Positive Boltzmann
    // groups fitted to log Q, U/kT and Cv/k (weights 1,.4,.1, every
    // 100 K from 700 to 9000 K). Diniz et al., tables 1,3 (EFF) and
    // 7, with NIST LiH X-state rotation scaled by reduced mass.
    // https://doi.org/10.3847/1538-4365/aab431
    // https://webbook.nist.gov/cgi/cbook.cgi?ID=C7580678&Mask=1000
    constexpr Spectrum<6> lihNeutral{
        {363.246715, 2169.944695, 5330.486544, 10365.92287, 17646.84513, 25577.70436},
        {90.51403502, 377.7510325, 1379.190769, 4413.98642, 12269.88708, 18815.18527}};
    constexpr Spectrum<6> lidNeutral{
        {380.305512, 2206.106322, 5386.865993, 10435.77254, 17753.26718, 25763.32391},
        {168.2247023, 841.1795153, 3155.036155, 10253.15018, 28864.27622, 44807.38199}};

    // 7LiX+ X doublet. Five-point Gaussian quadrature of the bound
    // rigid-rotor levels weighted by 2J+1, with Bv from the mean radii.
    // Bubin et al. JCP 134 024103 Table I and 125 064309 Table III.
    // For LiD+ interpolate the six binding energies and radii with
    // local quadratics at (v+1/2)*sqrt(mu_H/mu_D)-1/2, v=0,...,7.
    // Keep Bv J(J+1) below each binding energy (63 H, 112 D levels).
    constexpr Spectrum<5> lihIon{
        {47.31562155 * hc, 244.7102332 * hc, 506.1269335 * hc, 746.1429529 * hc, 892.6913417 * hc},
        {33.74165876, 76.20840598, 169.0115158, 239.4513736, 232.5870458}};
    constexpr Spectrum<5> lidIon{
        {52.19195571 * hc, 276.0276891 * hc, 549.3650515 * hc, 798.2295408 * hc, 948.7701413 * hc},
        {64.03163075, 186.9834757, 404.4126125, 593.4455199, 539.1267612}};

    // Positive Boltzmann groups for the spin-normalized internal sums.
    // CO and OH from NASA Glenn (TP-2002-211556, CEA thermo.inp) at
    // 200..9000 K. Remove translation at 1 bar and the 0 K enthalpy.
    // https://ntrs.nasa.gov/citations/20020085330
    constexpr Spectrum<10> carbonMonoxide{
        {0, 107.790129, 589.845447, 1610.97048, 3651.92133, 7162.14374,
            13506.776, 25183.1917, 48353.723, 109616.922},
        {1, 99.4583539, 257.497368, 507.979839, 1618.02671, 4849.15213,
            15743.5392, 55379.8621, 257045.557, 14706474.8}};
    constexpr Spectrum<10> hydroxyl{
        {0, 175.818644, 579.96793, 1403.99262, 2885.35786, 5680.03611,
            10226.1868, 18547.474, 32858.8932, 51346.1629},
        {8, 32.9270677, 88.8776856, 166.026058, 299.822853, 870.856237,
            2490.25264, 8425.30098, 29695.09, 59679.9364}};

    // Vidler & Tennyson (2000), Table II, 600..6000 K, para/ortho
    // weights 1/4 and 3/4. Fit log Q, U/kT, Cv/k with weights 1,.4,.1.
    // https://www.ucl.ac.uk/mathematical-physical-sciences/sites/mathematical_physical_sciences/files/263.pdf#page=2
    constexpr Spectrum<8> water{
        {414.7322908, 1782.466967, 4311.521382, 8274.641771,
            14213.38988, 23040.15961, 35803.28302, 51939.28437},
        {166.0666195, 828.7659483, 3753.516755, 19828.2081,
            106974.74, 613502.6172, 3563310.189, 14682703.88}};

    // Atomization to neutral atoms at 0 K, including both water bonds.
    // CO from Gong et al. (2023), OH and H2O from ATcT v1.130 (kJ/mol).
    // https://doi.org/10.1103/PhysRevA.108.042802
    // https://atct.anl.gov/Thermochemical%20Data/version%201.130/
    constexpr double coBinding = 89602.80 * hc;
    constexpr double ohBinding = (216034 + 246844 - 37279) / static_cast<double>(1.e-7L * PhysicalConstants::gasConstant());
    constexpr double waterBinding = (2 * 216034 + 246844 + 238902) / static_cast<double>(1.e-7L * PhysicalConstants::gasConstant());

    // Positive Boltzmann groups, omitting the free nuclear spin factors.
    // OD: NASA Glenn CEA OD record, 500..6000 K in steps of 100 K,
    // fit log Q, U/kT, Cv/k with weights 1, .4, .1 after removing translation.
    // https://raw.githubusercontent.com/nasa/cea/main/data/thermo.inp#L7971
    constexpr Spectrum<8> deuteroxyl{
        {165.0898991, 828.7117392, 2228.342376, 4820.098417,
            8997.713951, 15749.89867, 26776.76445, 44849.82203},
        {91.65844585, 278.328861, 545.4029338, 1691.89983,
            4629.659295, 13341.28452, 43042.5396, 162498.3484}};

    // HDO: Hewitt et al. (2005), Table 1, fit log Q, 600..6000 K.
    // Distinguishable H and D already give the correct symmetry factor.
    // https://academic.oup.com/mnras/article-pdf/356/3/1123/3138099/356-3-1123.pdf#page=2
    constexpr Spectrum<7> semiheavyWater{
        {343.0958554, 1976.15151, 4265.069703, 6988.694251,
            14915.7398, 28664.3707, 50550.82868},
        {483.7135109, 4103.940745, 6258.435236, 64220.78005,
            812445.9415, 8632752.264, 35361367.97}};

    // D2O: Simko et al. (2017), Table 3, Q/9 for the two deuteron
    // spins. Fit the same three moments as OD, 600..6000 K every 100 K.
    // https://www.ucl.ac.uk/mathematical-physical-sciences/sites/mathematical_physical_sciences/files/675.pdf#page=7
    constexpr Spectrum<8> heavyWater{
        {492.2315913, 2184.954935, 5253.022542, 9917.147921,
            16949.18054, 27537.41695, 43362.02108, 71261.15209},
        {563.9991762, 3749.770414, 25070.01212, 160956.5476,
            1050003.84, 7184831.287, 50939521.91, 319935224.6}};

    // Isotope shifts relative to the same OH and H2O atomization zeros.
    // OD-OH follows from the two dissociation channels of HDO.
    // Boyarkin et al. (2013), Table 3, 16O thresholds in cm^-1.
    // https://www.ucl.ac.uk/mathematical-physical-sciences/sites/mathematical_physical_sciences/files/549.pdf#page=6
    constexpr double odShift = (41753.8 - 41239.7) * hc;
    constexpr double hdoBinding = waterBinding + (41753.8 - 41146.0) * hc;
    constexpr double d2oBinding = waterBinding + (41864.7 - 41146.0) * hc + odShift;

    // NASA Glenn CEA, Gurvich gas records, with translation removed
    // at 1 bar. Effective positive Boltzmann groups fit Q, U and Cv,
    // excluding free nuclear spin factors. Q is relative to the ground.
    // https://github.com/nasa/cea/blob/main/data/thermo.inp
    // CO+ and OH+ (500..6000 K), H2O+ (298.15..6000 K),
    // H3O+ (298.15..9000 K). Extrapolate above the fitted intervals.
    constexpr Spectrum<9> carbonMonoxideIon{
        {0, 227.9008172, 1242.458907, 3424.66172, 6708.698884, 11942.9257,
            20509.41858, 34890.59038, 57242.91711},
        {2, 413.5838288, 1051.312636, 2969.428932, 7800.030985, 21127.99168,
            59321.86613, 247477.5957, 1515899.842}};
    constexpr Spectrum<9> hydroxylIon{
        {0, 235.6540131, 1227.160359, 3306.828799, 6559.275423, 11854.57841,
            19965.06755, 32925.41853, 53562.62313},
        {3, 72.69027398, 185.863166, 398.6959415, 1178.737754, 3238.438284,
            9254.918215, 37652.7802, 228092.5055}};
    constexpr Spectrum<10> waterIon{
        {0, 227.629265, 922.632701, 2313.17786, 4652.67059, 8559.80608,
            15412.3193, 26482.3734, 43877.4005, 74194.7081},
        {1.5, 139.806521, 621.257253, 2268.16113, 9590.12237, 55540.2356,
            405747.003, 3527835.86, 34678515.3, 444075192}};
    constexpr Spectrum<12> hydroniumIon{
        {0, 229.67528038, 957.14963096, 2404.1942915, 4663.0482271, 8207.8785258,
            13748.696508, 22398.753747, 35512.059744, 55124.32089, 84581.904548, 131328.22479},
        {0.75, 95.879962029, 458.94546801, 2515.3167921, 15345.028767, 120823.57427,
            1214361.6961, 15040070.089, 210888469.81, 3247239929.2, 55556266525., 1268537894200.}};

    // NIST WebBook CO and OH, Lauzin et al. Table 3 for water, in K.
    // https://webbook.nist.gov/cgi/cbook.cgi?ID=C630080&Mask=28
    // https://webbook.nist.gov/cgi/cbook.cgi?ID=C3352576&Mask=28
    // https://atct.anl.gov/Thermochemical%20Data/version%201.176/species/?species_number=495
    constexpr double coIonization = 14.014 * PhysicalConstants::electronVolt<double>() / k;
    constexpr double ohIonization = 13.017 * PhysicalConstants::electronVolt<double>() / k;
    constexpr double waterIonization = 101766.3 * hc;
    // 0 K: H2O + H+ -> H3O+. ATcT v1.202 enthalpies, J/mol.
    // https://atct.anl.gov/Thermochemical%20Data/version%201.202/
    constexpr double waterProtonAffinity = (1528084 - 238903 - 605890) / static_cast<double>(1.e-7L * PhysicalConstants::gasConstant());

    // Adiabatic thresholds. Wiedmann et al. (1992) for OD and
    // Lauzin et al. (2015), Tables 1-3 for the water isotopologues.
    // https://webbook.nist.gov/cgi/cbook.cgi?ID=C13587547&Mask=20
    // https://doi.org/10.1080/00268976.2015.1049971
    constexpr double odIonization = 13.029 * PhysicalConstants::electronVolt<double>() / k;
    constexpr double hdoIonization = 101840.1 * hc, d2oIonization = 101915.2 * hc;

    // 0 K, CO + H+ -> HCO+. Hydron, CO and oxomethylium, J/mol.
    // https://atct.anl.gov/Thermochemical%20Data/version%201.202/
    // The D shift is the zero-point difference on the same potential.
    // Mladenovic & Roueff (2014), Table 1, https://arxiv.org/pdf/1404.5487#page=4
    constexpr double formylAffinity = (1528084 - 113799 - 827766) / static_cast<double>(1.e-7L * PhysicalConstants::gasConstant());
    constexpr double deuteroformylAffinity = formylAffinity + (3524.60 - 2944.22) * hc;
    // Same 0 K reference for the oxygen-bound isomer. ATcT [COH]+
    // already includes the HOC+ zero point. Only DOC+ needs the shift.
    constexpr double isoformylAffinity = (1528084 - 113799 - 986010) / static_cast<double>(1.e-7L * PhysicalConstants::gasConstant());
    constexpr double deuteroisoformylAffinity = isoformylAffinity + (2871.08 - 2357.61) * hc;

    // Each pair has the same reactants, translational factor and charge.
    // Sum their internal states at the formyl energy zero once per T.
    // Keep the isoformyl fraction for the two separate abundances.
    double addIsoformyl(Internal& q, Internal iso, double separation, double t) {
        double const weight = iso.sum * std::exp(-separation / t);
        q.sum += weight;
        double const fraction = weight / q.sum;
        double const delta = separation + iso.excitation - q.excitation;
        double const x = delta / t;
        // The between-isomer variance differentiates the population split.
        q.cv = std::fma(fraction, (iso.cv - q.cv) + (1 - fraction) * x * x, q.cv);
        q.excitation = std::fma(fraction, delta, q.excitation);
        return fraction;
    }

    // Rigid rotor and independent oscillators. Bound each ladder
    // separately at dissociation to keep the high-temperature sum finite.
    template <bool bent = false, std::size_t N>
    Internal rotorSpectrum(double t, double binding, double scale, std::array<double, N> modes) {
        Internal q = bent ? Internal{scale, 1.5 * t, 1.5} : Internal{t / scale, t, 1};
        // A ladder of N states contributes (1-exp(-N x))/(1-exp(-x)).
        // Differentiate the same factors for excitation and Cv.
        auto const factor = [&](double level, double power) {
            double const x = level / t;
            double const base = -std::expm1(-x);
            double const weight = bent && power == -1.5 ? base * std::sqrt(base) :
                (std::abs(power) == 2 ? base * base : base);
            q.sum = power > 0 ? q.sum / weight : q.sum * weight;
            double const e = x < 1.e-4 ? 1 - x * (0.5 - x / 12) : x / std::expm1(x);
            q.excitation += power * t * e;
            q.cv += power * (x < 1.e-4 ? 1 - x * x / 12 : e * (x + e));
        };
        // Apply the same finite temperature factor per rotational pair
        // of degrees of freedom, including the nonlinear rotor's third axis.
        factor(binding, bent ? -1.5 : -1.);
        for (std::size_t i = 0; i < N; ++i) {
            double const level = modes[i] * hc;
            int const multiplicity = !bent && i == 1 ? 2 : 1;    // Doubly degenerate formyl bend.
            factor(level, multiplicity);
            factor(std::ceil(binding / level) * level, -multiplicity);
        }
        return q;
    }

    Internal formylSpectrum(double t, double binding, double mhz, std::array<double, 3> modes) {
        return rotorSpectrum(t, binding, planck * 1.e6 * mhz / k, modes);
    }

    // X 2Pi neutrals (unresolved electronic weight 4) and X 1Sigma+ ions
    // (weight 1). Nuclear spins cancel. Dissociation into C or C+ plus
    // a neutral H/D uses the same electronic weights as the atomic solver.
    Molecule carbonHydride(double n, double t, double isotope, bool ion,
        double binding, double b0, double fundamental) {
        auto q = rotorSpectrum(t, binding, b0 * hc, std::array{fundamental});
        if (!ion)
            q.sum *= 4;
        constexpr double carbonIon = 12. - electronRelativeMass;
        return associationPair(q, n, t, reduced(ion ? carbonIon : 12., isotope), binding, ion ? 12 : 18);
    }

    // Methylene has two indistinguishable terminal positions except in
    // CHD. The rotational symmetry number already counts that difference.
    // Rigid rotor factors sqrt(pi / (A B C)), frequencies and gaps in
    // cm^-1. See README for the level sources and isotope approximations.
    struct MethyleneLevels {
        double shift, gap, triplet, singlet;
        std::array<double, 3> ground, excited;
        double ionShift, ionABC;
        std::array<double, 3> ion;
    };

    constexpr MethyleneLevels methyleneHH{0, 3147, .030023187, .043634236,
        {3377, 3148, 1091}, {3012, 2938, 1407}, 0, 3663.35005, {997., 2899.5, 3131.6}};
    constexpr MethyleneLevels methyleneHD{497.94, 3163.75, .049482345, .071546828,
        {3279.66, 2377.70, 962.77}, {2976.78, 2185.13, 1232.72},
        459.31, 1346.70921, {880.73, 2194.17, 3034.58}};
    constexpr MethyleneLevels methyleneDD{1006.22, 3176.61, .078646523, .112667235,
        {2532.99, 2255.90, 814.66}, {2226.92, 2146.20, 1030.66},
        928.01, 531.76244, {746.60, 2071.91, 2353.57}};

    Internal electronicTerms(Internal ground, Internal excited, double gap, double t) {
        double const upper = excited.sum * std::exp(-gap / t);
        double const total = ground.sum + upper, p = upper / total;
        double const delta = gap + excited.excitation - ground.excitation;
        double const slope = delta / t;
        return {total, ground.excitation + p * delta,
            ground.cv + p * (excited.cv - ground.cv + (1 - p) * slope * slope)};
    }

    void methylenePair(MethyleneLevels const& levels, double n, double t, double a, double b,
        Molecule& molecule, Molecule& ion) {
        // ATcT 1.202 at 0 K, C + 2H - CH2 and C+ + 2H - CH2+.
        double const neutral = 752385 / static_cast<double>(1.e-7L * PhysicalConstants::gasConstant()) + levels.shift * hc;
        double const charged = 836703 / static_cast<double>(1.e-7L * PhysicalConstants::gasConstant()) + levels.ionShift * hc;
        double const pair = reduced(a, b);
        double const rotor = (a == b ? 0.5 : 1.) * (t / hc) * std::sqrt(t / hc);
        auto const triplet = rotorSpectrum<true>(t, neutral, 3 * levels.triplet * rotor, levels.ground);
        double const gap = levels.gap * hc;
        auto const singlet = rotorSpectrum<true>(t, neutral - gap, levels.singlet * rotor, levels.excited);
        molecule = associationTriple(electronicTerms(triplet, singlet, gap, t), n, t,
            pair, reduced(12., a + b), neutral, 9 * 4);
        // Approximate the first excited doublet by the same vibrational
        // and rotational spectrum, shifted by the CH2+ vibronic origin.
        auto const lower = rotorSpectrum<true>(t, charged,
            2 * rotor * std::sqrt(std::numbers::pi / levels.ionABC), levels.ion);
        ion = associationTriple(electronicTerms(lower, lower, 2980.1 * hc, t), n, t,
            pair, reduced(12. - electronRelativeMass, a + b), charged, 6 * 4);
    }

    struct Hydrogen {
        double h = 0, d = 0, he = 0, li = 0;    // Nuclei per unit mass in u, including ions
        double carbon = 0, oxygen = 0;
        Molecule co, oh, h2o, od, hdo, d2o;
        Molecule coPlus, ohPlus, h2oPlus, h3oPlus;
        Molecule hcoPlus, dcoPlus;    // Include O-bound isomers in the shared balances.
        double hocShare = 0, docShare = 0;
        Molecule odPlus, hdoPlus, d2oPlus, h2doPlus, hd2oPlus, d3oPlus;
        bool heavyOxygenIons = false;
        bool oxygenIons = false;
        Molecule h2, hdGas, d2, h2Plus, h3Plus;
        Molecule hdPlus, d2Plus, h2dPlus, hd2Plus, d3Plus;
        Molecule hehPlus, hedPlus;
        Molecule lih, lid, lihPlus, lidPlus;
        Molecule ch, cd, chPlus, cdPlus;
        Molecule ch2, chd, cd2, ch2Plus, chdPlus, cd2Plus;

        Hydrogen(SahaMixture const& mix, double rho, double t) {
            if (!mix.sahaH2)
                return;
            for (auto const& n : mix.fixed) {
                if (n.charge == 1)
                    (mix.sahaDeuterium && std::round(n.mass) == 2 ? d : h) += n.fraction / n.mass;
                else if (mix.sahaHeliumHydrides && n.charge == 2)
                    he += n.fraction / n.mass;
                else if (mix.sahaLithiumHydrides && n.charge == 3)
                    li += n.fraction / n.mass;
                else if ((mix.sahaOxygenMolecules || mix.sahaCarbonHydrides) && n.charge == 6)
                    carbon += n.fraction / n.mass;
                else if (mix.sahaOxygenMolecules && n.charge == 8)
                    oxygen += n.fraction / n.mass;
            }
            for (auto const& n : mix.local) {
                if (n.charge == 1)
                    (mix.sahaDeuterium && n.deuterium ? d : h) += n.number;
                else if (mix.sahaHeliumHydrides && n.charge == 2)
                    he += n.number;
                else if (mix.sahaLithiumHydrides && n.charge == 3)
                    li += n.number;
                else if ((mix.sahaOxygenMolecules || mix.sahaCarbonHydrides) && n.charge == 6)
                    carbon += n.number;
                else if (mix.sahaOxygenMolecules && n.charge == 8)
                    oxygen += n.number;
            }
            if (oxygen > 0) {
                // Use the neutral ground terms of the atomic ladders.
                // Identical H spin and symmetry weights are already in Q.
                constexpr double o16 = 15.99491461957;
                double const n = rho * avo;
                if (carbon > 0)
                    co = associationPair(internal(carbonMonoxide, t), n, t, reduced(12., o16),
                        coBinding, 9 * 9);
                if (h > 0) {
                    oh = associationPair(internal(hydroxyl, t), n, t, reduced(protium, o16),
                        ohBinding, 2 * 9);
                    h2o = associationTriple(internal(water, t), n, t, hh.reducedMass,
                        reduced(2 * protium, o16), waterBinding, 4 * 9);
                }
                if (mix.sahaFormylIons && carbon > 0) {
                    // C + O + H+ (or D+). The CO partition cancels
                    // between CO formation and proton attachment.
                    // CDMS entries 029507 and 030510, B0 in MHz.
                    // Fundamentals in cm^-1, HCO+ and DCO+:
                    // https://webbook.nist.gov/cgi/cbook.cgi?ID=C17030749&Mask=800
                    // https://www.sciencedirect.com/science/article/pii/S1387380698141131
                    // https://doi.org/10.1063/1.1379336
                    if (h > 0) {
                        auto q = formylSpectrum(t, formylAffinity, 44594.43, {3088.74, 829.72, 2183.95});
                        if (mix.sahaIsoformylIons) {
                            // CDMS 029504/029505, Jacox OH stretch and
                            // Jensen & Kraemer, Table IV (MORBID CO stretch).
                            // https://doi.org/10.1016/0022-2852(88)90268-8
                            auto const iso = formylSpectrum(t, isoformylAffinity, 44743.9, {3268.03, 242.2, 1945.});
                            hocShare = addIsoformyl(q, iso, formylAffinity - isoformylAffinity, t);
                        }
                        hcoPlus = associationTriple(q, n, t, reduced(12., o16), reduced(12. + o16, proton),
                            coBinding + formylAffinity, 9 * 9);
                    }
                    if (d > 0) {
                        auto q = formylSpectrum(t, deuteroformylAffinity, 36019.77, {2584.56, 666., 1904.06});
                        if (mix.sahaIsoformylIons) {
                            // CDMS 030506. MORBID estimates for all three modes.
                            auto const iso = formylSpectrum(t, deuteroisoformylAffinity, 38193.2,
                                {2523., 197., 1875.});
                            docShare = addIsoformyl(q, iso, deuteroformylAffinity - deuteroisoformylAffinity, t);
                        }
                        dcoPlus = associationTriple(q, n, t, reduced(12., o16), reduced(12. + o16, deuteron),
                            coBinding + deuteroformylAffinity, 9 * 9);
                    }
                }
                oxygenIons = mix.sahaOxygenIons && (carbon > 0 || h > 0);
                // Ionization of a neutral molecule retains its translational
                // mass. Apply exp(-eta) in the charge solve. Keep the ionization
                // cost separate from the dissociation gap in the energy.
                if (oxygenIons && carbon > 0) {
                    coPlus = associationPair(internal(carbonMonoxideIon, t), n, t, reduced(12., o16),
                        coBinding, 9 * 9);
                    coPlus.association *= std::exp(-coIonization / t);
                }
                heavyOxygenIons = mix.sahaDeuteratedOxygenIons && d > 0;
                if ((oxygenIons && h > 0) || heavyOxygenIons) {
                    auto const hydroxylQ = internal(hydroxylIon, t);
                    auto const waterQ = internal(waterIon, t);
                    auto const hydroniumQ = internal(hydroniumIon, t);
                    if (heavyOxygenIons)
                        deuteratedIons(n, t, o16, hydroxylQ, waterQ, hydroniumQ);
                    if (h > 0) {
                        ohPlus = associationPair(hydroxylQ, n, t, reduced(protium, o16),
                            ohBinding, 2 * 9);
                        ohPlus.association *= std::exp(-ohIonization / t);
                        double const second = reduced(2 * protium, o16);
                        h2oPlus = associationTriple(waterQ, n, t, hh.reducedMass,
                            second, waterBinding, 4 * 9);
                        h2oPlus.association *= std::exp(-waterIonization / t);
                        // 2 H + O + H+ -> H3O+. The proton supplies its own
                        // charge and ionization energy, with statistical weight 1.
                        h3oPlus = associationTriple(hydroniumQ, n, t, hh.reducedMass,
                            second, waterBinding + waterProtonAffinity, 4 * 9);
                        h3oPlus.association *= n / translation(reduced(2 * protium + o16, proton), t);
                        h3oPlus.gap += 1.5 * t;
                    }
                }
                if (mix.sahaDeuteratedOxygen && d > 0) {
                    od = associationPair(internal(deuteroxyl, t), n, t, reduced(deuterium, o16),
                        ohBinding + odShift, 2 * 9);
                    d2o = associationTriple(internal(heavyWater, t), n, t, dd.reducedMass,
                        reduced(2 * deuterium, o16), d2oBinding, 4 * 9);
                    if (h > 0)
                        hdo = associationTriple(internal(semiheavyWater, t), n, t, hd.reducedMass,
                            reduced(protium + deuterium, o16), hdoBinding, 4 * 9);
                }
            }
            if (abundance() == 0) {
                he = li = 0;    // No H or D. CO can still form.
                return;
            }
            if (h > 0)
                h2 = molecule<hh>(rho, t);
            if (d > 0) {
                d2 = molecule<dd>(rho, t);
                if (h > 0)
                    hdGas = molecule<hd>(rho, t);
            }
            if (mix.sahaCarbonHydrides && carbon > 0) {
                // ATcT 1.202, 0 K, C + H - CH (J/mol). CH+ dissociation to C+ + H
                // from Hechtfischer et al. (ATcT reaction 2452.1).
                constexpr double neutral = (711393 + 216034 - 592977) / static_cast<double>(1.e-7L * PhysicalConstants::gasConstant());
                constexpr double ion = 32946.7 * hc;
                // B0 and fundamental in cm^-1. CD and CD+ thresholds use
                // the vibrational zero-point differences in the same well.
                // CH/CD spectroscopy and approximations are documented in README.
                // CH+ and CD+  https://arxiv.org/pdf/1802.10032#page=5
                //              https://arxiv.org/pdf/1004.5271#page=2
                if (h > 0) {
                    ch = carbonHydride(rho * avo, t, protium, false, neutral, 14.1923933, 2732.978138);
                    chPlus = carbonHydride(rho * avo, t, protium, true, ion, 13.93136, 2739.670097);
                }
                if (d > 0) {
                    cd = carbonHydride(rho * avo, t, deuterium, false, neutral + 372.49 * hc, 7.70187357, 2032.03419);
                    cdPlus = carbonHydride(rho * avo, t, deuterium, true, ion + 372.42 * hc, 7.56474, 2035.40);
                }
                if (mix.sahaMethylene) {
                    double const n = rho * avo;
                    if (h > 0)
                        methylenePair(methyleneHH, n, t, protium, protium, ch2, ch2Plus);
                    if (h > 0 && d > 0)
                        methylenePair(methyleneHD, n, t, protium, deuterium, chd, chdPlus);
                    if (d > 0)
                        methylenePair(methyleneDD, n, t, deuterium, deuterium, cd2, cd2Plus);
                }
            }
            if (he > 0) {
                // Use the He-4 molecular data for the whole helium ladder.
                // He(1S) and each bare nucleus have electronic weight one.
                // D0 in cm^-1, Pachucki & Komasa (2012) and Coxon &
                // Hajigeorgiou (1999) via Montes de Oca-Estevez & Prosmiti, S4.
                // https://doi.org/10.1063/1.4768169
                // https://doi.org/10.3389/fchem.2021.664693
                constexpr double helium = PhysicalConstants::helium4RelativeMass<double>();
                if (h > 0)
                    hehPlus = associationPair(internal(hehIon, t), rho * avo, t, reduced(helium, proton),
                        14874.215 * hc, 1);
                if (d > 0)
                    hedPlus = associationPair(internal(hedIon, t), rho * avo, t, reduced(helium, deuteron),
                        15229.6765 * hc, 1);
            }
            if (li > 0) {
                // Li + X -> LiX (singlet from two doublets). Experimental
                // D0 from Tung et al., Table VII, doi:10.1063/1.3554211.
                // Li+ + X -> LiX+ (doublets cancel). These energies are
                // relative to the ionic asymptote, not the neutral atoms.
                constexpr double lithium = 7.0160034366, lithiumIon = 7.015455;
                double const density = rho * avo;
                if (h > 0) {
                    lih = associationPair(internal(lihNeutral, t), density, t, reduced(lithium, protium),
                        19589.8 * hc, 4);
                    lihPlus = associationPair(internal(lihIon, t), density, t, reduced(lithiumIon, protium),
                        921.27847 * hc, 1);
                }
                if (d > 0) {
                    lid = associationPair(internal(lidNeutral, t), density, t, reduced(lithium, deuterium),
                        19768.8 * hc, 4);
                    lidPlus = associationPair(internal(lidIon, t), density, t, reduced(lithiumIon, deuterium),
                        972.12285 * hc, 1);
                }
            }
            if (!mix.sahaHydrogenIons || (h == 0 && (!mix.sahaDeuteriumIons || d == 0)))
                return;

            // A + p <-> Ap+, A + B + p <-> ABp+. The intermediate
            // neutral molecule cancels. g(atom)=2 and g(bare nucleus)=1.
            auto const q3 = internal(triatomicIon, t);
            constexpr double binding = hh.binding + protonAffinity;
            double const n = rho * avo;
            if (h > 0) {
                h2Plus = associationPair(internal(diatomicIon, t), n, t, reduced(protium, proton),
                    diatomicBinding);
                h3Plus = associationTriple(q3, n, t, hh.reducedMass, reduced(2 * protium, proton), binding);
            }
            if (!mix.sahaDeuteriumIons || d == 0)
                return;

            // Isotope shifts relative to the H3+ J=0 origin, with our
            // shared H/D atomic ladder. Ramanlal et al. (2003), Table 1.
            // https://www.aanda.org/articles/aa/pdf/2003/28/aah4446.pdf#page=2
            auto const reference = vibrations({3178.18, 2521.42, 2521.42}, t);
            auto const isotope = [&](double rotor, std::array<double, 3> const& modes) {
                return rescale(q3, reference, vibrations(modes, t), rotor);
            };
            // sqrt(det I / det I_H3) for an equilateral rotor with mD/mH=2.
            // The symmetry number falls from six to two for mixed ions.
            d2Plus = associationPair(internal(ddIon, t), n, t, reduced(deuterium, deuteron), 21711.583095 * hc);
            d3Plus = associationTriple(isotope(std::sqrt(8.), {2300.84, 1834.67, 1834.67}), n, t,
                dd.reducedMass, reduced(2 * deuterium, deuteron), binding + 1249.4 * hc);
            if (h > 0) {
                hdPlus = associationPair(internal(hdIon, t), n, t, reduced(deuterium, proton), 21516.069612 * hc);
                h2dPlus = associationTriple(isotope(3 * std::sqrt(1.875), {2992.51, 2205.87, 2335.45}),
                    n, t, hd.reducedMass, reduced(protium + deuterium, proton), binding + 383.6 * hc);
                hd2Plus = associationTriple(isotope(3 * std::sqrt(3.84), {2736.98, 1968.17, 2078.43}),
                    n, t, dd.reducedMass, reduced(2 * deuterium, proton), binding + 800.3 * hc);
            }
        }

        void deuteratedIons(double n, double t, double o16, Internal hydroxylQ, Internal waterQ,
            Internal hydroniumQ) {
            // OD+ rotor B0 ratio (CDMS), vibrational fundamentals from
            // Garcia et al. Tables 1-2, https://www.osti.gov/servlets/purl/1235922
            auto const qOD = rescale(hydroxylQ, vibrations<1>({2957}, t), vibrations<1>({2184}, t),
                492346.31 / 262835);
            odPlus = associationPair(qOD, n, t, reduced(deuterium, o16), ohBinding + odShift, 2 * 9);
            odPlus.association *= std::exp(-odIonization / t);

            // sqrt(ABC_parent/ABC_heavy) times the symmetry ratio (2 for
            // HDO+). Lauzin et al. and https://doi.org/10.1063/1.4872329
            auto const waterModes = vibrations({1408.4131, 3212.8567, 3259.0341}, t);
            auto const qD2O = rescale(waterQ, waterModes, vibrations({1044.28594, 2347.9, 2416.34}, t),
                2.63094838774);
            double const od2 = reduced(2 * deuterium, o16);
            d2oPlus = associationTriple(qD2O, n, t, dd.reducedMass, od2, d2oBinding, 4 * 9);
            d2oPlus.association *= std::exp(-d2oIonization / t);

            // Effective normal modes in cm^-1. Mass substitution in a
            // common harmonic force field, using Melnikov et al. Table 1.
            // https://doi.org/10.1039/C6CP04661D
            // Each mixed rotor already includes the symmetry factor 3.
            // For the umbrella mode average the two parity-preserving
            // intervals, (581.17 + 954.40 - 55.35) / 2. Other parent
            // modes use the positive-parity fundamentals.
            constexpr std::array parent{740.11, 1625.95, 1625.95, 3445.01, 3536.04, 3536.04};
            auto const reference = vibrations(parent, t);
            auto const hydronium = [&](double rotor, std::array<double, 6> const& modes,
                Pair const& neutral, double pairMass, double ionMass) {
                auto const q = rescale(hydroniumQ, reference, vibrations(modes, t), rotor);
                // The common atomic ladder supplies one H+ or D+. The
                // lighter molecule has higher zero-point energy.
                double shift = 0;
                for (std::size_t i = 0; i < modes.size(); ++i)
                    shift += parent[i] - modes[i];
                auto ion = associationTriple(q, n, t, neutral.reducedMass, reduced(pairMass, o16),
                    waterBinding + waterProtonAffinity + 0.5 * shift * hc, 4 * 9);
                ion.association *= n / translation(reduced(pairMass + o16, ionMass), t);
                ion.gap += 1.5 * t;
                return ion;
            };
            d3oPlus = hydronium(2.773371320, {559.1152, 1178.5525, 1178.5525, 2456.2961, 2603.4695, 2603.4695},
                dd, 2 * deuterium, deuteron);
            if (h > 0) {
                auto const qHDO = rescale(waterQ, waterModes, vibrations({1246.68, 2385.4, 3228.93}, t),
                    3.33308103784);
                hdoPlus = associationTriple(qHDO, n, t, hd.reducedMass, reduced(protium + deuterium, o16),
                    hdoBinding, 4 * 9);
                hdoPlus.association *= std::exp(-hdoIonization / t);
                h2doPlus = hydronium(4.388541587, {683.279, 1372.1895, 1601.5809, 2553.0126, 3478.3160, 3535.8540},
                    hd, protium + deuterium, proton);
                hd2oPlus = hydronium(6.164131755, {621.373, 1212.0759, 1464.7758, 2502.9580, 2604.5338, 3508.2291},
                    dd, 2 * deuterium, proton);
            }
        }

        bool methylene() const {
            return ch2.association > 0 || cd2.association > 0;
        }

        bool carbonHydrides() const {
            return ch.association > 0 || cd.association > 0;
        }

        bool bindsCarbonOrOxygen() const {
            return carbonHydrides() || (oxygen > 0 && (carbon > 0 || h > 0 || od.association > 0));
        }

        double abundance() const {
            return h + d;
        }
    };

}    // namespace
}    // namespace stellar_eos
