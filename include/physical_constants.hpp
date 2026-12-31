#pragma once

#include <numbers>
#include <type_traits>

namespace physical_constants_detail {

// Fixed Newton iteration for positive, finite values in the constants below.
// C++20 does not require std::sqrt to be constexpr.
consteval long double sqrt(long double value) {
    long double root = 1.0L;
    for (int i = 0; i < 80; ++i)
        root = (root + value / root) / 2.0L;
    return root;
}

}    // namespace physical_constants_detail

// Gaussian CGS with kelvin and mole. Accessors are immediate constexpr
// functions so every call folds even in unoptimized host or device code.
// NVCC can evaluate host consteval functions in device code. Keeping these
// host functions also preserves host long double precision in that evaluation.
class PhysicalConstants {
    template <class T>
    static consteval T convert(long double value) {
        static_assert(std::is_same_v<T, float> || std::is_same_v<T, double> ||
            std::is_same_v<T, long double>);
        return static_cast<T>(value);
    }

    // cm/s, exact. CODATA 2022 (Rev. Mod. Phys. 97, 025002), https://doi.org/10.1103/RevModPhys.97.025002
    static constexpr long double speedOfLightValue = 29979245800L;
    // cm³/(g s²), measured. CODATA 2022 (Rev. Mod. Phys. 97, 025002), https://doi.org/10.1103/RevModPhys.97.025002
    static constexpr long double gravitationalConstantValue = 6.67430e-8L;
    // erg s, exact. CODATA 2022 (Rev. Mod. Phys. 97, 025002), https://doi.org/10.1103/RevModPhys.97.025002
    static constexpr long double planckValue = 6.62607015e-27L;
    // erg/K, exact. CODATA 2022 (Rev. Mod. Phys. 97, 025002), https://doi.org/10.1103/RevModPhys.97.025002
    static constexpr long double boltzmannValue = 1.380649e-16L;
    // 1/mol, exact. CODATA 2022 (Rev. Mod. Phys. 97, 025002), https://doi.org/10.1103/RevModPhys.97.025002
    static constexpr long double avogadroValue = 6.02214076e23L;
    // erg/eV, exact SI energy conversion. BIPM SI Brochure, 9th ed., https://www.bipm.org/en/publications/si-brochure
    static constexpr long double electronVoltValue = 1.602176634e-12L;
    // g, measured. CODATA 2022 (Rev. Mod. Phys. 97, 025002), https://doi.org/10.1103/RevModPhys.97.025002
    static constexpr long double atomicMassValue = 1.66053906892e-24L;
    // g, measured. CODATA 2022 (Rev. Mod. Phys. 97, 025002), https://doi.org/10.1103/RevModPhys.97.025002
    static constexpr long double electronMassValue = 9.1093837139e-28L;
    // g, measured. CODATA 2022 (Rev. Mod. Phys. 97, 025002), https://doi.org/10.1103/RevModPhys.97.025002
    static constexpr long double protonMassValue = 1.67262192595e-24L;
    // g, measured. CODATA 2022 (Rev. Mod. Phys. 97, 025002), https://doi.org/10.1103/RevModPhys.97.025002
    static constexpr long double neutronMassValue = 1.67492750056e-24L;
    // g, measured. CODATA 2022 (Rev. Mod. Phys. 97, 025002), https://doi.org/10.1103/RevModPhys.97.025002
    static constexpr long double deuteronMassValue = 3.3435837768e-24L;
    // dimensionless, measured. CODATA 2022 (Rev. Mod. Phys. 97, 025002), https://doi.org/10.1103/RevModPhys.97.025002
    static constexpr long double fineStructureValue = 7.2973525643e-3L;
    // cm³/s², exact nominal. IAU 2015 Resolution B3, https://doi.org/10.3847/0004-6256/152/2/41
    static constexpr long double solarMassParameterValue = 1.3271244e26L;
    // cm, exact nominal. IAU 2015 Resolution B3, https://doi.org/10.3847/0004-6256/152/2/41
    static constexpr long double solarRadiusValue = 6.957e10L;
    // erg/s, exact nominal. IAU 2015 Resolution B3, https://doi.org/10.3847/0004-6256/152/2/41
    static constexpr long double solarLuminosityValue = 3.828e33L;
    // cm, exact. IAU 2012 Resolution B2, https://www.iau.org/static/resolutions/IAU2012_English.pdf
    static constexpr long double astronomicalUnitValue = 14959787070000L;
    // erg, evaluated from 13.598434599702 eV. NIST ASD v5.12, https://doi.org/10.18434/T4W30F
    static constexpr long double hydrogenIonizationValue = 2.1787094174619687763068E-11L;
    // erg, evaluated from 13.602134636569 eV. NIST ASD v5.12, https://doi.org/10.18434/T4W30F
    static constexpr long double deuteriumIonizationValue = 2.1793022287232933728746E-11L;
    // erg, measured He I threshold (24.587389011 eV). NIST ASD v5.12, https://doi.org/10.18434/T4W30F
    static constexpr long double heliumIonizationValue = 3.9393340164492568974E-11L;
    // erg, evaluated He II threshold (54.4177655282 eV). NIST ASD v5.12, https://doi.org/10.18434/T4W30F
    static constexpr long double heliumPlusIonizationValue = 8.71868724037727080788E-11L;
    // dimensionless, evaluated. AME2020 Table I, https://doi.org/10.1088/1674-1137/abddaf
    static constexpr long double helium4RelativeMassValue = 4.002603254130L;

    // s, evaluated vacuum lifetime (para 1S). Cooke et al. (2015), Sec. I,
    // https://arxiv.org/abs/1503.05755, citing the vacuum measurement and QED.
    static constexpr long double paraPositroniumLifetimeValue = 125.e-12L;
    // s, evaluated vacuum lifetime (ortho 1S). Cooke et al. (2015), Sec. I,
    // https://arxiv.org/abs/1503.05755, citing the vacuum measurements.
    static constexpr long double orthoPositroniumLifetimeValue = 142.05e-9L;

public:
    template <class T = long double>
    static consteval T speedOfLight() { return convert<T>(speedOfLightValue); }
    template <class T = long double>
    static consteval T gravitationalConstant() { return convert<T>(gravitationalConstantValue); }
    template <class T = long double>
    static consteval T planck() { return convert<T>(planckValue); }
    template <class T = long double>
    static consteval T boltzmann() { return convert<T>(boltzmannValue); }
    template <class T = long double>
    static consteval T avogadro() { return convert<T>(avogadroValue); }
    template <class T = long double>
    static consteval T electronVolt() { return convert<T>(electronVoltValue); }
    template <class T = long double>
    static consteval T atomicMass() { return convert<T>(atomicMassValue); }
    template <class T = long double>
    static consteval T electronMass() { return convert<T>(electronMassValue); }
    template <class T = long double>
    static consteval T protonMass() { return convert<T>(protonMassValue); }
    template <class T = long double>
    static consteval T neutronMass() { return convert<T>(neutronMassValue); }
    template <class T = long double>
    static consteval T deuteronMass() { return convert<T>(deuteronMassValue); }
    template <class T = long double>
    static consteval T fineStructure() { return convert<T>(fineStructureValue); }
    template <class T = long double>
    static consteval T solarMassParameter() { return convert<T>(solarMassParameterValue); }
    template <class T = long double>
    static consteval T solarRadius() { return convert<T>(solarRadiusValue); }
    template <class T = long double>
    static consteval T solarLuminosity() { return convert<T>(solarLuminosityValue); }
    template <class T = long double>
    static consteval T astronomicalUnit() { return convert<T>(astronomicalUnitValue); }
    template <class T = long double>
    static consteval T hydrogenIonization() { return convert<T>(hydrogenIonizationValue); }
    template <class T = long double>
    static consteval T deuteriumIonization() { return convert<T>(deuteriumIonizationValue); }
    template <class T = long double>
    static consteval T heliumIonization() { return convert<T>(heliumIonizationValue); }
    template <class T = long double>
    static consteval T heliumPlusIonization() { return convert<T>(heliumPlusIonizationValue); }
    template <class T = long double>
    static consteval T helium4RelativeMass() { return convert<T>(helium4RelativeMassValue); }

    template <class T = long double>
    static consteval T paraPositroniumLifetime() { return convert<T>(paraPositroniumLifetimeValue); }
    template <class T = long double>
    static consteval T orthoPositroniumLifetime() { return convert<T>(orthoPositroniumLifetimeValue); }

    // π.
    template <class T = long double>
    static consteval T pi() {
        return convert<T>(std::numbers::pi_v<long double>);
    }

    // c².
    template <class T = long double>
    static consteval T speedOfLightSquared() {
        constexpr long double c_ = speedOfLightValue;
        return convert<T>(c_ * c_);
    }

    // ℏ = h/(2π).
    template <class T = long double>
    static consteval T reducedPlanck() {
        return convert<T>(planckValue / (2.0L * pi()));
    }

    // R = N_A k_B.
    template <class T = long double>
    static consteval T gasConstant() {
        return convert<T>(avogadroValue * boltzmannValue);
    }

    // k_B in eV/K = k_B/eV.
    template <class T = long double>
    static consteval T boltzmannEv() {
        return convert<T>(boltzmannValue / electronVoltValue);
    }

    // T/eV = eV/k_B.
    template <class T = long double>
    static consteval T kelvinPerEv() {
        return convert<T>(electronVoltValue / boltzmannValue);
    }

    // h in eV s = h/eV.
    template <class T = long double>
    static consteval T planckEv() {
        return convert<T>(planckValue / electronVoltValue);
    }

    // 1 MeV = 10⁶ eV.
    template <class T = long double>
    static consteval T megaElectronVolt() {
        return convert<T>(1.0e6L * electronVoltValue);
    }

    // Boltzmann constant in MeV/K = k_B/(1 MeV in erg).
    template <class T = long double>
    static consteval T boltzmannMev() {
        return convert<T>(boltzmannValue / megaElectronVolt());
    }

    // Mass equivalent of one MeV = (1 MeV in erg)/c².
    template <class T = long double>
    static consteval T massPerMev() {
        return convert<T>(megaElectronVolt() / speedOfLightSquared());
    }

    // Nuclear energy per mole per MeV per particle = N_A × (1 MeV in erg).
    template <class T = long double>
    static consteval T molarEnergyPerMev() {
        return convert<T>(avogadroValue * megaElectronVolt());
    }

    // Nuclear mass change to heat per mole and gram = −N_A c².
    template <class T = long double>
    static consteval T nuclearMassToHeat() {
        return convert<T>(-avogadroValue * speedOfLightSquared());
    }

    // 1 MeV/fm³ = 10³⁹ MeV/cm³.
    template <class T = long double>
    static consteval T massEnergyPerMevFm3() {
        return convert<T>(1.0e39L * megaElectronVolt());
    }

    // E_e = m_e c².
    template <class T = long double>
    static consteval T electronRestEnergy() {
        return convert<T>(electronMassValue * speedOfLightSquared());
    }

    // E_e in keV = E_e/(10³ eV).
    template <class T = long double>
    static consteval T electronRestEnergyKeV() {
        return convert<T>(electronRestEnergy() / (1.0e3L * electronVoltValue));
    }

    // Angular Compton frequency ω_e = m_e c²/ℏ.
    template <class T = long double>
    static consteval T electronComptonFrequency() {
        return convert<T>(electronRestEnergy() / reducedPlanck());
    }

    // Compton wavelength λ_e = h/(m_e c).
    template <class T = long double>
    static consteval T electronComptonWavelength() {
        return convert<T>(planckValue / (electronMassValue * speedOfLightValue));
    }

    // Reduced Compton wavelength λ̄_e = ℏ/(m_e c).
    template <class T = long double>
    static consteval T electronReducedComptonWavelength() {
        return convert<T>(reducedPlanck() / (electronMassValue * speedOfLightValue));
    }

    // Gaussian e² = αℏc.
    template <class T = long double>
    static consteval T elementaryChargeSquared() {
        return convert<T>(fineStructureValue * reducedPlanck() * speedOfLightValue);
    }

    // Positive Gaussian charge e = √(αℏc).
    template <class T = long double>
    static consteval T elementaryCharge() {
        return convert<T>(physical_constants_detail::sqrt(elementaryChargeSquared()));
    }

    // Classical electron radius r_e = e²/(m_e c²).
    template <class T = long double>
    static consteval T classicalElectronRadius() {
        return convert<T>(elementaryChargeSquared() / electronRestEnergy());
    }

    // Thomson cross section σ_T = (8π/3) r_e².
    template <class T = long double>
    static consteval T thomsonCrossSection() {
        constexpr long double radius = classicalElectronRadius();
        return convert<T>((8.0L * pi() / 3.0L) * radius * radius);
    }

    // Bohr radius a₀ = λ̄_e/α.
    template <class T = long double>
    static consteval T bohrRadius() {
        return convert<T>(electronReducedComptonWavelength() / fineStructureValue);
    }

    // 1/a₀ = α/λ̄_e.
    template <class T = long double>
    static consteval T inverseBohrRadius() {
        return convert<T>(1.0L / bohrRadius());
    }

    // Schwinger field B_Q = m_e c²/(e λ̄_e).
    template <class T = long double>
    static consteval T criticalMagneticField() {
        return convert<T>(electronRestEnergy() / (elementaryCharge() * electronReducedComptonWavelength()));
    }

    // Stefan–Boltzmann constant σ = π² k_B⁴/(60 ℏ³ c²).
    template <class T = long double>
    static consteval T stefanBoltzmann() {
        constexpr long double k2 = boltzmannValue * boltzmannValue;
        constexpr long double hbar = reducedPlanck();
        return convert<T>(pi() * pi() * k2 * k2 / (60.0L * hbar * hbar * hbar * speedOfLightSquared()));
    }

    // Radiation constant a = 4σ/c.
    template <class T = long double>
    static consteval T radiationConstant() {
        return convert<T>(4.0L * stefanBoltzmann() / speedOfLightValue);
    }

    // Thomson cooling per electron per T_rad^4 per (T_e − T_rad):
    // C = 4 σ_T a k_B/(m_e c), in erg/(s K⁵).
    template <class T = long double>
    static consteval T comptonEnergyExchange() {
        return convert<T>(4.0L * thomsonCrossSection() * radiationConstant() *
            boltzmannValue / (electronMassValue * speedOfLightValue));
    }

    // Helmholtz ion entropy factor = 2π m_u k_B/h² (cm⁻² K⁻¹).
    template <class T = long double>
    static consteval T helmholtzIonEntropyFactor() {
        return convert<T>(2.0L * pi() * atomicMassValue * boltzmannValue / (planckValue * planckValue));
    }

    // hc/k_B in cm K, for spectroscopic wavenumbers in cm⁻¹.
    template <class T = long double>
    static consteval T wavenumberToKelvin() {
        return convert<T>(planckValue * speedOfLightValue / boltzmannValue);
    }

    // Neutral ¹H mass m_H = m_p + m_e − I_H/c².
    template <class T = long double>
    static consteval T hydrogenMass() {
        return convert<T>(protonMassValue + electronMassValue - hydrogenIonizationValue / speedOfLightSquared());
    }

    // Neutral ²H mass m_D = m_d + m_e − I_D/c².
    template <class T = long double>
    static consteval T deuteriumMass() {
        return convert<T>(deuteronMassValue + electronMassValue - deuteriumIonizationValue / speedOfLightSquared());
    }

    // Relative ¹H mass A_r(¹H) = m_H/m_u.
    template <class T = long double>
    static consteval T hydrogenRelativeMass() {
        return convert<T>(hydrogenMass() / atomicMassValue);
    }

    // Relative ²H mass A_r(²H) = m_D/m_u.
    template <class T = long double>
    static consteval T deuteriumRelativeMass() {
        return convert<T>(deuteriumMass() / atomicMassValue);
    }

    // Relative proton mass = m_p/m_u.
    template <class T = long double>
    static consteval T protonRelativeMass() {
        return convert<T>(protonMassValue / atomicMassValue);
    }

    // Relative deuteron mass = m_d/m_u.
    template <class T = long double>
    static consteval T deuteronRelativeMass() {
        return convert<T>(deuteronMassValue / atomicMassValue);
    }

    // ⁴He/¹H mass ratio = A_r(⁴He)/A_r(¹H).
    template <class T = long double>
    static consteval T heliumToHydrogenMassRatio() {
        return convert<T>(helium4RelativeMassValue / hydrogenRelativeMass());
    }

    // IAU nominal solar mass conversion M☉ = (GM)☉/G.
    template <class T = long double>
    static consteval T solarMass() {
        return convert<T>(solarMassParameterValue / gravitationalConstantValue);
    }

    // Geometric length for one nominal solar mass = (GM)☉/c².
    template <class T = long double>
    static consteval T solarGravitationalRadius() {
        return convert<T>(solarMassParameterValue / speedOfLightSquared());
    }

    // IAU 2015 Resolution B2: pc = (648000/π) au.
    template <class T = long double>
    static consteval T parsec() {
        return convert<T>((648000.0L / pi()) * astronomicalUnitValue);
    }

    // Mpc = 10⁶ pc.
    template <class T = long double>
    static consteval T megaparsec() {
        return convert<T>(1.0e6L * parsec());
    }

    // Hubble parameter for h = 1: H₁ = (100 km/s)/Mpc.
    template <class T = long double>
    static consteval T hubbleUnit() {
        return convert<T>(1.0e7L / megaparsec());
    }

    // H₁/c in inverse Mpc = (100 km/s)/c.
    template <class T = long double>
    static consteval T reducedHubblePerMpc() {
        return convert<T>(hubbleUnit() * megaparsec() / speedOfLightValue);
    }

    // Time to travel one Mpc at c = Mpc/c.
    template <class T = long double>
    static consteval T megaparsecLightCrossingTime() {
        return convert<T>(megaparsec() / speedOfLightValue);
    }

    // BIPM SI Brochure, 9th ed., Table 8: d = 24 × 60 × 60 s, exact.
    template <class T = long double>
    static consteval T day() {
        return convert<T>(24.0L * 60.0L * 60.0L);
    }

    // IAU Julian year = 365.25 d, exact (https://iauarchive.eso.org/public/themes/measuring/).
    template <class T = long double>
    static consteval T julianYear() {
        return convert<T>(365.25L * day());
    }

    // Light-year = c × Julian year.
    template <class T = long double>
    static consteval T lightYear() {
        return convert<T>(speedOfLightValue * julianYear());
    }
};
