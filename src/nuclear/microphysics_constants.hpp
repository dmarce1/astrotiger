// Match the pinned Microphysics provider's names using OctoII constants.
#ifndef FUNDAMENTAL_CONSTANTS_H
#define FUNDAMENTAL_CONSTANTS_H

#include <AMReX.H>
#include <AMReX_Array.H>
#include <AMReX_REAL.H>

#include "physical_constants.hpp"

namespace C {
using Real = amrex::Real;

inline constexpr Real c_light = PhysicalConstants::speedOfLight<Real>();
inline constexpr Real Gconst = PhysicalConstants::gravitationalConstant<Real>();
inline constexpr Real k_B = PhysicalConstants::boltzmann<Real>();
inline constexpr Real k_MeV = PhysicalConstants::boltzmannMev<Real>();
inline constexpr Real hbar = PhysicalConstants::reducedPlanck<Real>();
inline constexpr Real hplanck = PhysicalConstants::planck<Real>();
inline constexpr Real n_A = PhysicalConstants::avogadro<Real>();
inline constexpr Real ev2erg = PhysicalConstants::electronVolt<Real>();
inline constexpr Real MeV2eV = 1.e6;
inline constexpr Real MeV2erg = PhysicalConstants::megaElectronVolt<Real>();
inline constexpr Real MeV2gr = PhysicalConstants::massPerMev<Real>();
inline constexpr Real enuc_conv2 = PhysicalConstants::nuclearMassToHeat<Real>();
inline constexpr Real m_p = PhysicalConstants::protonMass<Real>();
inline constexpr Real m_n = PhysicalConstants::neutronMass<Real>();
inline constexpr Real m_e = PhysicalConstants::electronMass<Real>();
inline constexpr Real m_u = PhysicalConstants::atomicMass<Real>();
inline constexpr Real q_e = PhysicalConstants::elementaryCharge<Real>();
inline constexpr Real sigma_SB = PhysicalConstants::stefanBoltzmann<Real>();
inline constexpr Real a_rad = PhysicalConstants::radiationConstant<Real>();
inline constexpr Real AU = PhysicalConstants::astronomicalUnit<Real>();
inline constexpr Real parsec = PhysicalConstants::parsec<Real>();
inline constexpr Real Hubble_const = PhysicalConstants::hubbleUnit<Real>();
inline constexpr Real M_solar = PhysicalConstants::solarMass<Real>();
inline constexpr Real R_solar = PhysicalConstants::solarRadius<Real>();

// The aprox networks still use these names in their binding-energy formulas.
namespace Legacy {
using C::m_n;
using C::m_p;
using C::m_e;
using C::MeV2erg;
using C::MeV2gr;
using C::n_A;
using C::enuc_conv2;
inline constexpr Real eV2erg = C::ev2erg;
}    // namespace Legacy

}    // namespace C

#endif
